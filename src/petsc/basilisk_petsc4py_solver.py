from __future__ import annotations

from dataclasses import dataclass
import atexit
import inspect
import json
import os
import struct
import subprocess
import sys
from typing import Any

import numpy as np
from petsc4py import PETSc

try:
    import torch
except Exception:  # pragma: no cover - optional dependency
    torch = None


@dataclass
class SolveState:
    step: int
    n: int
    nnz: int
    ia: np.ndarray
    ja: np.ndarray
    values: np.ndarray
    rhs: np.ndarray
    solution: np.ndarray
    pattern_changed: bool
    previous_iterations: int | None
    previous_residual: float | None
    cache: "_SolverCache | None"
    matrix: PETSc.Mat | None = None
    ksp: PETSc.KSP | None = None
    pc: PETSc.PC | None = None
    observation: dict[str, Any] | None = None
    decision: dict[str, Any] | None = None


class PressureObserver:
    """Extract model-facing features from the current pressure solve state."""

    def observe(self, state: SolveState) -> dict[str, Any]:
        raise NotImplementedError


def _extract_diagonal(ia: np.ndarray, ja: np.ndarray, values: np.ndarray, n: int) -> np.ndarray:
    diag = np.zeros(n, dtype=np.float64)
    for row in range(n):
        start = int(ia[row])
        end = int(ia[row + 1])
        row_cols = ja[start:end]
        hits = np.nonzero(row_cols == row)[0]
        if hits.size:
            diag[row] = values[start + int(hits[0])]
    return diag


class DefaultPressureObserver(PressureObserver):
    """Cheap matrix/RHS statistics intended as a baseline feature set."""

    def observe(self, state: SolveState) -> dict[str, Any]:
        row_nnz = np.diff(state.ia)
        diag = _extract_diagonal(state.ia, state.ja, state.values, state.n)
        abs_values = np.abs(state.values)
        abs_diag = np.abs(diag)
        rhs_norm2 = float(np.linalg.norm(state.rhs))
        rhs_norm_inf = float(np.linalg.norm(state.rhs, ord=np.inf))
        solution_norm2 = float(np.linalg.norm(state.solution))
        matrix_norm_inf = float(np.linalg.norm(abs_values, ord=np.inf)) if abs_values.size else 0.0

        return {
            "step": state.step,
            "n": state.n,
            "nnz": state.nnz,
            "pattern_changed": state.pattern_changed,
            "rhs_norm2": rhs_norm2,
            "rhs_norm_inf": rhs_norm_inf,
            "solution_norm2": solution_norm2,
            "matrix_abs_max": float(abs_values.max()) if abs_values.size else 0.0,
            "matrix_abs_mean": float(abs_values.mean()) if abs_values.size else 0.0,
            "matrix_abs_sum": float(abs_values.sum()),
            "matrix_abs_inf": matrix_norm_inf,
            "diag_min": float(diag.min()) if diag.size else 0.0,
            "diag_max": float(diag.max()) if diag.size else 0.0,
            "diag_abs_min": float(abs_diag.min()) if abs_diag.size else 0.0,
            "diag_abs_max": float(abs_diag.max()) if abs_diag.size else 0.0,
            "diag_abs_mean": float(abs_diag.mean()) if abs_diag.size else 0.0,
            "row_nnz_min": int(row_nnz.min()) if row_nnz.size else 0,
            "row_nnz_max": int(row_nnz.max()) if row_nnz.size else 0,
            "row_nnz_mean": float(row_nnz.mean()) if row_nnz.size else 0.0,
            "previous_iterations": state.previous_iterations,
            "previous_residual": state.previous_residual,
        }


DEFAULT_FEATURE_KEYS = (
    "step",
    "n",
    "nnz",
    "pattern_changed",
    "rhs_norm2",
    "rhs_norm_inf",
    "solution_norm2",
    "matrix_abs_max",
    "matrix_abs_mean",
    "matrix_abs_sum",
    "matrix_abs_inf",
    "diag_min",
    "diag_max",
    "diag_abs_min",
    "diag_abs_max",
    "diag_abs_mean",
    "row_nnz_min",
    "row_nnz_max",
    "row_nnz_mean",
    "previous_iterations",
    "previous_residual",
)


def feature_vector(
    observation: dict[str, Any],
    keys: tuple[str, ...] | list[str] | None = None,
    *,
    dtype=np.float32,
) -> np.ndarray:
    """Convert an observation dict into a fixed-order numeric feature vector."""

    keys = tuple(keys or DEFAULT_FEATURE_KEYS)
    vector = np.zeros(len(keys), dtype=dtype)
    for i, key in enumerate(keys):
        value = observation.get(key, 0.0)
        if value is None:
            value = 0.0
        elif isinstance(value, (bool, np.bool_)):
            value = float(value)
        elif isinstance(value, (int, float, np.integer, np.floating)):
            value = float(value)
        else:
            raise TypeError(f"feature_vector only supports scalar features, got {key}={value!r}")
        vector[i] = value
    return vector


class PressureSolvePolicy:
    """Strategy hooks controlling how PETSc solves the pressure system."""

    def configure_ksp(self, ksp: PETSc.KSP, A: PETSc.Mat, state: SolveState) -> None:
        del ksp, A, state

    def initial_guess(self, state: SolveState) -> np.ndarray | None:
        del state
        return None

    def solve_override(
        self,
        cache: "_SolverCache",
        state: SolveState,
        *,
        residual_log: str | None = None,
    ) -> tuple[int, float] | None:
        del cache, state, residual_log
        return None

    def should_rebuild_pc(self, state: SolveState) -> bool:
        return state.pattern_changed

    def post_solve(self, state: SolveState, iterations: int, residual: float) -> None:
        del state, iterations, residual


class DefaultPressurePolicy(PressureSolvePolicy):
    """Baseline policy matching the current fixed CG+ICC backend."""

    def configure_ksp(self, ksp: PETSc.KSP, A: PETSc.Mat, state: SolveState) -> None:
        del A, state
        ksp.setType(PETSc.KSP.Type.CG)
        ksp.setInitialGuessNonzero(True)
        ksp.getPC().setType(PETSc.PC.Type.ICC)
        ksp.setNormType(PETSc.KSP.NormType.NORM_UNPRECONDITIONED)
        ksp.setTolerances(
            rtol=float(os.environ.get("BASILISK_PETSC4PY_RTOL", "1e-10")),
            atol=float(os.environ.get("BASILISK_PETSC4PY_ATOL", "0.0")),
            max_it=int(os.environ.get("BASILISK_PETSC4PY_MAX_IT", "10000")),
        )
        ksp.setFromOptions()


class GAMGPressurePolicy(DefaultPressurePolicy):
    """Convenience policy for CG+GAMG."""

    def configure_ksp(self, ksp: PETSc.KSP, A: PETSc.Mat, state: SolveState) -> None:
        super().configure_ksp(ksp, A, state)
        ksp.getPC().setType(PETSc.PC.Type.GAMG)


class PreviousStepGuessPolicy(DefaultPressurePolicy):
    """Example policy that explicitly reuses the previous pressure vector."""

    def initial_guess(self, state: SolveState) -> np.ndarray | None:
        del state
        return None


class _HyDEAWorkerClient:
    def __init__(
        self,
        *,
        python: str,
        worker: str,
        model_state: str,
        model_dir: str,
        device: str = "cpu",
        n: int = 192,
    ):
        self.python = python
        self.worker = worker
        self.model_state = model_state
        self.model_dir = model_dir
        self.device = device
        self.n = n
        self._process: subprocess.Popen[bytes] | None = None

    def close(self) -> None:
        process = self._process
        self._process = None
        if process is None:
            return
        try:
            process.stdin.close() if process.stdin else None
        except Exception:
            pass
        try:
            process.terminate()
        except Exception:
            pass

    def _start(self) -> subprocess.Popen[bytes]:
        if self._process is not None and self._process.poll() is None:
            return self._process

        command = [
            self.python,
            self.worker,
            "--model-state",
            self.model_state,
            "--model-dir",
            self.model_dir,
            "--device",
            self.device,
            "--n",
            str(self.n),
        ]
        env = os.environ.copy()
        env.pop("PYTHONHOME", None)
        env.pop("PYTHONPATH", None)
        env.pop("PYTHONNOUSERSITE", None)
        self._process = subprocess.Popen(
            command,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=sys.stderr,
            env=env,
        )
        return self._process

    @staticmethod
    def _read_exact(stream: Any, size: int) -> bytes:
        chunks = []
        remaining = size
        while remaining:
            chunk = stream.read(remaining)
            if not chunk:
                raise RuntimeError("HyDEA worker exited while reading response")
            chunks.append(chunk)
            remaining -= len(chunk)
        return b"".join(chunks)

    def infer(self, rhs: np.ndarray) -> np.ndarray:
        process = self._start()
        if process.stdin is None or process.stdout is None:
            raise RuntimeError("HyDEA worker pipes are not available")

        rhs = np.asarray(rhs, dtype=np.float64)
        process.stdin.write(struct.pack("<i", rhs.size))
        process.stdin.write(rhs.tobytes(order="C"))
        process.stdin.flush()

        status, nvalues = struct.unpack("<ii", self._read_exact(process.stdout, 8))
        if status != 0:
            raise RuntimeError(f"HyDEA worker returned status {status}")
        data = self._read_exact(process.stdout, nvalues*np.dtype(np.float64).itemsize)
        return np.frombuffer(data, dtype=np.float64).copy()


class HyDEAPressureInitialGuessPolicy(DefaultPressurePolicy):
    """Use HyDEA directions with line-search updates, interleaved with CG+ICC."""

    def __init__(
        self,
        *,
        python: str | None = None,
        worker: str | None = None,
        model_state: str | None = None,
        model_dir: str | None = None,
        device: str | None = None,
        n: int = 192,
    ):
        super().__init__()
        root = "/home/user/basilisk/ML/HyDEA"
        self.n = n
        self.expected_size = n*n
        self._warned = False
        self.num_cgtype = int(os.environ.get("BASILISK_HYDEA_NUM_CGTYPE", "3"))
        self.num_dlsm = int(os.environ.get("BASILISK_HYDEA_NUM_DLSM", "2"))
        self.initial_ml_steps = int(os.environ.get("BASILISK_HYDEA_INITIAL_ML_STEPS", "0"))
        self.initial_ml_switch_atol = float(os.environ.get(
            "BASILISK_HYDEA_INITIAL_ML_SWITCH_ATOL",
            "0.0",
        ))
        self.max_it = int(os.environ.get("BASILISK_HYDEA_MAX_IT", "800"))
        self.atol = float(os.environ.get("BASILISK_HYDEA_ATOL", "1e-6"))
        self.rtol = float(os.environ.get("BASILISK_HYDEA_RTOL", "1e-9"))
        self.client = _HyDEAWorkerClient(
            python=python or os.environ.get(
                "BASILISK_HYDEA_PYTHON",
                "/home/user/miniconda3/envs/ML4CFD/bin/python",
            ),
            worker=worker or os.environ.get(
                "BASILISK_HYDEA_WORKER",
                "/home/user/basilisk/src/petsc/hydea_inference_worker.py",
            ),
            model_state=model_state or os.environ.get(
                "BASILISK_HYDEA_MODEL",
                f"{root}/BHM_model/1000.state",
            ),
            model_dir=model_dir or os.environ.get(
                "BASILISK_HYDEA_MODEL_DIR",
                f"{root}/Training_code",
            ),
            device=device or os.environ.get("BASILISK_HYDEA_DEVICE", "cpu"),
            n=n,
        )
        atexit.register(self.client.close)

    def initial_guess(self, state: SolveState) -> np.ndarray | None:
        del state
        return None

    def solve_override(
        self,
        cache: "_SolverCache",
        state: SolveState,
        *,
        residual_log: str | None = None,
    ) -> tuple[int, float] | None:
        if state.n != self.expected_size:
            if not self._warned:
                print(
                    f"HyDEA disabled: expected {self.expected_size} rows for a "
                    f"{self.n}x{self.n} grid, got {state.n}",
                    file=sys.stderr,
                )
                self._warned = True
            return None

        events: list[dict[str, float | int | str]] = []
        raw_residual = cache.b.duplicate()
        residual_vec = cache.b.duplicate()
        direction = cache.x.duplicate()
        a_direction = cache.b.duplicate()
        total_iterations = 0
        converged_reason = None
        initial_raw = cache.raw_residual_norm(raw_residual)

        def log_event(
            kind: str,
            iteration: int,
            residual: float,
            *,
            petsc_residual: float | None = None,
        ) -> None:
            event = {
                "kind": kind,
                "iteration": int(iteration),
                "residual": float(residual),
            }
            if petsc_residual is not None:
                event["petsc_residual"] = float(petsc_residual)
            events.append(event)

        def run_icpcg(max_it: int) -> float:
            nonlocal total_iterations, converged_reason
            if max_it <= 0:
                return cache.raw_residual_norm(raw_residual)
            try:
                cache.ksp.cancelMonitor()
            except Exception:
                pass

            def monitor(ksp: PETSc.KSP, iteration: int, residual: float) -> None:
                del ksp
                log_event("icpcg", total_iterations + iteration,
                          cache.raw_residual_norm(raw_residual),
                          petsc_residual=residual)

            cache.ksp.setType(PETSc.KSP.Type.CG)
            cache.ksp.getPC().setType(PETSc.PC.Type.ICC)
            cache.ksp.setInitialGuessNonzero(True)
            cache.ksp.setNormType(PETSc.KSP.NormType.NORM_UNPRECONDITIONED)
            cache.ksp.setTolerances(
                rtol=self.rtol,
                atol=self.atol,
                max_it=max_it,
            )
            cache.ksp.setMonitor(monitor)
            cache.ksp.solve(cache.b, cache.x)
            converged_reason = int(cache.ksp.getConvergedReason())
            local_iterations = int(cache.ksp.getIterationNumber())
            final_iteration = total_iterations + local_iterations
            final_raw = cache.raw_residual_norm(raw_residual)
            final_petsc = float(cache.ksp.getResidualNorm())
            if local_iterations > 0:
                if events and events[-1]["kind"] == "icpcg" and events[-1]["iteration"] == final_iteration:
                    events[-1]["residual"] = final_raw
                    events[-1]["petsc_residual"] = final_petsc
                else:
                    log_event("icpcg", final_iteration, final_raw,
                              petsc_residual=final_petsc)
            total_iterations += local_iterations
            return final_petsc

        def run_dlsm_step() -> float:
            nonlocal total_iterations
            cache.A.mult(cache.x, residual_vec)
            residual_vec.scale(-1.0)
            residual_vec.axpy(1.0, cache.b)
            residual_array = residual_vec.getArray(readonly=True).copy()
            residual_norm = float(np.linalg.norm(residual_array))
            if residual_norm <= 0.0:
                return 0.0

            model_input = residual_array/residual_norm
            q = self.client.infer(model_input)
            if q.shape != (self.expected_size,):
                raise ValueError(f"HyDEA returned direction shape {q.shape}, expected {(self.expected_size,)}")
            q = np.asarray(q, dtype=np.float64)
            q -= float(np.mean(q))
            direction.getArray()[:] = q
            cache.nullspace.remove(direction)
            cache.A.mult(direction, a_direction)
            rq = float(direction.dot(residual_vec))
            qAq = float(direction.dot(a_direction))
            if not np.isfinite(rq) or not np.isfinite(qAq) or qAq == 0.0:
                raise RuntimeError(f"invalid HyDEA line-search scalars: rq={rq}, qAq={qAq}")
            alpha = rq/qAq
            cache.x.axpy(alpha, direction)
            total_iterations += 1
            raw = cache.raw_residual_norm(raw_residual)
            log_event("ml", total_iterations, raw, petsc_residual=raw)
            return raw

        if self.initial_ml_steps > 0:
            residual = initial_raw
            for _ in range(self.initial_ml_steps):
                if residual <= self.atol or total_iterations >= self.max_it:
                    break
                residual = run_dlsm_step()
                if (
                    self.initial_ml_switch_atol > 0.0
                    and residual <= self.initial_ml_switch_atol
                    and residual > self.atol
                ):
                    break
            if residual > self.atol and total_iterations < self.max_it:
                residual = run_icpcg(self.max_it - total_iterations)
        else:
            residual = run_icpcg(self.num_cgtype)
            while residual > self.atol and total_iterations < self.max_it:
                for _ in range(self.num_dlsm):
                    if residual <= self.atol or total_iterations >= self.max_it:
                        break
                    residual = run_dlsm_step()
                if residual <= self.atol or total_iterations >= self.max_it:
                    break
                residual = run_icpcg(self.num_cgtype)

        try:
            cache.ksp.cancelMonitor()
        except Exception:
            pass
        policy_residual = float(residual)
        self.post_solve(state, total_iterations, policy_residual)
        if residual_log:
            with open(residual_log, "a", encoding="utf-8") as stream:
                stream.write(json.dumps({
                    "step": state.step,
                    "n": state.n,
                    "nnz": state.nnz,
                    "iterations": total_iterations,
                    "residual": policy_residual,
                    "raw_initial_residual": initial_raw,
                    "raw_final_residual": events[-1]["residual"] if events else residual,
                    "petsc_final_residual": events[-1].get("petsc_residual", residual) if events else residual,
                    "converged_reason": converged_reason,
                    "history": [event["residual"] for event in events],
                    "petsc_history": [event.get("petsc_residual", event["residual"]) for event in events],
                    "events": events,
                    "policy": type(self).__name__,
                    "hydea_num_cgtype": self.num_cgtype,
                    "hydea_num_dlsm": self.num_dlsm,
                    "hydea_initial_ml_steps": self.initial_ml_steps,
                    "hydea_initial_ml_switch_atol": self.initial_ml_switch_atol,
                }) + "\n")
        return total_iterations, policy_residual

class MLGuidedPolicy(PressureSolvePolicy):
    """Policy driven by an observer plus a Python callable/model.

    The model receives either ``model(observation)`` or
    ``model(observation, state)`` and returns a decision dictionary.
    Supported decision keys include:

    * ``ksp_type``
    * ``pc_type``
    * ``rtol``
    * ``atol``
    * ``max_it``
    * ``initial_guess``
    * ``rebuild_pc``
    """

    def __init__(
        self,
        model: Any,
        observer: PressureObserver | None = None,
        fallback_policy: PressureSolvePolicy | None = None,
    ):
        self.model = model
        self.observer = observer or DefaultPressureObserver()
        self.fallback_policy = fallback_policy or DefaultPressurePolicy()
        self._decision_step: int | None = None
        self._decision: dict[str, Any] = {}
        self._observation: dict[str, Any] | None = None

    @property
    def last_observation(self) -> dict[str, Any] | None:
        return self._observation

    @property
    def last_decision(self) -> dict[str, Any]:
        return dict(self._decision)

    def _call_model(self, observation: dict[str, Any], state: SolveState) -> dict[str, Any]:
        try:
            signature = inspect.signature(self.model)
            nargs = len(signature.parameters)
        except (TypeError, ValueError):
            nargs = 2
        result = self.model(observation, state) if nargs >= 2 else self.model(observation)
        if result is None:
            return {}
        if not isinstance(result, dict):
            raise TypeError("MLGuidedPolicy model must return a dict or None")
        return result

    def _decision_for(self, state: SolveState) -> dict[str, Any]:
        if self._decision_step == state.step:
            state.observation = self._observation
            state.decision = self._decision
            return self._decision

        observation = self.observer.observe(state)
        decision = self._call_model(observation, state)
        self._observation = observation
        self._decision = decision
        self._decision_step = state.step
        state.observation = observation
        state.decision = decision
        return decision

    def configure_ksp(self, ksp: PETSc.KSP, A: PETSc.Mat, state: SolveState) -> None:
        self.fallback_policy.configure_ksp(ksp, A, state)
        decision = self._decision_for(state)

        ksp_type = decision.get("ksp_type")
        if ksp_type is not None:
            ksp.setType(ksp_type)

        pc_type = decision.get("pc_type")
        if pc_type is not None:
            ksp.getPC().setType(pc_type)

        tolerances = {}
        if "rtol" in decision:
            tolerances["rtol"] = float(decision["rtol"])
        if "atol" in decision:
            tolerances["atol"] = float(decision["atol"])
        if "max_it" in decision:
            tolerances["max_it"] = int(decision["max_it"])
        if tolerances:
            ksp.setTolerances(**tolerances)

    def initial_guess(self, state: SolveState) -> np.ndarray | None:
        decision = self._decision_for(state)
        guess = decision.get("initial_guess")
        if guess is None:
            return self.fallback_policy.initial_guess(state)
        guess_array = np.asarray(guess, dtype=np.float64)
        if guess_array.shape != state.solution.shape:
            raise ValueError(
                f"initial_guess has shape {guess_array.shape}, expected {state.solution.shape}"
            )
        return guess_array

    def should_rebuild_pc(self, state: SolveState) -> bool:
        decision = self._decision_for(state)
        if "rebuild_pc" in decision:
            return bool(decision["rebuild_pc"])
        return self.fallback_policy.should_rebuild_pc(state)

    def post_solve(self, state: SolveState, iterations: int, residual: float) -> None:
        self.fallback_policy.post_solve(state, iterations, residual)


class TorchMLPolicy(MLGuidedPolicy):
    """MLGuidedPolicy wrapper for torch models.

    The wrapped model receives a tensor created from ``feature_vector(observation)``.
    The model output can be either:

    * a dict-like object already containing solver decisions, or
    * a tensor/array interpreted by ``decode_output``.
    """

    def __init__(
        self,
        model: Any,
        observer: PressureObserver | None = None,
        fallback_policy: PressureSolvePolicy | None = None,
        *,
        feature_keys: tuple[str, ...] | list[str] | None = None,
        device: str | None = None,
        dtype: Any = None,
        decode_output: Any = None,
    ):
        if torch is None:
            raise ModuleNotFoundError("TorchMLPolicy requires torch to be installed")
        super().__init__(model, observer=observer, fallback_policy=fallback_policy)
        self.feature_keys = tuple(feature_keys or DEFAULT_FEATURE_KEYS)
        self.device = torch.device(device) if device is not None else torch.device("cpu")
        self.dtype = dtype or torch.float32
        self.decode_output = decode_output or self._default_decode_output
        if hasattr(self.model, "to"):
            self.model = self.model.to(self.device)
        if hasattr(self.model, "eval"):
            self.model.eval()

    def _call_model(self, observation: dict[str, Any], state: SolveState) -> dict[str, Any]:
        del state
        features = feature_vector(observation, self.feature_keys, dtype=np.float32)
        tensor = torch.as_tensor(features, dtype=self.dtype, device=self.device).unsqueeze(0)
        with torch.no_grad():
            raw = self.model(tensor)
        if isinstance(raw, dict):
            return raw
        return self.decode_output(raw, observation)

    @staticmethod
    def _default_decode_output(raw: Any, observation: dict[str, Any]) -> dict[str, Any]:
        del observation
        if hasattr(raw, "detach"):
            raw = raw.detach()
        if hasattr(raw, "cpu"):
            raw = raw.cpu()
        if hasattr(raw, "numpy"):
            raw = raw.numpy()
        array = np.asarray(raw).reshape(-1)
        if array.size == 0:
            return {}

        decision: dict[str, Any] = {}
        if array.size >= 1:
            decision["rebuild_pc"] = bool(array[0] > 0.0)
        if array.size >= 2:
            decision["pc_type"] = PETSc.PC.Type.GAMG if array[1] > 0.0 else PETSc.PC.Type.ICC
        if array.size >= 3:
            # Map unconstrained output to a practical tolerance band.
            decision["rtol"] = float(10.0 ** np.clip(array[2], -10.0, -3.0))
        return decision


class _SolverCache:
    def __init__(
        self,
        n: int,
        ia: np.ndarray,
        ja: np.ndarray,
        values: np.ndarray,
        policy: PressureSolvePolicy,
        state: SolveState,
    ):
        self.n = n
        self.ia = np.array(ia, dtype=np.int32, copy=True)
        self.ja = np.array(ja, dtype=np.int32, copy=True)
        self.A = PETSc.Mat().createAIJ(
            size=(n, n),
            csr=(self.ia, self.ja, np.array(values, dtype=np.float64, copy=True)),
            comm=PETSc.COMM_SELF,
        )
        self.A.setOption(PETSc.Mat.Option.KEEP_NONZERO_PATTERN, True)
        self.nullspace = PETSc.NullSpace().create(constant=True, comm=PETSc.COMM_SELF)
        self.A.setNullSpace(self.nullspace)
        self.A.setNearNullSpace(self.nullspace)
        self.b = PETSc.Vec().createSeq(n, comm=PETSc.COMM_SELF)
        self.x = PETSc.Vec().createSeq(n, comm=PETSc.COMM_SELF)
        self.ksp = PETSc.KSP().create(comm=PETSc.COMM_SELF)
        self.ksp.setOperators(self.A)
        self.reconfigure(policy, state)

    def reconfigure(self, policy: PressureSolvePolicy, state: SolveState) -> None:
        state.matrix = self.A
        state.ksp = self.ksp
        state.pc = self.ksp.getPC()
        policy.configure_ksp(self.ksp, self.A, state)

    def matches(self, n: int, ia: np.ndarray, ja: np.ndarray) -> bool:
        return self.n == n and np.array_equal(self.ia, ia) and np.array_equal(self.ja, ja)

    def update_matrix(self, ia: np.ndarray, ja: np.ndarray, values: np.ndarray) -> None:
        self.A.zeroEntries()
        self.A.setValuesCSR(ia, ja, values, addv=PETSc.InsertMode.INSERT_VALUES)
        self.A.assemblyBegin(PETSc.Mat.AssemblyType.FINAL_ASSEMBLY)
        self.A.assemblyEnd(PETSc.Mat.AssemblyType.FINAL_ASSEMBLY)

    def raw_residual_norm(self, work: PETSc.Vec) -> float:
        self.A.mult(self.x, work)
        work.axpy(-1.0, self.b)
        return float(work.norm())

    def solve(
        self,
        rhs: np.ndarray,
        solution: np.ndarray,
        policy: PressureSolvePolicy,
        state: SolveState,
    ) -> tuple[int, float]:
        residual_history: list[float] = []
        petsc_residual_history: list[float] = []
        residual_log = os.environ.get("BASILISK_PETSC4PY_RESIDUAL_LOG")
        raw_residual = self.b.duplicate() if residual_log else None
        try:
            self.ksp.cancelMonitor()
        except Exception:
            pass

        if residual_log:
            def monitor(ksp: PETSc.KSP, iteration: int, residual: float) -> None:
                del ksp, iteration
                residual_history.append(self.raw_residual_norm(raw_residual))
                petsc_residual_history.append(float(residual))

            self.ksp.setMonitor(monitor)

        self.b.placeArray(rhs)
        self.x.placeArray(solution)
        try:
            self.nullspace.remove(self.b)
            override = policy.solve_override(self, state, residual_log=residual_log)
            if override is not None:
                return override

            guess = policy.initial_guess(state)
            if guess is not None:
                solution[:] = guess
            ml_residual = None
            if residual_log and guess is not None:
                ml_residual = self.raw_residual_norm(raw_residual)
            self.ksp.solve(self.b, self.x)
            iterations = int(self.ksp.getIterationNumber())
            residual = float(self.ksp.getResidualNorm())
            converged_reason = int(self.ksp.getConvergedReason())
            if residual_log and iterations > 0:
                final_raw_residual = self.raw_residual_norm(raw_residual)
                if len(residual_history) < iterations + 1:
                    residual_history.append(final_raw_residual)
                    petsc_residual_history.append(residual)
                else:
                    residual_history[-1] = final_raw_residual
                    petsc_residual_history[-1] = residual
            policy.post_solve(state, iterations, residual)
            if residual_log:
                with open(residual_log, "a", encoding="utf-8") as stream:
                    stream.write(json.dumps({
                        "step": state.step,
                        "n": state.n,
                        "nnz": state.nnz,
                        "iterations": iterations,
                        "residual": residual,
                        "history": residual_history,
                        "petsc_history": petsc_residual_history,
                        "ml_residual": ml_residual,
                        "policy": type(policy).__name__,
                        "converged_reason": converged_reason,
                    }) + "\n")
            return iterations, residual
        finally:
            self.x.resetArray()
            self.b.resetArray()


def _policy_from_env() -> PressureSolvePolicy:
    name = os.environ.get("BASILISK_PETSC4PY_POLICY", "").strip().lower()
    if name in {"hydea", "hydea_initial_guess", "hydea-initial-guess"}:
        return HyDEAPressureInitialGuessPolicy()
    if name == "gamg":
        return GAMGPressurePolicy()
    return DefaultPressurePolicy()


_cache: _SolverCache | None = None
_policy: PressureSolvePolicy = _policy_from_env()
_solve_count = 0
_last_iterations: int | None = None
_last_residual: float | None = None


def get_policy() -> PressureSolvePolicy:
    return _policy


def set_policy(policy: PressureSolvePolicy) -> None:
    if not isinstance(policy, PressureSolvePolicy):
        raise TypeError("policy must inherit from PressureSolvePolicy")
    global _policy
    _policy = policy


def reset_policy() -> None:
    global _policy
    _policy = DefaultPressurePolicy()


def clear_cache() -> None:
    global _cache, _solve_count, _last_iterations, _last_residual
    _cache = None
    _solve_count = 0
    _last_iterations = None
    _last_residual = None


def observe(state: SolveState, observer: PressureObserver | None = None) -> dict[str, Any]:
    observer = observer or DefaultPressureObserver()
    return observer.observe(state)


def solve_csr(
    n: int,
    ia_buffer: Any,
    ja_buffer: Any,
    a_buffer: Any,
    rhs_buffer: Any,
    x_buffer: Any,
) -> tuple[int, float]:
    ia = np.frombuffer(ia_buffer, dtype=np.int32, count=n + 1)
    nnz = int(ia[-1])
    ja = np.frombuffer(ja_buffer, dtype=np.int32, count=nnz)
    values = np.frombuffer(a_buffer, dtype=np.float64, count=nnz)
    rhs = np.frombuffer(rhs_buffer, dtype=np.float64, count=n)
    solution = np.frombuffer(x_buffer, dtype=np.float64, count=n)

    global _cache, _solve_count, _last_iterations, _last_residual
    pattern_changed = _cache is None or not _cache.matches(n, ia, ja)
    state = SolveState(
        step=_solve_count,
        n=n,
        nnz=nnz,
        ia=ia,
        ja=ja,
        values=values,
        rhs=rhs,
        solution=solution,
        pattern_changed=pattern_changed,
        previous_iterations=_last_iterations,
        previous_residual=_last_residual,
        cache=_cache,
    )

    if _cache is None or pattern_changed or _policy.should_rebuild_pc(state):
        _cache = _SolverCache(n, ia, ja, values, _policy, state)
        state.cache = _cache
    else:
        state.cache = _cache
        _cache.reconfigure(_policy, state)

    _cache.update_matrix(ia, ja, values)
    iterations, residual = _cache.solve(rhs, solution, _policy, state)

    _solve_count += 1
    _last_iterations = iterations
    _last_residual = residual
    return iterations, residual
