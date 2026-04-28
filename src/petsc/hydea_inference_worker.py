from __future__ import annotations

import argparse
import contextlib
import os
import struct
import sys

import numpy as np
import torch


def _read_exact(size: int) -> bytes:
    chunks = []
    remaining = size
    stream = sys.stdin.buffer
    while remaining:
        chunk = stream.read(remaining)
        if not chunk:
            if remaining == size:
                raise EOFError
            raise RuntimeError("unexpected EOF while reading HyDEA request")
        chunks.append(chunk)
        remaining -= len(chunk)
    return b"".join(chunks)


def _write_direction(direction: np.ndarray) -> None:
    direction = np.asarray(direction, dtype=np.float64).reshape(-1)
    sys.stdout.buffer.write(struct.pack("<ii", 0, direction.size))
    sys.stdout.buffer.write(direction.tobytes(order="C"))
    sys.stdout.buffer.flush()


def _write_error() -> None:
    sys.stdout.buffer.write(struct.pack("<ii", 1, 0))
    sys.stdout.buffer.flush()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model-state", required=True)
    parser.add_argument("--model-dir", required=True)
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--n", type=int, default=192)
    args = parser.parse_args()

    sys.argv = [sys.argv[0], "--cuda", "False"]
    sys.path.insert(0, args.model_dir)
    with open(os.devnull, "w", encoding="utf-8") as devnull:
        with contextlib.redirect_stdout(devnull):
            import get_params  # noqa: PLC0415
            from fluidmodel import get_Net  # noqa: PLC0415

    get_params.params.cuda = False
    device = torch.device(args.device)
    model = get_Net(get_params.params).to(device)
    state = torch.load(args.model_state, map_location=device)
    model.load_state_dict(state["model0"])
    model.eval()

    locations = [
        np.linspace(0, 1, args.n, dtype=np.float32),
        np.linspace(0, 1, args.n, dtype=np.float32),
    ]
    location = np.vstack([xx.ravel() for xx in np.meshgrid(*locations)]).T
    trunk = torch.from_numpy(location.astype(np.float32)).to(device)

    expected = args.n*args.n
    while True:
        try:
            header = _read_exact(4)
        except EOFError:
            return 0

        try:
            (nvalues,) = struct.unpack("<i", header)
            rhs_data = _read_exact(nvalues*np.dtype(np.float64).itemsize)
            if nvalues != expected:
                raise ValueError(f"expected {expected} RHS values, got {nvalues}")
            residual = np.frombuffer(rhs_data, dtype=np.float64).astype(np.float32, copy=True)
            tensor = torch.from_numpy(residual.reshape(1, 1, args.n, args.n)).to(device)
            with torch.no_grad():
                direction = model(tensor, trunk).detach().cpu().numpy().reshape(-1)
            direction = direction.astype(np.float64, copy=False)
            direction -= np.mean(direction)
            _write_direction(direction)
        except Exception as exc:
            print(f"HyDEA worker error: {exc}", file=sys.stderr, flush=True)
            _write_error()


if __name__ == "__main__":
    raise SystemExit(main())
