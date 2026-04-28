# Basilisk + HyDEA/PETSc4py Workspace

This workspace contains a Basilisk source tree plus an experimental HyDEA/PETSc4py pressure-solver integration.

## Main Components

- `src/`
  - Basilisk source tree.
  - `src/petsc/` contains the C/Python PETSc and petsc4py bridge.
  - `src/petsc/basilisk_petsc4py_solver.py` contains the pressure-solver policy layer.
  - `src/petsc/hydea_inference_worker.py` loads the HyDEA PyTorch model for inference.
  - `src/test/hydea-split-capwave.c` is the current HyDEA-enabled split pressure Poisson test.

- `ML/HyDEA/`
  - Local copy of the HyDEA project and paper.
  - `ML/HyDEA/BHM_model/1000.state` is the model currently used by the Basilisk HyDEA policy.
  - `ML/HyDEA/Training_code/` contains the DeepONet model and training script.
  - `ML/HyDEA/Making_data/` contains the Lanczos/Ritz-vector training-data generator.
  - `ML/HyDEA/Building_matrix/` contains scripts and example matrix files for creating `DGsparse`.

## Current ML Status

The checked workspace includes a trained 192 x 192 HyDEA model:

```text
ML/HyDEA/BHM_model/1000.state
```

It does not currently include the training RHS dataset expected by:

```text
ML/HyDEA/b_rhs/_b_rhs
```

So inference with the existing model is possible, but retraining requires regenerating the training data first.

## Runtime Environment

The current local PETSc4py bridge is built against:

```text
/home/user/miniconda3/envs/ML4CFD
```

Observed package versions in that environment:

```text
Python     3.11.15
NumPy      2.4.4
PyTorch    2.10.0 CPU
PETSc      3.21.5
petsc4py   3.21.5
OpenMPI    5.0.8
GCC        9.4.0
```

Training-data generation additionally needs SciPy. The current `ML4CFD` environment did not have SciPy installed when checked.

See `docs/TRANSFER_TO_GITHUB.md` for GitHub upload/download notes and environment recreation steps.

