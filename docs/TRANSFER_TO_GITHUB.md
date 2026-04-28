# Transfer And Rebuild Notes

This document records what needs to be preserved when uploading this workspace to GitHub and what is needed to run it on another machine.

## 1. Repository Layout

Recommended root repository:

```text
/home/user/basilisk
├── src/        # Basilisk source and PETSc/PETSc4py integration
└── ML/         # HyDEA assets, model, paper, and PetIBM copy
```

Important Basilisk-side files:

```text
src/petsc/Makefile
src/petsc/solver.h
src/petsc/solver.c
src/petsc/solver-petsc4py.c
src/petsc/pressure-petsc.h
src/petsc/pressure-petsc4py.h
src/petsc/basilisk_petsc4py_solver.py
src/petsc/hydea_inference_worker.py
src/navier-stokes/centered-petsc4py.h
src/test/hydea-split-capwave.c
```

Important HyDEA files:

```text
ML/HyDEA/BHM_model/1000.state
ML/HyDEA/Training_code/
ML/HyDEA/Making_data/
ML/HyDEA/Building_matrix/
ML/HyDEA/README.md
ML/HyDEA/Bai和Bian - 2025 - Hybrid deep learning and iterative methods for accelerated solutions of viscous incompressible flow.pdf
```

## 2. Large Files

The workspace contains large files that should not be committed as ordinary Git blobs. Use Git LFS for at least:

```text
*.state
*.bin
*.h5
*.tar
*.zip
*.pdf
```

The included `.gitattributes` marks these patterns for Git LFS.

Install and enable Git LFS before running `git add` on the model file. Without Git LFS, GitHub will reject `ML/HyDEA/BHM_model/1000.state` because it is larger than 100 MB.

Very large or duplicate files removed during cleanup:

```text
ML/HyDEA.tar
ML/HyDEA/petibm.zip
ML/HyDEA/Training_code/Logger/.../states/1000.state
ML/HyDEA/PetIBM/examples/*/Logger/.../states/1000.state
```

The required runtime model is retained and should be stored with Git LFS:

```text
ML/HyDEA/BHM_model/1000.state
```

## 3. Directory Strategy

This workspace is prepared as a single ordinary Git repository rooted at:

```text
/home/user/basilisk
```

The previous nested Git metadata under `ML/HyDEA/.git` and `ML/HyDEA/PetIBM/.git` has been removed. `ML/HyDEA` and `ML/HyDEA/PetIBM` should now be committed as ordinary directories in the root repository.

## 4. Environment

The current runtime bridge assumes a Conda environment named `ML4CFD` with Python 3.11, PETSc, petsc4py, OpenMPI, NumPy, and PyTorch.

Create a similar environment:

```bash
conda create -n ML4CFD -c conda-forge python=3.11 numpy petsc petsc4py openmpi matplotlib -y
conda install -n ML4CFD -c conda-forge pytorch scipy tensorboard -y
```

If PyTorch is not available from `conda-forge` on the target machine, install it from the PyTorch channel or with pip according to the target CPU/GPU setup.

Training-data generation requires SciPy:

```bash
conda install -n ML4CFD -c conda-forge scipy -y
```

## 5. Required Environment Variables

Set Basilisk paths after cloning:

```bash
export BASILISK=/path/to/basilisk/src
export PATH="$BASILISK:$PATH"
```

For the embedded Python bridge:

```bash
export BASILISK_PYTHON_PREFIX=/path/to/miniconda3/envs/ML4CFD
export BASILISK_PETSC_LIB=/path/to/miniconda3/envs/ML4CFD/lib/libpetsc.so
```

For HyDEA inference:

```bash
export BASILISK_PETSC4PY_POLICY=hydea
export BASILISK_HYDEA_PYTHON=/path/to/miniconda3/envs/ML4CFD/bin/python
export BASILISK_HYDEA_WORKER=/path/to/basilisk/src/petsc/hydea_inference_worker.py
export BASILISK_HYDEA_MODEL=/path/to/basilisk/ML/HyDEA/BHM_model/1000.state
export BASILISK_HYDEA_MODEL_DIR=/path/to/basilisk/ML/HyDEA/Training_code
export BASILISK_HYDEA_DEVICE=cpu
```

Optional solver controls:

```bash
export BASILISK_HYDEA_NUM_CGTYPE=3
export BASILISK_HYDEA_NUM_DLSM=2
export BASILISK_HYDEA_MAX_IT=800
export BASILISK_HYDEA_ATOL=1e-6
export BASILISK_HYDEA_RTOL=1e-9
export BASILISK_PETSC4PY_RESIDUAL_LOG=/tmp/hydea_residual.jsonl
```

## 6. Hardcoded Paths To Check After Clone

Some files still contain local defaults under `/home/user/...`.

Check and update if the target machine uses a different path:

```text
src/petsc/solver-petsc4py.c
src/petsc/pressure-petsc4py.h
src/petsc/Makefile
src/petsc/basilisk_petsc4py_solver.py
src/petsc/hydea_inference_worker.py
```

The runtime environment variables above override some Python/model paths, but the compile/link line in `pressure-petsc4py.h` still points to the Conda library directory and Python ABI. If the target environment differs, edit that `#pragma autolink` line or make the target path match.

## 7. Rebuild PETSc Bridge

After installing dependencies:

```bash
cd /path/to/basilisk/src/petsc
make clean
make
```

This should create:

```text
src/petsc/libbasilisk_petsc_solver.a
src/petsc/libbasilisk_petsc4py_bridge.a
```

## 8. Build/Run HyDEA Test

Example:

```bash
cd /path/to/basilisk/src/test
qcc -I.. -O2 -Wall hydea-split-capwave.c -o hydea-split-capwave -lm
BASILISK_PETSC4PY_POLICY=hydea ./hydea-split-capwave
```

The current HyDEA runtime model is for a 192 x 192 grid. `src/test/hydea-split-capwave.c` uses `init_grid(192)` for this reason.

## 9. Training Data And Training

Training currently expects:

```text
ML/HyDEA/b_rhs/_b_rhs
```

That file is not present in this workspace. To train:

```bash
cd /path/to/basilisk/ML/HyDEA/Making_data
python create_training_data.py

cd /path/to/basilisk/ML/HyDEA/Training_code
python main.py
```

The current training scripts are written around 192 x 192. Other resolutions require at least:

- regenerating the corresponding pressure matrix,
- regenerating `_b_rhs`,
- parameterizing the hardcoded `192` values in `Training_code/DeepONet.py`,
- passing matching `--imagexsize` and `--imageysize`,
- adapting the Basilisk inference policy/worker to the same grid size.

## 10. Suggested GitHub Upload Commands

From `/path/to/basilisk`:

```bash
git init
git lfs install
git add .gitattributes .gitignore README.md docs/TRANSFER_TO_GITHUB.md environment-ML4CFD.yml
git add src ML
git status
git commit -m "Add Basilisk HyDEA PETSc4py workspace"
git branch -M main
git remote add origin git@github.com:<user>/<repo>.git
git push -u origin main
```

The nested `.git` directories have already been removed, so `ML/HyDEA` and `ML/HyDEA/PetIBM` should be added as normal folders.
