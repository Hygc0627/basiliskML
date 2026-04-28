#ifndef BASILISK_CENTERED_PETSC4PY_H
#define BASILISK_CENTERED_PETSC4PY_H

/**
# Incompressible Navier--Stokes solver with a petsc4py pressure projection

This wrapper switches the pressure projection backend from Basilisk's
multigrid solver to a Python/petsc4py backend implemented in
[petsc/pressure-petsc4py.h](../petsc/pressure-petsc4py.h).

Current Phase 1 limitations:

* single-process only,
* uniform Cartesian/multigrid grids only,
* no embedded boundaries,
* no axisymmetric geometry.

Unsupported configurations fall back automatically to the standard
multigrid projection. */

#define BASILISK_USE_PETSC4PY_PROJECT 1
#include "centered.h"

#endif
