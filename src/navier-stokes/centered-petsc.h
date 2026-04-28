#ifndef BASILISK_CENTERED_PETSC_H
#define BASILISK_CENTERED_PETSC_H

/**
# Incompressible Navier--Stokes solver with a PETSc pressure projection

This is a convenience wrapper around [centered.h](centered.h). It
switches the pressure projection backend from Basilisk's multigrid
solver to the PETSc backend implemented in
[petsc/pressure-petsc.h](../petsc/pressure-petsc.h).

Current Phase 1 limitations:

* single-process only,
* uniform Cartesian/multigrid grids only,
* no embedded boundaries,
* no axisymmetric geometry.

Unsupported configurations fall back automatically to the standard
multigrid projection. */

#define BASILISK_USE_PETSC_PROJECT 1
#include "centered.h"

#endif
