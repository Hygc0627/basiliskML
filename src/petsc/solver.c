#include "solver.h"

#include <petscksp.h>
#include <stdlib.h>
#include <string.h>

static int petsc_initialized_here = 0;

typedef struct {
  int ready;
  int n;
  int nnz;
  int * ia;
  int * ja;
  Mat A;
  Vec b;
  Vec sol;
  KSP ksp;
  MatNullSpace nullspace;
} BasiliskPetscCache;

static BasiliskPetscCache cache = {0};

static int petsc_init_if_needed (void)
{
  PetscBool initialized = PETSC_FALSE;
  PetscErrorCode ierr = PetscInitialized (&initialized);
  if (ierr)
    return (int) ierr;
  if (!initialized) {
    ierr = PetscInitializeNoArguments();
    if (ierr)
      return (int) ierr;
    petsc_initialized_here = 1;
  }
  return 0;
}

static void petsc_cache_destroy (void)
{
  if (cache.ksp)
    KSPDestroy (&cache.ksp);
  if (cache.nullspace)
    MatNullSpaceDestroy (&cache.nullspace);
  if (cache.b)
    VecDestroy (&cache.b);
  if (cache.sol)
    VecDestroy (&cache.sol);
  if (cache.A)
    MatDestroy (&cache.A);
  free (cache.ia);
  free (cache.ja);
  cache = (BasiliskPetscCache){0};
}

static int petsc_pattern_matches (int n, const int * ia, const int * ja)
{
  if (!cache.ready || cache.n != n || cache.nnz != ia[n])
    return 0;
  return !memcmp (cache.ia, ia, (n + 1)*sizeof(int)) &&
    !memcmp (cache.ja, ja, cache.nnz*sizeof(int));
}

static int petsc_cache_create (int n, const int * ia, const int * ja)
{
  PetscErrorCode ierr = 0;
  PetscInt * nnz = NULL;
  PC pc = NULL;

  petsc_cache_destroy();

  cache.n = n;
  cache.nnz = ia[n];
  cache.ia = (int *) malloc ((n + 1)*sizeof(int));
  cache.ja = (int *) malloc (cache.nnz*sizeof(int));
  nnz = (PetscInt *) malloc (n*sizeof(PetscInt));
  if (!cache.ia || !cache.ja || !nnz) {
    ierr = PETSC_ERR_MEM;
    goto cleanup;
  }

  memcpy (cache.ia, ia, (n + 1)*sizeof(int));
  memcpy (cache.ja, ja, cache.nnz*sizeof(int));
  for (int row = 0; row < n; row++)
    nnz[row] = (PetscInt) (ia[row + 1] - ia[row]);

  ierr = MatCreateSeqAIJ (PETSC_COMM_SELF, n, n, 0, nnz, &cache.A);
  if (ierr) goto cleanup;
  ierr = MatSetOption (cache.A, MAT_KEEP_NONZERO_PATTERN, PETSC_TRUE);
  if (ierr) goto cleanup;

  ierr = MatNullSpaceCreate (PETSC_COMM_SELF, PETSC_TRUE, 0, NULL, &cache.nullspace);
  if (ierr) goto cleanup;
  ierr = MatSetNullSpace (cache.A, cache.nullspace);
  if (ierr) goto cleanup;
  ierr = MatSetNearNullSpace (cache.A, cache.nullspace);
  if (ierr) goto cleanup;

  ierr = VecCreateSeq (PETSC_COMM_SELF, n, &cache.b);
  if (ierr) goto cleanup;
  ierr = VecDuplicate (cache.b, &cache.sol);
  if (ierr) goto cleanup;

  ierr = KSPCreate (PETSC_COMM_SELF, &cache.ksp);
  if (ierr) goto cleanup;
  ierr = KSPSetOperators (cache.ksp, cache.A, cache.A);
  if (ierr) goto cleanup;
  ierr = KSPSetType (cache.ksp, KSPCG);
  if (ierr) goto cleanup;
  ierr = KSPSetInitialGuessNonzero (cache.ksp, PETSC_TRUE);
  if (ierr) goto cleanup;
  ierr = KSPSetReusePreconditioner (cache.ksp, PETSC_TRUE);
  if (ierr) goto cleanup;
  ierr = KSPGetPC (cache.ksp, &pc);
  if (ierr) goto cleanup;
  ierr = PCSetType (pc, PCICC);
  if (ierr) goto cleanup;
  ierr = KSPSetTolerances (cache.ksp, 1e-10, PETSC_DEFAULT, PETSC_DEFAULT, 10000);
  if (ierr) goto cleanup;
  ierr = KSPSetFromOptions (cache.ksp);
  if (ierr) goto cleanup;

  cache.ready = 1;

cleanup:
  free (nnz);
  if (ierr)
    petsc_cache_destroy();
  return (int) ierr;
}

static int petsc_cache_update_matrix (const double * a)
{
  PetscErrorCode ierr = MatZeroEntries (cache.A);
  if (ierr)
    return (int) ierr;

  for (int row = 0; row < cache.n; row++) {
    PetscInt prow = (PetscInt) row;
    PetscInt ncols = (PetscInt) (cache.ia[row + 1] - cache.ia[row]);
    if (ncols == 0)
      continue;
    ierr = MatSetValues (cache.A, 1, &prow, ncols,
                         (const PetscInt *) (cache.ja + cache.ia[row]),
                         (const PetscScalar *) (a + cache.ia[row]),
                         INSERT_VALUES);
    if (ierr)
      return (int) ierr;
  }

  ierr = MatAssemblyBegin (cache.A, MAT_FINAL_ASSEMBLY);
  if (ierr)
    return (int) ierr;
  ierr = MatAssemblyEnd (cache.A, MAT_FINAL_ASSEMBLY);
  return (int) ierr;
}

int basilisk_petsc_solve_csr (int n,
                              const int * ia,
                              const int * ja,
                              const double * a,
                              const double * rhs,
                              double * x,
                              BasiliskPetscSolveInfo * info)
{
  PetscErrorCode ierr = petsc_init_if_needed();
  if (ierr)
    return (int) ierr;

  if (!petsc_pattern_matches (n, ia, ja)) {
    ierr = petsc_cache_create (n, ia, ja);
    if (ierr)
      return (int) ierr;
  }

  ierr = petsc_cache_update_matrix (a);
  if (ierr)
    return (int) ierr;

  ierr = VecPlaceArray (cache.b, (PetscScalar *) rhs);
  if (ierr)
    return (int) ierr;
  ierr = VecPlaceArray (cache.sol, (PetscScalar *) x);
  if (ierr) {
    VecResetArray (cache.b);
    return (int) ierr;
  }

  ierr = MatNullSpaceRemove (cache.nullspace, cache.b);
  if (ierr)
    goto cleanup_arrays;
  ierr = KSPSolve (cache.ksp, cache.b, cache.sol);
  if (ierr)
    goto cleanup_arrays;

  if (info) {
    PetscInt its = 0;
    PetscReal residual = 0.;
    ierr = KSPGetIterationNumber (cache.ksp, &its);
    if (ierr)
      goto cleanup_arrays;
    ierr = KSPGetResidualNorm (cache.ksp, &residual);
    if (ierr)
      goto cleanup_arrays;
    info->iterations = (int) its;
    info->residual = (double) residual;
  }

cleanup_arrays:
  {
    PetscErrorCode ierr2 = VecResetArray (cache.sol);
    PetscErrorCode ierr3 = VecResetArray (cache.b);
    if (!ierr && ierr2)
      ierr = ierr2;
    if (!ierr && ierr3)
      ierr = ierr3;
  }
  return (int) ierr;
}
