#include "solver.h"

#include <Python.h>
#include <dlfcn.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

static PyObject * petsc4py_module = NULL;
static PyObject * petsc4py_solve = NULL;
static void * petsc_dlopen_handle = NULL;

#ifndef BASILISK_DEFAULT_PYTHON_PREFIX
# define BASILISK_DEFAULT_PYTHON_PREFIX "/home/user/miniconda3/envs/ML4CFD"
#endif

#ifndef BASILISK_DEFAULT_PETSC_LIB
# define BASILISK_DEFAULT_PETSC_LIB "/home/user/miniconda3/envs/ML4CFD/lib/libpetsc.so"
#endif

static void basilisk_prepend_env_path (const char * name, const char * value)
{
  const char * current = getenv (name);
  if (current && strstr (current, value))
    return;

  char buffer[8192];
  if (current && current[0])
    snprintf (buffer, sizeof(buffer), "%s:%s", value, current);
  else
    snprintf (buffer, sizeof(buffer), "%s", value);
  setenv (name, buffer, 1);
}

static int basilisk_python_init_if_needed (void)
{
  const char * python_prefix = getenv ("BASILISK_PYTHON_PREFIX");
  if (!python_prefix || !python_prefix[0])
    python_prefix = BASILISK_DEFAULT_PYTHON_PREFIX;
  const char * petsc_lib = getenv ("BASILISK_PETSC_LIB");
  if (!petsc_lib || !petsc_lib[0])
    petsc_lib = BASILISK_DEFAULT_PETSC_LIB;

  if (!petsc_dlopen_handle) {
    petsc_dlopen_handle = dlopen (petsc_lib, RTLD_NOW | RTLD_GLOBAL);
    if (!petsc_dlopen_handle) {
      fprintf (stderr, "petsc4py bridge: dlopen(libpetsc) failed: %s\n", dlerror());
      return -1;
    }
  }

  if (!Py_IsInitialized()) {
    char libdir[1024], bindir[1024];
    snprintf (libdir, sizeof(libdir), "%s/lib", python_prefix);
    snprintf (bindir, sizeof(bindir), "%s/bin", python_prefix);
    basilisk_prepend_env_path ("LD_LIBRARY_PATH", libdir);
    basilisk_prepend_env_path ("PATH", bindir);
    setenv ("PYTHONHOME", python_prefix, 0);
    setenv ("PYTHONNOUSERSITE", "1", 0);
    Py_Initialize();
  }

  if (petsc4py_solve)
    return 0;

  PyObject * sys_path = PySys_GetObject ("path");
  if (!sys_path) {
    PyErr_Print();
    return -1;
  }

  char module_dir[1024];
  const char * basilisk = getenv ("BASILISK");
  if (basilisk && basilisk[0])
    snprintf (module_dir, sizeof(module_dir), "%s/petsc", basilisk);
  else
    snprintf (module_dir, sizeof(module_dir), "%s", "/home/user/basilisk/src/petsc");

  PyObject * py_module_dir = PyUnicode_FromString (module_dir);
  if (!py_module_dir)
    goto python_error;
  if (PySequence_Contains (sys_path, py_module_dir) == 0)
    if (PyList_Insert (sys_path, 0, py_module_dir) != 0) {
      Py_DECREF (py_module_dir);
      goto python_error;
    }
  Py_DECREF (py_module_dir);

  petsc4py_module = PyImport_ImportModule ("basilisk_petsc4py_solver");
  if (!petsc4py_module)
    goto python_error;
  petsc4py_solve = PyObject_GetAttrString (petsc4py_module, "solve_csr");
  if (!petsc4py_solve || !PyCallable_Check (petsc4py_solve))
    goto python_error;
  return 0;

python_error:
  PyErr_Print();
  Py_XDECREF (petsc4py_solve);
  Py_XDECREF (petsc4py_module);
  petsc4py_solve = NULL;
  petsc4py_module = NULL;
  return -1;
}

int basilisk_petsc4py_solve_csr (int n,
                                 const int * ia,
                                 const int * ja,
                                 const double * a,
                                 const double * rhs,
                                 double * x,
                                 BasiliskPetscSolveInfo * info)
{
  if (basilisk_python_init_if_needed() != 0)
    return -1;

  PyObject * args = NULL, * result = NULL;
  PyObject * py_n = NULL, * py_ia = NULL, * py_ja = NULL;
  PyObject * py_a = NULL, * py_rhs = NULL, * py_x = NULL;

  py_n = PyLong_FromLong (n);
  py_ia = PyMemoryView_FromMemory ((char *) ia,
                                   (Py_ssize_t) ((n + 1)*sizeof(int)),
                                   PyBUF_READ);
  py_ja = PyMemoryView_FromMemory ((char *) ja,
                                   (Py_ssize_t) (ia[n]*sizeof(int)),
                                   PyBUF_READ);
  py_a = PyMemoryView_FromMemory ((char *) a,
                                  (Py_ssize_t) (ia[n]*sizeof(double)),
                                  PyBUF_READ);
  py_rhs = PyMemoryView_FromMemory ((char *) rhs,
                                    (Py_ssize_t) (n*sizeof(double)),
                                    PyBUF_WRITE);
  py_x = PyMemoryView_FromMemory ((char *) x,
                                  (Py_ssize_t) (n*sizeof(double)),
                                  PyBUF_WRITE);
  if (!py_n || !py_ia || !py_ja || !py_a || !py_rhs || !py_x)
    goto python_error;

  args = PyTuple_New (6);
  if (!args)
    goto python_error;
  PyTuple_SET_ITEM (args, 0, py_n);   py_n = NULL;
  PyTuple_SET_ITEM (args, 1, py_ia);  py_ia = NULL;
  PyTuple_SET_ITEM (args, 2, py_ja);  py_ja = NULL;
  PyTuple_SET_ITEM (args, 3, py_a);   py_a = NULL;
  PyTuple_SET_ITEM (args, 4, py_rhs); py_rhs = NULL;
  PyTuple_SET_ITEM (args, 5, py_x);   py_x = NULL;

  result = PyObject_CallObject (petsc4py_solve, args);
  if (!result)
    goto python_error;

  if (info) {
    PyObject * py_it = PyTuple_GetItem (result, 0);
    PyObject * py_res = PyTuple_GetItem (result, 1);
    if (!py_it || !py_res)
      goto python_error;
    info->iterations = (int) PyLong_AsLong (py_it);
    info->residual = PyFloat_AsDouble (py_res);
    if (PyErr_Occurred())
      goto python_error;
  }

  Py_DECREF (result);
  Py_DECREF (args);
  return 0;

python_error:
  PyErr_Print();
  Py_XDECREF (result);
  Py_XDECREF (args);
  Py_XDECREF (py_n);
  Py_XDECREF (py_ia);
  Py_XDECREF (py_ja);
  Py_XDECREF (py_a);
  Py_XDECREF (py_rhs);
  Py_XDECREF (py_x);
  return -1;
}
