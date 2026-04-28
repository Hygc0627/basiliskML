CONDA_PREFIX ?= /home/user/miniconda3/envs/ML4CFD
CC := $(CONDA_PREFIX)/bin/mpicc
CFLAGS := -O2 -fPIC -I$(CONDA_PREFIX)/include
LDFLAGS := -L$(CONDA_PREFIX)/lib
PYTHON_CFLAGS := -I$(CONDA_PREFIX)/include/python3.11

all: libbasilisk_petsc_solver.a libbasilisk_petsc4py_bridge.a

solver.o: solver.c solver.h
	OMPI_CC=/usr/bin/gcc $(CC) $(CFLAGS) -c solver.c -o solver.o

solver-petsc4py.o: solver-petsc4py.c solver.h
	OMPI_CC=/usr/bin/gcc $(CC) $(CFLAGS) $(PYTHON_CFLAGS) -c solver-petsc4py.c -o solver-petsc4py.o

libbasilisk_petsc_solver.a: solver.o
	ar rcs $@ solver.o

libbasilisk_petsc4py_bridge.a: solver-petsc4py.o
	ar rcs $@ solver-petsc4py.o

clean:
	rm -f solver.o solver-petsc4py.o libbasilisk_petsc_solver.a libbasilisk_petsc4py_bridge.a
