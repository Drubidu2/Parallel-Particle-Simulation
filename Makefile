CC = gcc
MPICC ?= mpicc
CFLAGS ?= -O2 -Wall -Wextra -std=gnu11
.PHONY: all serial omp mpi clean
all: serial omp
serial: build/parsim
omp: build/parsim-omp
mpi: build/parsim-mpi

build:
	mkdir -p $@

build/parsim: $(wildcard serial/*.[ch]) arguments.h | build
	$(CC) $(CFLAGS) -fopenmp serial/*.c -o $@ -lm

build/parsim-omp: $(wildcard omp/*.[ch]) arguments.h | build
	$(CC) $(CFLAGS) -fopenmp omp/*.c -o $@ -lm

build/parsim-mpi: $(wildcard mpi/*.[ch]) arguments.h | build
	$(MPICC) $(CFLAGS) -fopenmp mpi/*.c -o $@ -lm

clean:
	$(RM) build/parsim build/parsim-omp build/parsim-mpi
