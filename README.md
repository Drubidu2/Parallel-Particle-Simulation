# Parallel particle simulation

This C project compares three ways of running the same two-dimensional particle simulation. Particles move across a periodic square grid. Each step computes centres of mass, evaluates forces, updates positions and checks for collisions.

| Implementation | Work distribution |
| --- | --- |
| [Serial](serial) | One thread runs the reference calculation. |
| [OpenMP](omp) | Threads share the grid and update cells in parallel. |
| [MPI + OpenMP](mpi) | Ranks own rectangular regions, exchange boundary masses and transfer particles that cross region boundaries. |

## Run a small example

Use Linux or WSL with GCC, Make and OpenMP. The serial program also uses the OpenMP timer. For the hybrid build, install an MPI implementation with `mpicc` and `mpirun`.

```sh
make
./build/parsim -10 3 3 100 10
OMP_NUM_THREADS=2 ./build/parsim-omp -10 3 3 100 10
make mpi
OMP_NUM_THREADS=2 mpirun -np 4 ./build/parsim-mpi -10 3 3 100 10
```

The arguments are the random seed, side length, number of cells per side, particle count and number of time steps. A negative seed selects a truncated normal distribution. A non-negative seed selects a uniform distribution. Use at least three cells per side and a process grid that fits inside the simulation grid.

Each example should print the final coordinates of particle 0 followed by the collision count.

```text
1.733 1.643
2
```

Elapsed time goes to standard error. When comparing runtimes, keep the input fixed and report the MPI ranks and OpenMP threads per rank. Each MPI rank allocates a full grid of cell metadata, so large grids can use considerable memory.

## Regression tests

Run `python3 test_simulation.py` after `make`. With MPI installed, build `make mpi` and run `python3 test_simulation.py --mpi` to include one, two and four ranks. If Open MPI reports too few slots on a laptop, set `OMPI_MCA_rmaps_base_oversubscribe=1` for the tests. The largest case uses 500,000 particles. These tests compare the reported coordinates and collision count, not the entire particle state.

Originally developed as a team project for Parallel and Distributed Computing at Instituto Superior Técnico. The implementations share the initialisation routine used in the coursework.
