#ifndef INIT_PARTICLES_H
#define INIT_PARTICLES_H

#include <math.h>
#include "vector.h"
#include "parsim-mpi.h"

// Constants
#define G 6.67408e-11
#define EPSILON2 (0.005 * 0.005)
#define DELTAT 0.1

// Functions
void init_r4uni(int input_seed);
double rnd_uniform01();
double rnd_normal01();
void init_particles(long seed, double side, long ncside, long long n_part, info *information);

#endif // INIT_PARTICLES_H
