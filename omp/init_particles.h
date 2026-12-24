#ifndef INIT_PARTICLES_H
#define INIT_PARTICLES_H

#include <math.h>

// Constants
#define G 6.67408e-11
#define EPSILON2 (0.005 * 0.005)
#define DELTAT 0.1

// Particle structure
typedef struct {
    double x, y;   // Position
    double vx, vy; // Velocity
    double fx, fy; // Forces
    double ax, ay; // Acceleration
    double m;      // Mass
    long cell_x;
    long cell_y;
    long cell_index;
} particle_t;

// Functions
void init_r4uni(int input_seed);
double rnd_uniform01();
double rnd_normal01();
void init_particles(long seed, double side, long ncside, long long n_part, particle_t *par);

#endif // INIT_PARTICLES_H
