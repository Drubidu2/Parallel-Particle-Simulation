#define _USE_MATH_DEFINES
#include <math.h>

#include "init_particles.h"
#include <stdlib.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// Global seed for the random number generator
unsigned int seed;

void init_r4uni(int input_seed) { seed = (unsigned int)input_seed + 987654321u; }

double rnd_uniform01() {
    unsigned int seed_in = seed;
    seed ^= (seed << 13);
    seed ^= (seed >> 17);
    seed ^= (seed << 5);
    return 0.5 + 0.2328306e-09 * (int)(seed_in + seed);
}

double rnd_normal01() {
    double u1, u2, z, result;
    do {
        u1 = rnd_uniform01();
        u2 = rnd_uniform01();
        z = sqrt(-2 * log(u1)) * cos(2 * M_PI * u2);
        result = 0.5 + 0.15 * z;                     // Shift mean to 0.5 and scale
    } while (result < 0 || result >= 1);
    return result;
}

void init_particles(long seed, double side, long ncside, long long n_part, info *information) {
    double (*rnd01)() = rnd_uniform01;
    long long i;

    if (seed < 0) {
        rnd01 = rnd_normal01;
        seed = -seed;
    }

    init_r4uni(seed);

    particle_t particle = {0};

    for (i = 0; i < n_part; i++) {
        particle.index = i;
        particle.x = rnd01() * side;
        particle.y = rnd01() * side;
        particle.vx = (rnd01() - 0.5) * side / ncside / 5.0;
        particle.vy = (rnd01() - 0.5) * side / ncside / 5.0;
        particle.ax = 0.0;
        particle.ay = 0.0;
        particle.m = rnd01() * 0.01 * (ncside * ncside) / n_part / G * EPSILON2;
        particle.cell_x = (long)(particle.x / (side / ncside));
        particle.cell_y = (long)(particle.y / (side / ncside));
        particle.cell_index = particle.cell_y * ncside + particle.cell_x;
        if (particle.cell_y < information->my_first_row ||
            particle.cell_y > information->my_last_row)
            continue; // Ignore outside particles
        if (particle.cell_x < information->my_first_col ||
            particle.cell_x > information->my_last_col)
            continue; // Ignore outside particles
        vector_push(information->particles, particle);
    }
}
