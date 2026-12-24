#ifndef VECTOR_H
#define VECTOR_H

// #include "init_particles.h"

// Particle structure
typedef struct {
    long long index;
    double x, y;   // Position
    double vx, vy; // Velocity
    double fx, fy; // Forces
    double ax, ay; // Acceleration
    double m;      // Mass
    long cell_x;
    long cell_y;
    long cell_index;
} particle_t;

// Vector particle_t*
typedef struct {
    particle_t *data;
    long long size;
    long long capacity;
    long long size_aux;
} Vector;

Vector *vector_init(long long initial_capacity);
void vector_free(Vector *vec);
void vector_push(Vector *vec, particle_t value);
void vector_remove(Vector *vec, long long index);
int vector_remove_aux(Vector *vec, long long index);
void vector_resize(Vector *vec);
void vector_loop_start(Vector *vec);

#endif // VECTOR_H
