#ifndef VECTOR_H
#define VECTOR_H

#include "init_particles.h"

typedef struct {
    particle_t **data;
    long long size;
    long long capacity;
    long long size_aux;
} Vector;

// Function prototypes
Vector *vector_init(long long initial_capacity);
void vector_free(Vector *vec);
void vector_push(Vector *vec, particle_t *value);
void vector_remove(Vector *vec, long long index);
int vector_remove_aux(Vector *vec, long long index);
void vector_resize(Vector *vec);
void vector_loop_start(Vector *vec);

#endif // VECTOR_H
