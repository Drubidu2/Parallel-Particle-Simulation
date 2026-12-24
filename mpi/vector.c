#include "vector.h"
#include <stdio.h>
#include <stdlib.h>

// Vector particle_t*

Vector *vector_init(long long initial_capacity) {
    if (initial_capacity < 1)
        initial_capacity = 1;
    Vector *v = calloc(1, sizeof(*v));
    if (!v) {
        perror("vector");
        exit(EXIT_FAILURE);
    }
    v->data = malloc(initial_capacity * sizeof(*v->data));
    if (!v->data) {
        perror("particle data");
        exit(EXIT_FAILURE);
    }
    v->capacity = initial_capacity;
    return v;
}

void vector_free(Vector *v) {
    free(v->data);
    free(v);
}

void vector_push(Vector *vec, particle_t value) {
    if (vec->size >= vec->capacity) {
        vector_resize(vec);
    }
    vec->data[vec->size] = value;
    vec->size++;
}

void vector_remove(Vector *vec, long long index) {
    if (index < vec->size) {
        vec->data[index] = vec->data[vec->size - 1];
        vec->size--;
    }
}

int vector_remove_aux(Vector *vec, long long index) {
    if (index < vec->size) {
        vec->data[index] = vec->data[vec->size - 1];
        vec->size--;
        if (vec->size < vec->size_aux) {
            vec->size_aux--;
        } else {
            return 1; // it was a particle from another cell
        }
    }
    return 0;
}

void vector_resize(Vector *vec) {
    long long new_capacity = 2 * vec->capacity;
    void *data = realloc(vec->data, new_capacity * sizeof(*vec->data));
    if (!data) {
        perror("particle data");
        exit(EXIT_FAILURE);
    }
    vec->data = data;
    vec->capacity = new_capacity;
}

void vector_loop_start(Vector *vec) { vec->size_aux = vec->size; }
