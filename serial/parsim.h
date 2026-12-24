#ifndef SIMULATION_H
#define SIMULATION_H

#include "init_particles.h"
#include "vector.h"

// Cell structure
typedef struct {
    double mass;  // Total mass in the cell
    double x_com; // Center of mass X coordinate
    double y_com; // Center of mass Y coordinate
    Vector *particlesCell;
} cell_t;

// Functions
void simulate(particle_t *particles, long long num_particles, double side, long grid_size,
              long long time_steps, long long *collisions);
void assign_cells(particle_t *particles, cell_t *cells, long long num_particles, long num_cells);
void calculate_center_of_mass(cell_t *cells, long grid_size);
void compute_forces(cell_t *cells, long grid_size, double side);
void update_positions(cell_t *cells, double side, long grid_size);
void handle_collisions(cell_t *cells, long grid_size, long long *colisions);
void cells_vector_clean(cell_t *cells, long num_cells);

#endif // SIMULATION_H
