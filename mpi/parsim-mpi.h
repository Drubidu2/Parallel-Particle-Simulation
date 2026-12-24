#ifndef SIMULATION_H
#define SIMULATION_H

#include "vector.h"
#include <mpi.h>

// Cell structure
typedef struct {
    double mass;  // Total mass in the cell
    double x_com; // Center of mass X coordinate
    double y_com; // Center of mass Y coordinate
    Vector *particlesCell;
} cell_t;

typedef struct {
    double side;
    long grid_size;
    long n_cells;
    long long num_particles;
    double grid_side_inv;
    int me;
    int nprocs;
    int side_size[2];
    int my_first_row;
    int my_last_row;
    int my_first_col;
    int my_last_col;
    int nrows;
    int ncols;
    int neighbours[8];
    MPI_Datatype particle_type;
    int lost_zero;
    particle_t last_zero;
    Vector *particles;
    cell_t *cells;
} info;

// Functions
long long simulate(info *information, long long time_steps, long long *collisions,
                   particle_t *final_particle);
void assign_cells(info *information);
void calculate_center_of_mass(info *information);
void compute_forces(info *information);
void update_positions(info *information);
void handle_collisions(info *information, long long *colisions);
void cells_vector_clean(info *information);
particle_t *have_particle(info *information);

info *createInformation(double side, long grid_size, long long num_particles);

#endif // SIMULATION_H
