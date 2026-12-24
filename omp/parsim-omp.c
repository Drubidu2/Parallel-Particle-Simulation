#define _USE_MATH_DEFINES
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <omp.h>
#include "../arguments.h"
#include "init_particles.h"
#include "parsim-omp.h"
#include "vector.h"

int num_threads = 1;

int main(int argc, char *argv[]) {
    if (argc != 6) {
        fprintf(stderr, "Usage: %s <seed> <side> <grid size> <num particles> <time steps>\n",
                argv[0]);
        return EXIT_FAILURE;
    }

    // Input arguments
    long seed, grid_size;
    long long num_particles, time_steps;
    double side;
    if (!read_input(argv, &seed, &side, &grid_size, &num_particles, &time_steps)) {
        fprintf(stderr,
                "Expected seed, positive side, grid >= 3, particle count and time steps.\n");
        return EXIT_FAILURE;
    }

    long long collisions = 0;
    double exec_time;

    // Allocate memory for particles
    particle_t *particles = calloc(num_particles, sizeof(*particles));
    if (!particles) {
        fprintf(stderr, "Memory allocation failed\n");
        return EXIT_FAILURE;
    }

    // Initialize particles
    init_particles(seed, side, grid_size, num_particles, particles);

    exec_time = -omp_get_wtime();

    // Run simulation
    simulate(particles, num_particles, side, grid_size, time_steps, &collisions);

    exec_time += omp_get_wtime();

    // Print final output
    fprintf(stderr, "%.1fs\n", exec_time);
    printf("%.3f %.3f\n", particles[0].x, particles[0].y);
    printf("%lld\n", collisions);

    free(particles);
    return 0;
}

void simulate(particle_t *particles, long long num_particles, double side, long grid_size,
              long long time_steps, long long *collisions) {
    long num_cells = grid_size * grid_size;
    cell_t *cells = (cell_t *)malloc(num_cells * sizeof(cell_t));

#pragma omp parallel
    {
#pragma omp single
        {
            num_threads = omp_get_num_threads();
        }

        assign_cells(particles, cells, num_particles, num_cells);

        for (long long step = 0; step < time_steps; step++) {
            calculate_center_of_mass(cells, grid_size);
            compute_forces(cells, grid_size, side);
            update_positions(cells, side, grid_size);
            handle_collisions(cells, grid_size, collisions);
        }
        cells_vector_clean(cells, num_cells);
    }
    free(cells);
}

void assign_cells(particle_t *particles, cell_t *cells, long long num_particles, long num_cells) {
#pragma omp for
    for (long i = 0; i < num_cells; i++) {
        cells[i].particlesCell = vector_init((long long)((num_particles / num_cells) * 0.55));
    }

// Assign particles to cells
#pragma omp single
    for (long long i = 0; i < num_particles; i++) {
        if (particles[i].m == 0)
            continue; // Ignore evaporated particles
        vector_push(cells[particles[i].cell_index].particlesCell, &particles[i]);
    }
}

void calculate_center_of_mass(cell_t *cells, long grid_size) {
    long num_cells = grid_size * grid_size;
    long chunk = grid_size * grid_size / (4 * num_threads) + 1;

    Vector *vector_particles;
    particle_t *part;

// Reset all cells
#pragma omp for schedule(guided, chunk)
    for (long cell_index = 0; cell_index < num_cells; cell_index++) {
        cells[cell_index].mass = 0.0;
        cells[cell_index].x_com = 0.0;
        cells[cell_index].y_com = 0.0;
        vector_particles = cells[cell_index].particlesCell;

        for (long long i = 0; i < vector_particles->size; i++) {
            part = vector_particles->data[i];
            // Accumulate mass and weighted position
            cells[cell_index].mass += part->m;
            cells[cell_index].x_com += part->x * part->m;
            cells[cell_index].y_com += part->y * part->m;
        }
        if (cells[cell_index].mass > 0) {
            cells[cell_index].x_com /= cells[cell_index].mass;
            cells[cell_index].y_com /= cells[cell_index].mass;
        }
    }
}

void compute_forces(cell_t *cells, long grid_size, double side) {
    double dx, dy;
    long nx, ny;
    long ax, ay, aux_cell_index;
    double dist_sq, force, dist;
    long number_cells = grid_size * grid_size;
    Vector *vector_particles;
    particle_t *part1, *part2;
    long chunk = grid_size * grid_size / (4 * num_threads) + 1;

#pragma omp for schedule(guided, chunk)
    for (long cell_index = 0; cell_index < number_cells; cell_index++) {
        vector_particles = cells[cell_index].particlesCell;
        for (long long i = 0; i < vector_particles->size; i++) {
            part1 = vector_particles->data[i];

            // Loop over the 3×3 neighboring cells (excluding current cell)
            for (long jx = -1; jx <= 1; jx++) {
                for (long jy = -1; jy <= 1; jy++) {
                    if (jy == 0 && jx == 0)
                        continue;

                    nx = (part1->cell_x + jx);
                    ny = (part1->cell_y + jy);

                    ax = nx % grid_size;
                    if (ax < 0) {
                        ax += grid_size;
                    }
                    ay = ny % grid_size;
                    if (ay < 0) {
                        ay += grid_size;
                    }
                    aux_cell_index = ay * grid_size + ax;

                    // Skip empty cells
                    if (cells[aux_cell_index].mass == 0)
                        continue;

                    // handling when it goes out of bound
                    if (nx < 0) {
                        dx = cells[aux_cell_index].x_com - side - part1->x;
                    } else {
                        if (nx >= grid_size) {
                            dx = cells[aux_cell_index].x_com + side - part1->x;
                        } else {
                            dx = cells[aux_cell_index].x_com - part1->x;
                        }
                    }

                    if (ny < 0) {
                        dy = cells[aux_cell_index].y_com - side - part1->y;
                    } else {
                        if (ny >= grid_size) {
                            dy = cells[aux_cell_index].y_com + side - part1->y;
                        } else {
                            dy = cells[aux_cell_index].y_com - part1->y;
                        }
                    }
                    dist_sq = dx * dx + dy * dy;

                    if (dist_sq == 0)
                        continue;
                    force = (G * part1->m * cells[aux_cell_index].mass) / dist_sq;
                    dist = sqrt(dist_sq);
                    part1->fx += force * (dx / dist);
                    part1->fy += force * (dy / dist);
                }
            }

            for (long long j = i + 1; j < vector_particles->size; j++) {
                part2 = vector_particles->data[j];
                // Compute force using center of mass instead of all particles
                dx = part2->x - part1->x;
                dy = part2->y - part1->y;
                dist_sq = dx * dx + dy * dy;

                if (dist_sq == 0)
                    continue;
                force = (G * part1->m * part2->m) / dist_sq;
                dist = sqrt(dist_sq);
                part1->fx += force * (dx / dist);
                part2->fx -= force * (dx / dist);
                part1->fy += force * (dy / dist);
                part2->fy -= force * (dy / dist);
            }

            // Apply the computed force to update acceleration
            part1->ax = part1->fx / part1->m;
            part1->ay = part1->fy / part1->m;
        }
    }
}

void update_positions(cell_t *cells, double side, long grid_size) {
    long num_cells = grid_size * grid_size;
    Vector *vector_particles;
    particle_t *part;
    long new_index;
    double grid_side_inv = grid_size / side;
    long chunk = grid_size * grid_size / (4 * num_threads) + 1;

#pragma omp for schedule(guided, chunk)
    for (long cell_index = 0; cell_index < num_cells; cell_index++) {
        vector_particles = cells[cell_index].particlesCell;

        for (long long i = 0; i < vector_particles->size; i++) {
            part = vector_particles->data[i];

            part->x += part->vx * DELTAT + 0.5 * part->ax * DELTAT * DELTAT;
            part->y += part->vy * DELTAT + 0.5 * part->ay * DELTAT * DELTAT;

            part->vx += part->ax * DELTAT;
            part->vy += part->ay * DELTAT;

            part->fx = 0;
            part->fy = 0;

            // Wrap-around (torus boundary conditions)
            part->x = wrap_position(part->x, side);
            part->y = wrap_position(part->y, side);
            part->cell_x = (long)(part->x * grid_side_inv) % grid_size;
            part->cell_y = (long)(part->y * grid_side_inv) % grid_size;
        }
        vector_loop_start(vector_particles);
    }

// A move may grow a different cell vector. Mutate the lists in one thread.
#pragma omp single
    {
        for (long cell_index = 0; cell_index < num_cells; cell_index++) {
            vector_particles = cells[cell_index].particlesCell;

            for (long long i = 0; i < vector_particles->size_aux; i++) {
                part = vector_particles->data[i];

                new_index = part->cell_y * grid_size + part->cell_x;

                if (new_index != part->cell_index) {
                    part->cell_index = new_index;
                    {
                        vector_push(cells[new_index].particlesCell, part);
                        if (!vector_remove_aux(vector_particles, i)) {
                            i--;
                        }
                    }
                }
            }
        }
    }
}

void handle_collisions(cell_t *cells, long grid_size, long long *collisions) {
    long number_cells = grid_size * grid_size;
    Vector *vector_particles;
    particle_t *part1, *part2;
    long chunk = grid_size * grid_size / (4 * num_threads) + 1;

#pragma omp for schedule(guided, chunk)
    for (long cell_index = 0; cell_index < number_cells; cell_index++) {
        vector_particles = cells[cell_index].particlesCell;

        for (long long i = 0; i < vector_particles->size; i++) {
            part1 = vector_particles->data[i];

            // Loop throw the list calculating forces except ourselves
            for (long long j = i + 1; j < vector_particles->size; j++) {
                part2 = vector_particles->data[j];

                double dx = part2->x - part1->x;
                double dy = part2->y - part1->y;
                double dist_sq = dx * dx + dy * dy;

                if (dist_sq < EPSILON2) { // Collision detected
                    if (part1->m != 0 && part2->m != 0) {
#pragma omp atomic update
                        (*collisions)++;
                    }
                    part1->m = 0;
                    part2->m = 0;
                }
            }
            if (part1->m == 0) {
                vector_remove(vector_particles, i);
                i--;
            }
        }
    }
}

void cells_vector_clean(cell_t *cells, long num_cells) {
// Reset all cells
#pragma omp for
    for (long i = 0; i < num_cells; i++) {
        vector_free(cells[i].particlesCell);
    }
}
