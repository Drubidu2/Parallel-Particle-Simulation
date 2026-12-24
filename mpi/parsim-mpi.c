#define _USE_MATH_DEFINES
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <mpi.h>
#include <omp.h>
#include "../arguments.h"
#include "init_particles.h"
#include "parsim-mpi.h"
#include "vector.h"

#include <string.h>

int main(int argc, char *argv[]) {
    if (argc != 6) {
        fprintf(stderr, "Usage: %s <seed> <side> <grid size> <num particles> <time steps>\n",
                argv[0]);
        return EXIT_FAILURE;
    }

    // Input arguments
    int provided;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    if (provided < MPI_THREAD_FUNNELED) {
        fprintf(stderr, "MPI_THREAD_FUNNELED is required.\n");
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    long seed, grid_size;
    long long num_particles, time_steps;
    double side;
    if (!read_input(argv, &seed, &side, &grid_size, &num_particles, &time_steps)) {
        fprintf(stderr,
                "Expected seed, positive side, grid >= 3, particle count and time steps.\n");
        MPI_Finalize();
        return EXIT_FAILURE;
    }

    info *information = createInformation(side, grid_size, num_particles);

    long long collisions = 0;
    particle_t particle_0;
    double exec_time;
    particle_0.x = -1;
    particle_0.y = -1;

    // Initialize particles
    init_particles(seed, side, grid_size, num_particles, information);

    assign_cells(information);

    exec_time = -omp_get_wtime();

    // Run simulation
    collisions = simulate(information, time_steps, &collisions, &particle_0);

    exec_time += omp_get_wtime();

    // Print final output
    if (!information->me) {
        fprintf(stderr, "%.1fs\n", exec_time);
        printf("%.3f %.3f\n", particle_0.x, particle_0.y);
        printf("%lld\n", collisions);
    }

    MPI_Type_free(&information->particle_type);
    free(information);
    MPI_Finalize();
    return 0;
}

long long simulate(info *information, long long time_steps, long long *collisions,
                   particle_t *particle_0) {
    long long total_colisions = 0;

#pragma omp parallel shared(information)
    {
        for (long long step = 0; step < time_steps; step++) {
            calculate_center_of_mass(information);
            compute_forces(information);
            update_positions(information);
            handle_collisions(information, collisions);
        }
    }

    MPI_Reduce(collisions, &total_colisions, 1, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);

    // particle 0
    // A collision can remove particle zero before the last step.
    particle_t *last = have_particle(information);
    if (!last && information->lost_zero)
        last = &information->last_zero;
    double local[2] = {last ? last->x : 0.0, last ? last->y : 0.0};
    double result[2] = {0.0, 0.0};
    MPI_Reduce(local, result, 2, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    particle_0->x = result[0];
    particle_0->y = result[1];

    cells_vector_clean(information);
    free(information->cells);

    return total_colisions;
}

void assign_cells(info *information) {
    for (long row = information->my_first_row; row <= information->my_last_row; row++) {
        for (long col = information->my_first_col; col <= information->my_last_col; col++) {
            long cell_index = row * (information->grid_size) + col;
            information->cells[cell_index].particlesCell = vector_init(
                (long long)((information->num_particles / information->n_cells) * 0.55));
        }
    }

    // Assign particles to cells
    for (long long i = 0; i < information->particles->size; i++) {
        if (information->particles->data[i].m == 0)
            continue; // Ignore evaporated particles
        vector_push(information->cells[(information->particles->data)[i].cell_index].particlesCell,
                    information->particles->data[i]);
    }
    vector_free(information->particles);
}

void calculate_center_of_mass(info *information) {
    Vector *vector_particles;
    particle_t *part;

// Reset all cells
#pragma omp for collapse(2)
    for (long row = information->my_first_row; row <= information->my_last_row; row++) {
        for (long col = information->my_first_col; col <= information->my_last_col; col++) {
            long cell_index = row * (information->grid_size) + col;
            information->cells[cell_index].mass = 0.0;
            information->cells[cell_index].x_com = 0.0;
            information->cells[cell_index].y_com = 0.0;
            vector_particles = (information->cells)[cell_index].particlesCell;
            for (long long i = 0; i < vector_particles->size; i++) {
                part = vector_particles->data + i;
                part->fx = 0;
                part->fy = 0;
                // Accumulate mass and weighted position
                information->cells[cell_index].mass += part->m;
                information->cells[cell_index].x_com += part->x * part->m;
                information->cells[cell_index].y_com += part->y * part->m;
            }
            if (information->cells[cell_index].mass > 0) {
                information->cells[cell_index].x_com /= information->cells[cell_index].mass;
                information->cells[cell_index].y_com /= information->cells[cell_index].mass;
            }
        }
    }
}

// Exchange the eight halo directions. Pack only the three scalars needed
// by the force calculation. Opposite directions may share the same rank.
static void exchange_halo(info *s) {
    const int dr[] = {-1, -1, -1, 0, 0, 1, 1, 1};
    const int dc[] = {-1, 0, 1, -1, 1, -1, 0, 1};
    int g = s->grid_size;
    double *send = malloc(3 * g * sizeof(double));
    double *recv = malloc(3 * g * sizeof(double));
    if (!send || !recv)
        MPI_Abort(MPI_COMM_WORLD, 1);
    for (int d = 0; d < 8; ++d) {
        if (s->neighbours[d] == s->me)
            continue;
        int n = !dr[d] ? s->nrows : (!dc[d] ? s->ncols : 1);
        int row = dr[d] > 0 ? s->my_last_row : s->my_first_row;
        int col = dc[d] > 0 ? s->my_last_col : s->my_first_col;
        int stride = !dr[d] ? g : 1;
        for (int i = 0; i < n; i++) {
            cell_t *c = &s->cells[row * g + col + i * stride];
            send[3 * i] = c->mass;
            send[3 * i + 1] = c->x_com;
            send[3 * i + 2] = c->y_com;
        }
        MPI_Sendrecv(send, n * 3, MPI_DOUBLE, s->neighbours[d], d, recv, n * 3, MPI_DOUBLE,
                     s->neighbours[7 - d], d, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        row = dr[d] < 0   ? (s->my_last_row + 1) % g
              : dr[d] > 0 ? (s->my_first_row + g - 1) % g
                          : s->my_first_row;
        col = dc[d] < 0   ? (s->my_last_col + 1) % g
              : dc[d] > 0 ? (s->my_first_col + g - 1) % g
                          : s->my_first_col;
        for (int i = 0; i < n; i++) {
            cell_t *c = &s->cells[row * g + col + i * stride];
            c->mass = recv[3 * i];
            c->x_com = recv[3 * i + 1];
            c->y_com = recv[3 * i + 2];
        }
    }
    free(send);
    free(recv);
}

void compute_forces(info *information) {
    double dx, dy;
    long nx, ny;
    long ax, ay, aux_cell_index;
    double dist_sq, force, dist;
    Vector *vector_particles;
    particle_t *part1, *part2;
#pragma omp master
    {
        exchange_halo(information);
    }
#pragma omp barrier

#pragma omp for collapse(2)
    for (long row = information->my_first_row; row <= information->my_last_row; row++) {
        for (long col = information->my_first_col; col <= information->my_last_col; col++) {
            long cell_index = row * information->grid_size + col;
            vector_particles = (information->cells)[cell_index].particlesCell;
            for (long long i = 0; i < vector_particles->size; i++) {
                part1 = vector_particles->data + i;

                // Loop over the 3×3 neighboring cells (excluding current cell)
                for (long jx = -1; jx <= 1; jx++) {
                    for (long jy = -1; jy <= 1; jy++) {
                        if (jy == 0 && jx == 0)
                            continue;

                        nx = (part1->cell_x + jx);
                        ny = (part1->cell_y + jy);

                        ax = nx % information->grid_size;
                        if (ax < 0) {
                            ax += information->grid_size;
                        }
                        ay = ny % information->grid_size;
                        if (ay < 0) {
                            ay += information->grid_size;
                        }
                        aux_cell_index = ay * information->grid_size + ax;

                        // Skip empty cells
                        if (information->cells[aux_cell_index].mass == 0)
                            continue;

                        // handling when it goes out of bound
                        if (nx < 0) {
                            dx = information->cells[aux_cell_index].x_com - information->side -
                                 part1->x;
                        } else {
                            if (nx >= information->grid_size) {
                                dx = information->cells[aux_cell_index].x_com + information->side -
                                     part1->x;
                            } else {
                                dx = information->cells[aux_cell_index].x_com - part1->x;
                            }
                        }

                        if (ny < 0) {
                            dy = information->cells[aux_cell_index].y_com - information->side -
                                 part1->y;
                        } else {
                            if (ny >= information->grid_size) {
                                dy = information->cells[aux_cell_index].y_com + information->side -
                                     part1->y;
                            } else {
                                dy = information->cells[aux_cell_index].y_com - part1->y;
                            }
                        }
                        dist_sq = dx * dx + dy * dy;

                        if (dist_sq == 0)
                            continue;
                        force = (G * part1->m * information->cells[aux_cell_index].mass) / dist_sq;
                        dist = sqrt(dist_sq);
                        part1->fx += force * (dx / dist);
                        part1->fy += force * (dy / dist);
                    }
                }

                for (long long j = i + 1; j < vector_particles->size; j++) {
                    part2 = vector_particles->data + j;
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
}

// Map coordinates to the owner of the half-open grid block even when
// dimensions do not divide evenly or a particle crosses several blocks.
static int owner(const info *s, const particle_t *p) {
    int r = ((p->cell_y + 1) * s->side_size[0] - 1) / s->grid_size;
    int c = ((p->cell_x + 1) * s->side_size[1] - 1) / s->grid_size;
    return r * s->side_size[1] + c;
}

static void migrate(info *s) {
    int n = s->nprocs;
    Vector **buckets = calloc(n, sizeof(*buckets));
    int *counts = calloc(4 * n, sizeof(int));
    if (!buckets || !counts)
        MPI_Abort(MPI_COMM_WORLD, 1);
    int *received = counts + n, *soff = counts + 2 * n, *roff = counts + 3 * n;
    for (int k = 0; k < n; ++k)
        buckets[k] = vector_init(1);
    for (int r = s->my_first_row; r <= s->my_last_row; r++) {
        for (int c = s->my_first_col; c <= s->my_last_col; c++) {
            long index = r * s->grid_size + c;
            Vector *v = s->cells[index].particlesCell;
            for (long long j = 0; j < v->size;) {
                particle_t p = v->data[j];
                p.cell_index = p.cell_y * s->grid_size + p.cell_x;
                if (p.cell_index == index) {
                    j++;
                    continue;
                }
                vector_push(buckets[owner(s, &p)], p);
                vector_remove(v, j);
            }
        }
    }
    for (int k = 0; k < n; k++)
        counts[k] = (int)buckets[k]->size;
    MPI_Alltoall(counts, 1, MPI_INT, received, 1, MPI_INT, MPI_COMM_WORLD);
    int ns = 0, nr = 0;
    for (int k = 0; k < n; ++k) {
        soff[k] = ns;
        roff[k] = nr;
        ns += counts[k];
        nr += received[k];
    }
    particle_t *send = malloc((ns ? ns : 1) * sizeof(*send));
    particle_t *recv = malloc((nr ? nr : 1) * sizeof(*recv));
    if (!send || !recv)
        MPI_Abort(MPI_COMM_WORLD, 1);
    for (int k = 0; k < n; ++k) {
        memcpy(send + soff[k], buckets[k]->data, counts[k] * sizeof(*send));
        vector_free(buckets[k]);
    }
    MPI_Alltoallv(send, counts, soff, s->particle_type, recv, received, roff, s->particle_type,
                  MPI_COMM_WORLD);
    for (int k = 0; k < nr; ++k)
        vector_push(s->cells[recv[k].cell_index].particlesCell, recv[k]);
    free(send);
    free(recv);
    free(counts);
    free(buckets);
}

void update_positions(info *information) {
    Vector *vector_particles;
    particle_t *part;
#pragma omp for collapse(2)
    for (long row = information->my_first_row; row <= information->my_last_row; row++) {
        for (long col = information->my_first_col; col <= information->my_last_col; col++) {
            long cell_index = row * information->grid_size + col;
            vector_particles = information->cells[cell_index].particlesCell;

            for (long long i = 0; i < vector_particles->size; i++) {
                part = vector_particles->data + i;

                part->x += part->vx * DELTAT + 0.5 * part->ax * DELTAT * DELTAT;
                part->y += part->vy * DELTAT + 0.5 * part->ay * DELTAT * DELTAT;

                part->vx += part->ax * DELTAT;
                part->vy += part->ay * DELTAT;

                // Wrap-around (torus boundary conditions)
                part->x = wrap_position(part->x, information->side);
                part->y = wrap_position(part->y, information->side);
                part->cell_x =
                    (long)(part->x * information->grid_side_inv) % information->grid_size;
                part->cell_y =
                    (long)(part->y * information->grid_side_inv) % information->grid_size;
            }
        }
    }
#pragma omp master
    {
        migrate(information);
    }
#pragma omp barrier
}

void handle_collisions(info *information, long long *collisions) {
    Vector *vector_particles;
    particle_t *part1, *part2;

#pragma omp for collapse(2)
    for (long row = information->my_first_row; row <= information->my_last_row; row++) {
        for (long col = information->my_first_col; col <= information->my_last_col; col++) {
            long cell_index = row * information->grid_size + col;
            vector_particles = information->cells[cell_index].particlesCell;

            for (long long i = 0; i < vector_particles->size; i++) {
                part1 = vector_particles->data + i;

                // Loop throw the list calculating forces except ourselves
                for (long long j = i + 1; j < vector_particles->size; j++) {
                    part2 = vector_particles->data + j;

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
                    if (part1->index == 0) {
                        information->last_zero = *part1;
                        information->lost_zero = 1;
                    }
                    vector_remove(vector_particles, i);
                    i--;
                }
            }
        }
    }
}

void cells_vector_clean(info *information) {
    // Reset all cells
    for (long row = information->my_first_row; row <= information->my_last_row; row++) {
        for (long col = information->my_first_col; col <= information->my_last_col; col++) {
            long i = row * information->grid_size + col;
            vector_free(information->cells[i].particlesCell);
        }
    }
}

particle_t *have_particle(info *information) {
    Vector *vector_particles;
    for (long row = information->my_first_row; row <= information->my_last_row; row++) {
        for (long col = information->my_first_col; col <= information->my_last_col; col++) {
            long i = row * information->grid_size + col;
            vector_particles = information->cells[i].particlesCell;
            for (int j = 0; j < vector_particles->size; j++) {
                if (vector_particles->data[j].index == 0) {
                    return vector_particles->data + j;
                }
            }
        }
    }
    return NULL;
}

info *createInformation(double side, long grid_size, long long num_particles) {
    info *ret = calloc(1, sizeof(info));
    if (!ret) {
        fprintf(stderr, "Memory allocation failed 2\n");
        exit(EXIT_FAILURE);
    }
    ret->side = side;
    ret->grid_size = grid_size;
    ret->n_cells = grid_size * grid_size;
    ret->num_particles = num_particles;
    MPI_Comm_size(MPI_COMM_WORLD, &(ret->nprocs));
    MPI_Comm_rank(MPI_COMM_WORLD, &(ret->me));
    ret->grid_side_inv = ret->grid_size / ret->side;
    ret->side_size[0] = 0;
    ret->side_size[1] = 0;
    MPI_Dims_create(ret->nprocs, 2, ret->side_size);
    if (ret->side_size[0] > grid_size || ret->side_size[1] > grid_size) {
        if (ret->me == 0)
            fprintf(stderr, "Too many MPI ranks for this grid.\n");
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    MPI_Type_contiguous(sizeof(particle_t), MPI_BYTE, &ret->particle_type);
    MPI_Type_commit(&ret->particle_type);
    ret->my_first_row = (((int)(ret->me / ret->side_size[1])) * ret->grid_size) / ret->side_size[0];
    ret->my_last_row =
        ((((int)(ret->me / ret->side_size[1]) + 1) * ret->grid_size) / ret->side_size[0]) - 1;
    ret->my_first_col = ((ret->me % ret->side_size[1]) * ret->grid_size) / ret->side_size[1];
    ret->my_last_col =
        ((((ret->me % ret->side_size[1]) + 1) * ret->grid_size) / ret->side_size[1]) - 1;
    ret->nrows = ret->my_last_row - ret->my_first_row + 1;
    ret->ncols = ret->my_last_col - ret->my_first_col + 1;
    ret->particles = vector_init((long long)ret->num_particles / ret->nprocs * 1.05);
    ret->cells = (cell_t *)calloc(ret->n_cells, sizeof(cell_t));
    if (!ret->cells) {
        fprintf(stderr, "Memory allocation failed 3\n");
        exit(EXIT_FAILURE);
    }

    MPI_Comm cart_comm;
    int periodic[2];
    periodic[0] = periodic[1] = 1;
    MPI_Cart_create(MPI_COMM_WORLD, 2, ret->side_size, periodic, 0, &cart_comm);
    int coords[2];
    MPI_Cart_coords(cart_comm, ret->me, 2, coords);
    coords[0] -= 1;
    MPI_Cart_rank(cart_comm, coords, &(ret->neighbours[1]));
    coords[1] -= 1;
    MPI_Cart_rank(cart_comm, coords, &(ret->neighbours[0]));
    coords[1] += 2;
    MPI_Cart_rank(cart_comm, coords, &(ret->neighbours[2]));
    coords[0] += 1;
    MPI_Cart_rank(cart_comm, coords, &(ret->neighbours[4]));
    coords[0] += 1;
    MPI_Cart_rank(cart_comm, coords, &(ret->neighbours[7]));
    coords[1] -= 1;
    MPI_Cart_rank(cart_comm, coords, &(ret->neighbours[6]));
    coords[1] -= 1;
    MPI_Cart_rank(cart_comm, coords, &(ret->neighbours[5]));
    coords[0] -= 1;
    MPI_Cart_rank(cart_comm, coords, &(ret->neighbours[3]));
    MPI_Comm_free(&cart_comm);
    return ret;
}
