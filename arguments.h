#ifndef ARGUMENTS_H
#define ARGUMENTS_H
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>

static int read_input(char **v, long *seed, double *side, long *grid, long long *particles,
                      long long *steps) {
    char *end;
    errno = 0;
    *seed = strtol(v[1], &end, 10);
    if (*end || end == v[1] || *seed < -2147483647L || *seed > 2147483647L)
        return 0;
    *side = strtod(v[2], &end);
    if (*end || !isfinite(*side) || *side <= 0)
        return 0;
    *grid = strtol(v[3], &end, 10);
    if (*end || *grid < 3 || *grid > INT_MAX / *grid)
        return 0;
    *particles = strtoll(v[4], &end, 10);
    if (*end || *particles < 1 || *particles > INT_MAX)
        return 0;
    *steps = strtoll(v[5], &end, 10);
    return !errno && !*end && *steps > 0;
}

static double wrap_position(double x, double side) {
    if (x >= 0 && x < side)
        return x;
    x = fmod(x, side);
    return x < 0 ? x + side : x;
}
#endif
