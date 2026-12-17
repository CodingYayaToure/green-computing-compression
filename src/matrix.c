#define _POSIX_C_SOURCE 200809L
#include "matrix.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>

double *mat_alloc(size_t n)
{
    double *p = calloc(n * n, sizeof *p);
    if (!p) { fprintf(stderr, "mat_alloc: plus de mémoire (n=%zu)\n", n); exit(EXIT_FAILURE); }
    return p;
}

float *matf_alloc(size_t n)
{
    float *p = calloc(n * n, sizeof *p);
    if (!p) { fprintf(stderr, "matf_alloc: plus de mémoire (n=%zu)\n", n); exit(EXIT_FAILURE); }
    return p;
}

void mat_identity(double *a, size_t n)
{
    memset(a, 0, n * n * sizeof *a);
    for (size_t i = 0; i < n; i++) a[i * n + i] = 1.0;
}

void matvec(const double *a, const double *x, double *y, size_t n)
{
    for (size_t i = 0; i < n; i++) {
        double s = 0.0;
        const double *ai = a + i * n;
        for (size_t j = 0; j < n; j++) s += ai[j] * x[j];
        y[i] = s;
    }
}

int sdrbench_read_block(const char *path, const size_t dims[3], const size_t off[3],
                        size_t n, float *block)
{
    size_t nx = dims[0], ny = dims[1], nz = dims[2] ? dims[2] : 1;
    if (off[0] + n > nx || off[1] + n > ny || off[2] >= nz) {
        fprintf(stderr, "sdrbench: bloc %zux%zu à (%zu,%zu,%zu) hors du champ %zux%zux%zu\n",
                n, n, off[0], off[1], off[2], nx, ny, nz);
        return -1;
    }
    FILE *f = fopen(path, "rb");
    if (!f) { perror(path); return -1; }

    /* Vérifie la taille du fichier : nx*ny*nz float32 attendus */
    if (fseeko(f, 0, SEEK_END) == 0) {
        off_t sz = ftello(f);
        off_t expected = (off_t)(nx * ny * nz * sizeof(float));
        if (sz != expected)
            fprintf(stderr, "sdrbench: attention, %s fait %lld octets, %lld attendus pour %zux%zux%zu float32\n",
                    path, (long long)sz, (long long)expected, nx, ny, nz);
    }
    for (size_t i = 0; i < n; i++) {
        size_t idx = (off[2] * ny + (off[1] + i)) * nx + off[0];
        if (fseeko(f, (off_t)(idx * sizeof(float)), SEEK_SET) != 0 ||
            fread(block + i * n, sizeof(float), n, f) != n) {
            fprintf(stderr, "sdrbench: lecture impossible dans %s (ligne %zu)\n", path, i);
            fclose(f);
            return -1;
        }
    }
    fclose(f);
    /* SDRBench : float32 little-endian. Sur x86 rien à faire ; refuse les NaN/Inf. */
    for (size_t k = 0; k < n * n; k++)
        if (!isfinite(block[k])) {
            fprintf(stderr, "sdrbench: valeur non finie dans le bloc (indice %zu)\n", k);
            return -1;
        }
    return 0;
}

static double urand(unsigned *s)   /* LCG simple, reproductible, sans dépendance */
{
    *s = *s * 1664525u + 1013904223u;
    return (double)(*s >> 8) / (double)(1u << 24);
}

void synthetic_block(float *block, size_t n, unsigned seed)
{
    unsigned s = seed;
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++) {
            double x = (double)j / n, y = (double)i / n;
            double v = sin(6.0 * x + 1.3) * cos(4.0 * y) + 0.5 * sin(15.0 * x * y)
                     + 0.05 * (2.0 * urand(&s) - 1.0);
            block[i * n + j] = (float)v;
        }
}

void random_matrix(double *a, size_t n, unsigned *state)
{
    for (size_t k = 0; k < n * n; k++) a[k] = 2.0 * urand(state) - 1.0;
}

double block_normalize(float *block, size_t n)
{
    double m = 0.0;
    for (size_t k = 0; k < n * n; k++) m = fmax(m, fabs((double)block[k]));
    if (m > 0.0)
        for (size_t k = 0; k < n * n; k++) block[k] = (float)(block[k] / m);
    return m;
}

void build_spd(const float *b, double *a, size_t n)
{
    /* a[i][j] = sum_k b[k][i] b[k][j] + n delta_ij, calcul sur le triangle sup. puis symétrie */
    memset(a, 0, n * n * sizeof *a);
    for (size_t k = 0; k < n; k++) {
        const float *bk = b + k * n;
        for (size_t i = 0; i < n; i++) {
            double bki = bk[i];
            double *ai = a + i * n;
            for (size_t j = i; j < n; j++) ai[j] += bki * bk[j];
        }
    }
    for (size_t i = 0; i < n; i++) {
        a[i * n + i] += (double)n;
        for (size_t j = i + 1; j < n; j++) a[j * n + i] = a[i * n + j];
    }
}

double norm_inf_vec(const double *x, size_t n)
{
    double m = 0.0;
    for (size_t i = 0; i < n; i++) m = fmax(m, fabs(x[i]));
    return m;
}

double err_inf_ones(const double *x, size_t n)
{
    double m = 0.0;
    for (size_t i = 0; i < n; i++) m = fmax(m, fabs(x[i] - 1.0));
    return m;
}

double rel_residual(const double *a, const double *x, const double *b, size_t n)
{
    double rmax = 0.0, anorm = 0.0;
    for (size_t i = 0; i < n; i++) {
        double s = 0.0, rowsum = 0.0;
        for (size_t j = 0; j < n; j++) { s += a[i * n + j] * x[j]; rowsum += fabs(a[i * n + j]); }
        rmax = fmax(rmax, fabs(s - b[i]));
        anorm = fmax(anorm, rowsum);
    }
    double denom = anorm * norm_inf_vec(x, n) + norm_inf_vec(b, n);
    return denom > 0.0 ? rmax / denom : rmax;
}

double rel_frobenius_diff(const double *a, const double *b, size_t n)
{
    double d = 0.0, r = 0.0;
    for (size_t k = 0; k < n * n; k++) { double e = a[k] - b[k]; d += e * e; r += b[k] * b[k]; }
    return r > 0.0 ? sqrt(d / r) : sqrt(d);
}
