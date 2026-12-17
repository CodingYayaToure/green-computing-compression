/* matrix.h : matrices denses (row-major), lecture SDRBench, construction des systèmes */
#ifndef GC_MATRIX_H
#define GC_MATRIX_H
#include <stddef.h>

/* Matrice n x n stockée en ligne : a[i*n + j] */
double *mat_alloc(size_t n);            /* calloc, abort si échec */
float  *matf_alloc(size_t n);
void    mat_identity(double *a, size_t n);
void    matvec(const double *a, const double *x, double *y, size_t n);   /* y = A x */

/* Lecture d'un bloc n x n float32 (little-endian) dans un fichier SDRBench.
 * dims = {nx, ny, nz} (nx = dimension la plus rapide, nz = 1 pour un champ 2D)
 * off  = {x0, y0, z0} : le bloc est data[z0][y0 + i][x0 + j], i,j < n.
 * Lit ligne par ligne (fseek) : le fichier entier n'est jamais chargé.
 * Retourne 0 si OK, -1 sinon (message sur stderr). */
int sdrbench_read_block(const char *path, const size_t dims[3], const size_t off[3],
                        size_t n, float *block);

/* Champ synthétique "lisse + bruit" pour tester sans données SDRBench. */
void synthetic_block(float *block, size_t n, unsigned seed);

/* Matrice aléatoire uniforme dans [-1, 1] (tests). */
void random_matrix(double *a, size_t n, unsigned *state);

/* Normalise le bloc par max|a| (le conditionnement ne change pas, seulement l'échelle). */
double block_normalize(float *block, size_t n);

/* A = B^T B + n I : matrice symétrique définie positive (Cholesky). */
void build_spd(const float *b, double *a, size_t n);

/* Normes et diagnostics */
double norm_inf_vec(const double *x, size_t n);
double err_inf_ones(const double *x, size_t n);              /* ||x - 1||_inf */
double rel_residual(const double *a, const double *x, const double *b, size_t n); /* ||Ax-b||/(||A|| ||x|| + ||b||) */
double rel_frobenius_diff(const double *a, const double *b, size_t n);           /* ||A-B||_F / ||B||_F */

#endif
