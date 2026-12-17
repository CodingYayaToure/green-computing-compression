/* algos.h : les trois noyaux du projet (double précision, row-major) */
#ifndef GC_ALGOS_H
#define GC_ALGOS_H
#include <stddef.h>

/* C = A B, triple boucle naïve O(n^3), ordre i-j-k volontairement non optimisé. */
void matmul_naive(const double *a, const double *b, double *c, size_t n);

/* Résout A x = b par élimination de Gauss avec pivot partiel.
 * a (n x n) et rhs (n) sont écrasés. Retourne 0, ou -1 si un pivot est nul (matrice singulière). */
int gauss_solve(double *a, double *rhs, double *x, size_t n);

/* Résout A x = b par Cholesky (A = L L^T), A symétrique définie positive.
 * a est écrasée (L dans le triangle inférieur). Retourne 0, ou -1 si A n'est pas SPD. */
int cholesky_solve(double *a, const double *rhs, double *x, size_t n);

#endif
