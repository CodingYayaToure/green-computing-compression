#include "algos.h"
#include <math.h>

void matmul_naive(const double *a, const double *b, double *c, size_t n)
{
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++) {
            double s = 0.0;
            for (size_t k = 0; k < n; k++) s += a[i * n + k] * b[k * n + j];
            c[i * n + j] = s;
        }
}

int gauss_solve(double *a, double *rhs, double *x, size_t n)
{
    for (size_t k = 0; k < n; k++) {
        /* pivot partiel : plus grand |a[i][k]| pour i >= k */
        size_t p = k;
        double pmax = fabs(a[k * n + k]);
        for (size_t i = k + 1; i < n; i++) {
            double v = fabs(a[i * n + k]);
            if (v > pmax) { pmax = v; p = i; }
        }
        if (pmax == 0.0) return -1;
        if (p != k) {
            for (size_t j = k; j < n; j++) {      /* colonnes < k déjà nulles */
                double t = a[k * n + j]; a[k * n + j] = a[p * n + j]; a[p * n + j] = t;
            }
            double t = rhs[k]; rhs[k] = rhs[p]; rhs[p] = t;
        }
        double piv = a[k * n + k];
        for (size_t i = k + 1; i < n; i++) {
            double l = a[i * n + k] / piv;
            if (l == 0.0) continue;
            a[i * n + k] = 0.0;
            for (size_t j = k + 1; j < n; j++) a[i * n + j] -= l * a[k * n + j];
            rhs[i] -= l * rhs[k];
        }
    }
    /* remontée */
    for (size_t ii = n; ii-- > 0;) {
        double s = rhs[ii];
        for (size_t j = ii + 1; j < n; j++) s -= a[ii * n + j] * x[j];
        x[ii] = s / a[ii * n + ii];
    }
    return 0;
}

int cholesky_solve(double *a, const double *rhs, double *x, size_t n)
{
    /* Cholesky-Banachiewicz : L stockée dans le triangle inférieur de a */
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j <= i; j++) {
            double s = a[i * n + j];
            for (size_t k = 0; k < j; k++) s -= a[i * n + k] * a[j * n + k];
            if (i == j) {
                if (!(s > 0.0)) return -1;            /* non SPD (ou NaN) */
                a[i * n + i] = sqrt(s);
            } else {
                a[i * n + j] = s / a[j * n + j];
            }
        }
    }
    /* L y = b (y stocké dans x) */
    for (size_t i = 0; i < n; i++) {
        double s = rhs[i];
        for (size_t k = 0; k < i; k++) s -= a[i * n + k] * x[k];
        x[i] = s / a[i * n + i];
    }
    /* L^T x = y */
    for (size_t ii = n; ii-- > 0;) {
        double s = x[ii];
        for (size_t k = ii + 1; k < n; k++) s -= a[k * n + ii] * x[k];
        x[ii] = s / a[ii * n + ii];
    }
    return 0;
}
