/* Tests de justesse : n = 64, 128, 256, 512.
 * - matmul : (A B) v == A (B v) et A I == A
 * - Gauss  : matrice aléatoire et matrice qui exige des permutations, x = 1
 * - Cholesky : A = B^T B + n I, x = 1
 * - compresseurs compilés : aller-retour sous la borne d'erreur, tuiles == bloc entier */
#include "algos.h"
#include "compress.h"
#include "matrix.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures = 0;
#define CHECK(cond, ...) do { if (cond) { printf("  ok    "); } else { printf("  ECHEC "); failures++; } \
                              printf(__VA_ARGS__); printf("\n"); } while (0)

static void test_matmul(size_t n, unsigned *st)
{
    double *a = mat_alloc(n), *b = mat_alloc(n), *c = mat_alloc(n), *id = mat_alloc(n);
    double *v = malloc(n * sizeof *v), *bv = malloc(n * sizeof *bv), *abv = malloc(n * sizeof *abv), *cv = malloc(n * sizeof *cv);
    random_matrix(a, n, st); random_matrix(b, n, st);
    for (size_t i = 0; i < n; i++) v[i] = cos((double)i);
    matmul_naive(a, b, c, n);
    matvec(b, v, bv, n); matvec(a, bv, abv, n); matvec(c, v, cv, n);
    double d = 0, r = 0;
    for (size_t i = 0; i < n; i++) { d = fmax(d, fabs(cv[i] - abv[i])); r = fmax(r, fabs(abv[i])); }
    CHECK(d / r < 1e-12, "matmul   n=%4zu  |(AB)v - A(Bv)|/|A(Bv)| = %.2e", n, d / r);
    mat_identity(id, n);
    matmul_naive(a, id, c, n);
    CHECK(rel_frobenius_diff(c, a, n) == 0.0, "matmul   n=%4zu  A*I == A", n);
    free(a); free(b); free(c); free(id); free(v); free(bv); free(abv); free(cv);
}

static void solve_and_check(const char *name, double *a, size_t n, int chol)
{
    double *w = mat_alloc(n), *b = malloc(n * sizeof *b), *rhs = malloc(n * sizeof *rhs), *x = malloc(n * sizeof *x);
    double *ones = malloc(n * sizeof *ones);
    for (size_t i = 0; i < n; i++) ones[i] = 1.0;
    matvec(a, ones, b, n);
    memcpy(w, a, n * n * sizeof *w); memcpy(rhs, b, n * sizeof *b);
    int rc = chol ? cholesky_solve(w, rhs, x, n) : gauss_solve(w, rhs, x, n);
    double res = rel_residual(a, x, b, n), err = err_inf_ones(x, n);
    CHECK(rc == 0 && res < 1e-14 && err < 1e-9, "%-8s n=%4zu  résidu %.2e  ||x-1||inf %.2e", name, n, res, err);
    free(w); free(b); free(rhs); free(x); free(ones);
}

static void test_solvers(size_t n, unsigned *st)
{
    double *a = mat_alloc(n);
    random_matrix(a, n, st);
    solve_and_check("gauss", a, n, 0);

    /* Permutation cyclique + petite perturbation : a[i][i] = 0, le pivot partiel est obligatoire */
    memset(a, 0, n * n * sizeof *a);
    for (size_t i = 0; i < n; i++) { a[i * n + (i + 1) % n] = 1.0 + 0.01 * i; a[i * n + i] = 0.0; }
    for (size_t i = 0; i < n; i++) a[i * n + (i + 2) % n] += 1e-3;
    solve_and_check("gauss/pv", a, n, 0);

    float *bf = matf_alloc(n);
    synthetic_block(bf, n, 7);
    block_normalize(bf, n);
    build_spd(bf, a, n);
    solve_and_check("cholesky", a, n, 1);

    /* Cholesky doit refuser une matrice non SPD */
    double *w = mat_alloc(n), *x = malloc(n * sizeof *x), *b = calloc(n, sizeof *b);
    mat_identity(w, n); w[(n - 1) * n + (n - 1)] = -1.0;
    CHECK(cholesky_solve(w, b, x, n) == -1, "cholesky n=%4zu  refuse une matrice non SPD", n);
    free(a); free(bf); free(w); free(x); free(b);
}

static void test_compressor(comp_kind k, size_t n)
{
    if (!comp_available(k)) return;
    comp_cfg cfg = { k, 1e-4, 0.0 };
    float *src = matf_alloc(n), *dst = matf_alloc(n), *keep = matf_alloc(n);
    synthetic_block(src, n, 3);
    memcpy(keep, src, n * n * sizeof(float));
    comp_buf cb;
    int rc = comp_compress(&cfg, src, n, n, &cb);
    rc |= comp_decompress(&cfg, &cb, dst);
    double me = 0;
    for (size_t i = 0; i < n * n; i++) me = fmax(me, fabs((double)dst[i] - src[i]));
    CHECK(rc == 0 && me <= cb.abs_eb * (1 + 1e-6) && memcmp(src, keep, n * n * sizeof(float)) == 0,
          "%-8s n=%4zu  ratio %6.2f  err max %.2e <= borne %.2e, entrée intacte",
          comp_name(k), n, (double)(n * n * sizeof(float)) / cb.size, me, cb.abs_eb);
    comp_buf_free(&cb);

    /* Tuiles : chaque tuile reste sous la borne calculée sur la tuile */
    comp_tiled tm;
    size_t t = 32;
    rc = comp_tiled_compress(&cfg, src, n, t, &tm);
    float *tile = malloc(t * t * sizeof(float));
    double worst = 0;
    for (size_t bi = 0; bi < tm.nt && rc == 0; bi++)
        for (size_t bj = 0; bj < tm.nt; bj++) {
            rc |= comp_tiled_get(&cfg, &tm, bi, bj, tile);
            const comp_buf *c = &tm.tiles[bi * tm.nt + bj];
            for (size_t i = 0; i < t; i++)
                for (size_t j = 0; j < t; j++) {
                    double e = fabs((double)tile[i * t + j] - src[(bi * t + i) * n + bj * t + j]);
                    if (e > c->abs_eb * (1 + 1e-6)) worst = fmax(worst, e / c->abs_eb);
                }
        }
    CHECK(rc == 0 && worst == 0, "%-8s n=%4zu  tuiles %zux%zu sous la borne", comp_name(k), n, t, t);
    comp_tiled_free(&tm);
    free(tile); free(src); free(dst); free(keep);
}

int main(void)
{
    unsigned st = 12345;
    const size_t sizes[] = { 64, 128, 256, 512 };
    for (size_t s = 0; s < 4; s++) {
        size_t n = sizes[s];
        printf("--- n = %zu ---\n", n);
        test_matmul(n, &st);
        test_solvers(n, &st);
        test_compressor(COMP_NONE, n);
        test_compressor(COMP_ZFP, n);
        test_compressor(COMP_SZ3, n);
    }
    printf("compresseurs compilés : zfp=%s sz3=%s\n", comp_available(COMP_ZFP) ? "oui" : "non",
           comp_available(COMP_SZ3) ? "oui" : "non");
    printf(failures ? "%d test(s) en échec\n" : "Tous les tests passent\n", failures);
    return failures ? 1 : 0;
}
