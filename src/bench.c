/* bench.c : programme de mesure (un run = un couple algo / compresseur / n)
 * Voir README.md pour les options et la méthode de mesure avec PowerJoular. */
#define _POSIX_C_SOURCE 200809L
#include "algos.h"
#include "compress.h"
#include "matrix.h"

#include <getopt.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

typedef enum { ALGO_MATMUL, ALGO_GAUSS, ALGO_CHOLESKY } algo_kind;
static const char *algo_names[] = { "matmul", "gauss", "cholesky" };

typedef struct {
    algo_kind algo;
    size_t n;
    comp_cfg comp;
    int tiled;           /* stratégie "tiles" (matmul uniquement) */
    size_t tile;
    const char *input;   /* NULL => champ synthétique */
    size_t dims[3], off[3];
    long reps;
    double min_time;
    double delay;
    double shift;        /* Gauss : A + shift * I (0 = bloc brut, conforme au sujet) */
    int check;
    unsigned seed;
    const char *csv;
    int header, quiet;
} options;

static double now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static void usage(const char *p)
{
    fprintf(stderr,
"Usage : %s -a ALGO -n N [options]\n"
"  -a, --algo matmul|gauss|cholesky\n"
"  -n, --size N               taille du bloc n x n (ex. 64, 128, 256, 512)\n"
"  -c, --compressor none|zfp|sz3   (défaut none)\n"
"  -e, --error-bound E        borne d'erreur relative à l'étendue des valeurs (défaut 1e-4)\n"
"      --zfp-rate R           zfp en taux fixe (bits/valeur) au lieu de la précision fixe\n"
"      --strategy full|tiles  full : (dé)compression du bloc entier à chaque répétition\n"
"                             tiles : matmul sur tuiles compressées décompressées à la volée\n"
"      --tile T               taille de tuile (défaut 64, n multiple de T)\n"
"  -i, --input FICHIER        fichier SDRBench float32 (sinon champ synthétique)\n"
"      --dims NX,NY[,NZ]      dimensions du champ (NX = dimension la plus rapide)\n"
"      --offset X,Y[,Z]       coin du bloc extrait (défaut 0,0,0)\n"
"  -r, --reps R               nombre de répétitions du calcul (défaut 1, 0 = mesure de base)\n"
"  -T, --min-time S           répète au moins S secondes (pour PowerJoular, échantillon 1 s)\n"
"      --delay S              attend S s avant de commencer (laisse PowerJoular s'attacher)\n"
"      --shift S              Gauss : A + S*I (défaut 0 = bloc brut)\n"
"      --check                métriques coûteuses (matmul : comparaison au produit brut)\n"
"      --seed K               graine du champ synthétique (défaut 42)\n"
"      --csv FICHIER          ajoute une ligne CSV à ce fichier (sinon stdout)\n"
"      --header               écrit l'en-tête CSV avant la ligne\n"
"  -q, --quiet                pas de résumé sur stderr\n", p);
}

static int parse_list(const char *s, size_t v[3])
{
    v[0] = v[1] = 0; v[2] = 0;
    int k = sscanf(s, "%zu,%zu,%zu", &v[0], &v[1], &v[2]);
    return k >= 2 ? 0 : -1;
}

static void parse_args(int argc, char **argv, options *o)
{
    memset(o, 0, sizeof *o);
    o->algo = ALGO_MATMUL; o->n = 0; o->comp.kind = COMP_NONE; o->comp.rel_eb = 1e-4;
    o->tile = 64; o->reps = 1; o->seed = 42;
    int have_algo = 0;
    enum { O_ZRATE = 256, O_STRAT, O_TILE, O_DIMS, O_OFF, O_DELAY, O_SHIFT, O_CHECK, O_SEED, O_CSV, O_HEADER };
    static struct option lo[] = {
        {"algo", 1, 0, 'a'}, {"size", 1, 0, 'n'}, {"compressor", 1, 0, 'c'}, {"error-bound", 1, 0, 'e'},
        {"zfp-rate", 1, 0, O_ZRATE}, {"strategy", 1, 0, O_STRAT}, {"tile", 1, 0, O_TILE},
        {"input", 1, 0, 'i'}, {"dims", 1, 0, O_DIMS}, {"offset", 1, 0, O_OFF},
        {"reps", 1, 0, 'r'}, {"min-time", 1, 0, 'T'}, {"delay", 1, 0, O_DELAY}, {"shift", 1, 0, O_SHIFT},
        {"check", 0, 0, O_CHECK}, {"seed", 1, 0, O_SEED}, {"csv", 1, 0, O_CSV}, {"header", 0, 0, O_HEADER},
        {"quiet", 0, 0, 'q'}, {"help", 0, 0, 'h'}, {0, 0, 0, 0}
    };
    int c;
    while ((c = getopt_long(argc, argv, "a:n:c:e:i:r:T:qh", lo, NULL)) != -1) {
        switch (c) {
        case 'a':
            have_algo = 1;
            if (!strcmp(optarg, "matmul")) o->algo = ALGO_MATMUL;
            else if (!strcmp(optarg, "gauss")) o->algo = ALGO_GAUSS;
            else if (!strcmp(optarg, "cholesky")) o->algo = ALGO_CHOLESKY;
            else { fprintf(stderr, "algo inconnu : %s\n", optarg); exit(2); }
            break;
        case 'n': o->n = strtoul(optarg, NULL, 10); break;
        case 'c': if (comp_parse(optarg, &o->comp.kind)) { fprintf(stderr, "compresseur inconnu : %s\n", optarg); exit(2); } break;
        case 'e': o->comp.rel_eb = atof(optarg); break;
        case O_ZRATE: o->comp.zfp_rate = atof(optarg); break;
        case O_STRAT:
            if (!strcmp(optarg, "tiles")) o->tiled = 1;
            else if (!strcmp(optarg, "full")) o->tiled = 0;
            else { fprintf(stderr, "stratégie inconnue : %s\n", optarg); exit(2); }
            break;
        case O_TILE: o->tile = strtoul(optarg, NULL, 10); break;
        case 'i': o->input = optarg; break;
        case O_DIMS: if (parse_list(optarg, o->dims)) { fprintf(stderr, "--dims NX,NY[,NZ]\n"); exit(2); } break;
        case O_OFF: if (parse_list(optarg, o->off)) { fprintf(stderr, "--offset X,Y[,Z]\n"); exit(2); } break;
        case 'r': o->reps = atol(optarg); break;
        case 'T': o->min_time = atof(optarg); break;
        case O_DELAY: o->delay = atof(optarg); break;
        case O_SHIFT: o->shift = atof(optarg); break;
        case O_CHECK: o->check = 1; break;
        case O_SEED: o->seed = (unsigned)strtoul(optarg, NULL, 10); break;
        case O_CSV: o->csv = optarg; break;
        case O_HEADER: o->header = 1; break;
        case 'q': o->quiet = 1; break;
        default: usage(argv[0]); exit(c == 'h' ? 0 : 2);
        }
    }
    if (!have_algo || o->n == 0) { usage(argv[0]); exit(2); }
    if (o->input && o->dims[0] == 0) { fprintf(stderr, "--dims est obligatoire avec --input\n"); exit(2); }
    if (o->tiled && o->algo != ALGO_MATMUL) { fprintf(stderr, "--strategy tiles n'existe que pour matmul\n"); exit(2); }
    if (!comp_available(o->comp.kind)) {
        fprintf(stderr, "compresseur %s non compilé : recompiler avec %s=1\n", comp_name(o->comp.kind),
                o->comp.kind == COMP_ZFP ? "ZFP" : "SZ3");
        exit(2);
    }
    if (o->reps < 0) o->reps = 0;
}

/* C = A A avec A stockée en tuiles compressées, décompressées à la volée.
 * Empreinte mémoire : A compressée + 2 tuiles float + C. */
static int matmul_tiled(const comp_cfg *cfg, const comp_tiled *m, double *c, float *ta, float *tb,
                        double *t_dec)
{
    size_t n = m->n, t = m->t, nt = m->nt;
    memset(c, 0, n * n * sizeof *c);
    for (size_t bi = 0; bi < nt; bi++)
        for (size_t bj = 0; bj < nt; bj++)
            for (size_t bk = 0; bk < nt; bk++) {
                double t0 = now();
                if (comp_tiled_get(cfg, m, bi, bk, ta) || comp_tiled_get(cfg, m, bk, bj, tb)) return -1;
                *t_dec += now() - t0;
                for (size_t i = 0; i < t; i++)
                    for (size_t j = 0; j < t; j++) {
                        double s = 0.0;
                        for (size_t k = 0; k < t; k++) s += (double)ta[i * t + k] * (double)tb[k * t + j];
                        c[(bi * t + i) * n + bj * t + j] += s;
                    }
            }
    return 0;
}

int main(int argc, char **argv)
{
    options o;
    parse_args(argc, argv, &o);
    const size_t n = o.n;

    if (!o.quiet) fprintf(stderr, "[gc_bench] PID %ld\n", (long)getpid());
    if (o.delay > 0) {
        struct timespec ts = { (time_t)o.delay, (long)((o.delay - (time_t)o.delay) * 1e9) };
        nanosleep(&ts, NULL);
    }

    /* ---------- Préparation (hors boucle mesurée) ---------- */
    double t_setup0 = now();
    float *block = matf_alloc(n);
    if (o.input) {
        if (sdrbench_read_block(o.input, o.dims, o.off, n, block)) return 1;
    } else {
        synthetic_block(block, n, o.seed);
    }
    double scale = block_normalize(block, n);

    double *a0 = mat_alloc(n);      /* matrice de référence (double, issue du stockage float32) */
    if (o.algo == ALGO_CHOLESKY) {
        build_spd(block, a0, n);
    } else {
        for (size_t k = 0; k < n * n; k++) a0[k] = block[k];
        if (o.algo == ALGO_GAUSS && o.shift != 0.0)
            for (size_t i = 0; i < n; i++) a0[i * n + i] += o.shift;
    }
    /* Stockage float32 de A : c'est ce tableau qui est (dé)compressé.
     * La référence a0 est ré-arrondie en float pour que x = 1 soit exact en méthode brute. */
    float *af = matf_alloc(n);
    for (size_t k = 0; k < n * n; k++) { af[k] = (float)a0[k]; a0[k] = af[k]; }

    double *ones = malloc(n * sizeof *ones), *b = malloc(n * sizeof *b);
    double *rhs = malloc(n * sizeof *rhs), *x = calloc(n, sizeof *x);
    for (size_t i = 0; i < n; i++) ones[i] = 1.0;
    matvec(a0, ones, b, n);                      /* b = A x, x = (1,...,1) */

    double *aw = mat_alloc(n);                   /* matrice de travail (écrasée par les algos) */
    double *cmat = (o.algo == ALGO_MATMUL) ? mat_alloc(n) : NULL;
    float *adec = matf_alloc(n);                 /* A décompressée */
    float *ta = NULL, *tb = NULL;
    if (o.tiled) { ta = malloc(o.tile * o.tile * sizeof(float)); tb = malloc(o.tile * o.tile * sizeof(float)); }
    double t_setup = now() - t_setup0;

    /* ---------- Boucle mesurée ---------- */
    double t_comp = 0, t_dec = 0, t_calc = 0;
    size_t comp_size = 0;
    long done = 0;
    int status = 0;
    double t_loop0 = now();
    while (done < o.reps || (o.min_time > 0 && now() - t_loop0 < o.min_time)) {
        double t0 = now();
        if (o.tiled) {
            comp_tiled tm;
            if (comp_tiled_compress(&o.comp, af, n, o.tile, &tm)) { status = -2; break; }
            comp_size = tm.total_size;
            double t1 = now(); t_comp += t1 - t0;
            if (matmul_tiled(&o.comp, &tm, cmat, ta, tb, &t_dec)) { status = -2; comp_tiled_free(&tm); break; }
            t_calc += now() - t1;
            comp_tiled_free(&tm);
        } else {
            comp_buf cb;
            if (comp_compress(&o.comp, af, n, n, &cb)) { status = -2; break; }
            comp_size = cb.size;
            double t1 = now();
            if (comp_decompress(&o.comp, &cb, adec)) { status = -2; comp_buf_free(&cb); break; }
            comp_buf_free(&cb);
            double t2 = now();
            t_comp += t1 - t0; t_dec += t2 - t1;
            for (size_t k = 0; k < n * n; k++) aw[k] = adec[k];
            switch (o.algo) {
            case ALGO_MATMUL: matmul_naive(aw, aw, cmat, n); break;
            case ALGO_GAUSS:
                memcpy(rhs, b, n * sizeof *rhs);
                if (gauss_solve(aw, rhs, x, n)) status = -1;
                break;
            case ALGO_CHOLESKY:
                if (cholesky_solve(aw, b, x, n)) status = -1;
                break;
            }
            t_calc += now() - t2;
        }
        done++;
        if (status) break;
    }
    double t_loop = now() - t_loop0;
    if (o.tiled) t_calc -= t_dec;   /* matmul_tiled compte la décompression dans t_dec */

    /* ---------- Qualité (après la boucle) ---------- */
    double ratio = NAN, max_err = NAN, psnr = NAN, resid = NAN, errx = NAN, prod_err = NAN;
    if (done > 0 && status != -2) {
        ratio = (double)(n * n * sizeof(float)) / (double)comp_size;
        if (!o.tiled) {
            double me = 0, mse = 0, mn = af[0], mx = af[0];
            for (size_t k = 0; k < n * n; k++) {
                double e = (double)adec[k] - (double)af[k];
                me = fmax(me, fabs(e)); mse += e * e;
                mn = fmin(mn, af[k]); mx = fmax(mx, af[k]);
            }
            mse /= (double)(n * n);
            max_err = me;
            psnr = mse > 0 ? 20 * log10(mx - mn) - 10 * log10(mse) : INFINITY;
        }
        if (o.algo != ALGO_MATMUL && status == 0) {
            for (size_t k = 0; k < n * n; k++) aw[k] = adec[k];
            if (o.algo == ALGO_CHOLESKY)   /* Cholesky ne lit que le triangle inférieur : la compression */
                for (size_t i = 0; i < n; i++)   /* peut casser la symétrie, on mesure le système réellement résolu */
                    for (size_t j = i + 1; j < n; j++) aw[i * n + j] = aw[j * n + i];
            resid = rel_residual(aw, x, b, n);     /* résidu sur la matrice effectivement résolue */
            errx = err_inf_ones(x, n);             /* écart à la vraie solution du système d'origine */
        }
        if (o.algo == ALGO_MATMUL && o.check) {
            double *cref = mat_alloc(n);
            matmul_naive(a0, a0, cref, n);
            prod_err = rel_frobenius_diff(cmat, cref, n);
            free(cref);
        }
    }

    const char *st = status == 0 ? "ok" : status == -1 ? (o.algo == ALGO_CHOLESKY ? "not_spd" : "singular") : "comp_error";
    FILE *out = stdout;
    if (o.csv && !(out = fopen(o.csv, "a"))) { perror(o.csv); out = stdout; }
    if (o.header)
        fprintf(out, "algo,compressor,strategy,n,rel_eb,zfp_rate,input,reps,setup_s,loop_s,per_rep_s,"
                     "comp_s,decomp_s,calc_s,ratio,max_abs_err,psnr_db,residual,err_x_inf,prod_rel_err,scale,status\n");
    fprintf(out, "%s,%s,%s,%zu,%g,%g,%s,%ld,%.6f,%.6f,%.6e,%.6f,%.6f,%.6f,%.4f,%.3e,%.2f,%.3e,%.3e,%.3e,%.6g,%s\n",
            algo_names[o.algo], comp_name(o.comp.kind), o.tiled ? "tiles" : "full", n, o.comp.rel_eb,
            o.comp.zfp_rate, o.input ? "sdrbench" : "synthetic", done, t_setup, t_loop,
            done ? t_loop / done : NAN, t_comp, t_dec, t_calc, ratio, max_err, psnr, resid, errx, prod_err,
            scale, st);
    if (out != stdout) fclose(out);

    if (!o.quiet)
        fprintf(stderr, "[gc_bench] %s/%s n=%zu : %ld rép. en %.3f s (%.3e s/rép.), ratio %.2f, "
                        "err_x %.2e, résidu %.2e, statut %s\n",
                algo_names[o.algo], comp_name(o.comp.kind), n, done, t_loop, done ? t_loop / done : NAN,
                ratio, errx, resid, st);

    free(block); free(a0); free(af); free(ones); free(b); free(rhs); free(x);
    free(aw); free(cmat); free(adec); free(ta); free(tb);
    return status == 0 ? 0 : 1;
}
