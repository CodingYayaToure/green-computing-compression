#include "compress.h"
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef HAVE_ZFP
#include <zfp.h>
#endif
#ifdef HAVE_SZ3
#include <sz3c.h>
#endif

const char *comp_name(comp_kind k)
{
    switch (k) { case COMP_ZFP: return "zfp"; case COMP_SZ3: return "sz3"; default: return "none"; }
}

int comp_parse(const char *s, comp_kind *k)
{
    if (!strcmp(s, "none") || !strcmp(s, "raw")) { *k = COMP_NONE; return 0; }
    if (!strcmp(s, "zfp")) { *k = COMP_ZFP; return 0; }
    if (!strcmp(s, "sz3") || !strcmp(s, "sz")) { *k = COMP_SZ3; return 0; }
    return -1;
}

int comp_available(comp_kind k)
{
    switch (k) {
    case COMP_NONE: return 1;
#ifdef HAVE_ZFP
    case COMP_ZFP: return 1;
#endif
#ifdef HAVE_SZ3
    case COMP_SZ3: return 1;
#endif
    default: return 0;
    }
}

static double value_range(const float *a, size_t len)
{
    float mn = FLT_MAX, mx = -FLT_MAX;
    for (size_t k = 0; k < len; k++) { if (a[k] < mn) mn = a[k]; if (a[k] > mx) mx = a[k]; }
    return (double)mx - (double)mn;
}

#ifdef HAVE_ZFP
/* Configure le flux zfp selon cfg ; même réglage en compression et en décompression. */
static void zfp_setup(zfp_stream *zs, const comp_cfg *cfg, double abs_eb)
{
    if (cfg->zfp_rate > 0.0)
        zfp_stream_set_rate(zs, cfg->zfp_rate, zfp_type_float, 2, 0);
    else
        zfp_stream_set_accuracy(zs, abs_eb);
}
#endif

int comp_compress(const comp_cfg *cfg, const float *src, size_t nx, size_t ny, comp_buf *out)
{
    memset(out, 0, sizeof *out);
    out->nx = nx; out->ny = ny;
    double range = value_range(src, nx * ny);
    out->abs_eb = cfg->rel_eb * (range > 0.0 ? range : 1.0);

    switch (cfg->kind) {
    case COMP_NONE:
        out->size = nx * ny * sizeof(float);
        out->data = malloc(out->size);
        if (!out->data) return -1;
        memcpy(out->data, src, out->size);
        return 0;

#ifdef HAVE_ZFP
    case COMP_ZFP: {
        /* zfp_field n'est pas const : il ne modifie pas src en compression */
        zfp_field *field = zfp_field_2d((void *)src, zfp_type_float, nx, ny);
        zfp_stream *zs = zfp_stream_open(NULL);
        zfp_setup(zs, cfg, out->abs_eb);
        size_t cap = zfp_stream_maximum_size(zs, field);
        void *buf = malloc(cap);
        if (!buf) { zfp_field_free(field); zfp_stream_close(zs); return -1; }
        bitstream *bs = stream_open(buf, cap);
        zfp_stream_set_bit_stream(zs, bs);
        zfp_stream_rewind(zs);
        size_t sz = zfp_compress(zs, field);
        stream_close(bs);
        zfp_field_free(field);
        zfp_stream_close(zs);
        if (sz == 0) { free(buf); fprintf(stderr, "zfp_compress a échoué\n"); return -1; }
        out->data = buf;
        out->size = sz;
        return 0;
    }
#endif

#ifdef HAVE_SZ3
    case COMP_SZ3: {
        /* Copie défensive : on ne garantit pas que SZ3 laisse l'entrée intacte. */
        float *copy = malloc(nx * ny * sizeof(float));
        if (!copy) return -1;
        memcpy(copy, src, nx * ny * sizeof(float));
        size_t outsize = 0;
        /* Mode ABS avec la borne absolue calculée ici : identique à zfp (même tolérance). */
        unsigned char *bytes = SZ_compress_args(SZ_FLOAT, copy, &outsize, ABS, out->abs_eb, 0.0, 0.0,
                                                0, 0, 0, ny, nx);   /* r2 = lent, r1 = rapide */
        free(copy);
        if (!bytes) { fprintf(stderr, "SZ_compress_args a échoué\n"); return -1; }
        out->data = bytes;
        out->size = outsize;
        out->sz3_owned = 1;
        return 0;
    }
#endif
    default:
        fprintf(stderr, "compresseur '%s' non compilé (voir Makefile)\n", comp_name(cfg->kind));
        return -1;
    }
}

int comp_decompress(const comp_cfg *cfg, const comp_buf *in, float *dst)
{
    switch (cfg->kind) {
    case COMP_NONE:
        memcpy(dst, in->data, in->size);
        return 0;

#ifdef HAVE_ZFP
    case COMP_ZFP: {
        zfp_field *field = zfp_field_2d(dst, zfp_type_float, in->nx, in->ny);
        zfp_stream *zs = zfp_stream_open(NULL);
        zfp_setup(zs, cfg, in->abs_eb);
        bitstream *bs = stream_open(in->data, in->size);
        zfp_stream_set_bit_stream(zs, bs);
        zfp_stream_rewind(zs);
        size_t ok = zfp_decompress(zs, field);
        stream_close(bs);
        zfp_field_free(field);
        zfp_stream_close(zs);
        if (!ok) { fprintf(stderr, "zfp_decompress a échoué\n"); return -1; }
        return 0;
    }
#endif

#ifdef HAVE_SZ3
    case COMP_SZ3: {
        float *res = SZ_decompress(SZ_FLOAT, in->data, in->size, 0, 0, 0, in->ny, in->nx);
        if (!res) { fprintf(stderr, "SZ_decompress a échoué\n"); return -1; }
        memcpy(dst, res, in->nx * in->ny * sizeof(float));
#ifdef SZ3_HAVE_FREE_BUF
        free_buf(res);
#else
        free(res);
#endif
        return 0;
    }
#endif
    default:
        return -1;
    }
}

void comp_buf_free(comp_buf *b)
{
    if (!b || !b->data) return;
#if defined(HAVE_SZ3) && defined(SZ3_HAVE_FREE_BUF)
    /* tampons SZ3 alloués côté C++ : libérés par free_buf. Les autres par free. */
    if (b->sz3_owned) free_buf(b->data); else free(b->data);
#else
    free(b->data);
#endif
    b->data = NULL;
    b->size = 0;
}

int comp_tiled_compress(const comp_cfg *cfg, const float *src, size_t n, size_t t, comp_tiled *out)
{
    memset(out, 0, sizeof *out);
    if (t == 0 || n % t != 0) {
        fprintf(stderr, "tuiles : n=%zu doit être un multiple de la taille de tuile t=%zu\n", n, t);
        return -1;
    }
    out->n = n; out->t = t; out->nt = n / t;
    out->tiles = calloc(out->nt * out->nt, sizeof *out->tiles);
    float *tile = malloc(t * t * sizeof(float));
    if (!out->tiles || !tile) { free(tile); return -1; }
    for (size_t bi = 0; bi < out->nt; bi++)
        for (size_t bj = 0; bj < out->nt; bj++) {
            for (size_t i = 0; i < t; i++)
                memcpy(tile + i * t, src + (bi * t + i) * n + bj * t, t * sizeof(float));
            comp_buf *cb = &out->tiles[bi * out->nt + bj];
            if (comp_compress(cfg, tile, t, t, cb) != 0) { free(tile); comp_tiled_free(out); return -1; }
            out->total_size += cb->size;
        }
    free(tile);
    return 0;
}

int comp_tiled_get(const comp_cfg *cfg, const comp_tiled *m, size_t bi, size_t bj, float *tile)
{
    return comp_decompress(cfg, &m->tiles[bi * m->nt + bj], tile);
}

void comp_tiled_free(comp_tiled *m)
{
    if (!m->tiles) return;
    for (size_t k = 0; k < m->nt * m->nt; k++) comp_buf_free(&m->tiles[k]);
    free(m->tiles);
    m->tiles = NULL;
}
