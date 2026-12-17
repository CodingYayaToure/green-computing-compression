/* compress.h : couche commune none / zfp / SZ3 sur des matrices float32 n x n */
#ifndef GC_COMPRESS_H
#define GC_COMPRESS_H
#include <stddef.h>

typedef enum { COMP_NONE = 0, COMP_ZFP, COMP_SZ3 } comp_kind;

typedef struct {
    comp_kind kind;
    double rel_eb;      /* borne d'erreur relative à l'étendue (max-min) du tableau */
    double zfp_rate;    /* > 0 : zfp en taux fixe (bits/valeur) au lieu de la précision fixe */
} comp_cfg;

typedef struct {
    void  *data;
    size_t size;        /* octets compressés */
    size_t nx, ny;      /* dimensions du tableau compressé */
    double abs_eb;      /* borne absolue effectivement utilisée */
    int    sz3_owned;   /* 1 si data vient de SZ3 (libération par free_buf) */
} comp_buf;

const char *comp_name(comp_kind k);
int  comp_parse(const char *s, comp_kind *k);   /* 0 si OK */
int  comp_available(comp_kind k);               /* 1 si compilé avec ce compresseur */

/* Compresse src (ny lignes x nx colonnes, float32). 0 si OK. */
int  comp_compress(const comp_cfg *cfg, const float *src, size_t nx, size_t ny, comp_buf *out);
/* Décompresse dans dst (nx*ny floats déjà alloués). 0 si OK. */
int  comp_decompress(const comp_cfg *cfg, const comp_buf *in, float *dst);
void comp_buf_free(comp_buf *b);

/* --- Stratégie "tuiles" : matrice découpée en tuiles t x t compressées indépendamment --- */
typedef struct {
    size_t n, t, nt;    /* n = nt * t */
    comp_buf *tiles;    /* nt * nt tuiles, row-major */
    size_t total_size;
} comp_tiled;

int  comp_tiled_compress(const comp_cfg *cfg, const float *src, size_t n, size_t t, comp_tiled *out);
int  comp_tiled_get(const comp_cfg *cfg, const comp_tiled *m, size_t bi, size_t bj, float *tile);
void comp_tiled_free(comp_tiled *m);

#endif
