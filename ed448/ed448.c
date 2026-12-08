/* Ed448 and X448, derived from libdecaf (Copyright (c) 2014-2017 Cryptography Research, Inc.; MIT
 * licence, see LICENSE-libdecaf.txt): field representation, 4-isogenous twisted curve and EdDSA logic.
 * Changes, with the techniques of the QtEd code (README, DECISIONS ADR-031):
 *   field        plain C multiplication on independent 128-bit columns (f448.h), divsteps inversion
 *   [k]B         signed comb of 15 blocks of 6 teeth (90 KiB) instead of 5 x 5 x 18 (15 KiB), constant-time
 *                lookups with AVX2, 75 additions and 4 doublings instead of 90 and 17
 *   verification interleaved wNAF with a window of 12 for B (1024 points, 168 KiB) instead of 5
 *   encodings    one divsteps inversion instead of an inverse square root
 *   X448         Montgomery ladder of RFC 7748 on this field
 *
 * Curves.  E : x^2 + y^2 = 1 + d x^2 y^2, d = -39081 (Ed448); E' : -x^2 + y^2 = 1 + (d - 1) x^2 y^2.
 * theta : E -> E' and theta' : E' -> E (Hamburg), theta' o theta = [4], kernels the rational 4-torsion.
 * The comb and wNAF tables hold multiples of B' = theta([1/4 mod l] B): theta'([k]B') = [k]B.  The
 * verification computes [4S]B' - [k]theta(A) = theta([S]B - [k]A) on E' and compares it to theta(R),
 * which is [4]([S]B - [k]A - R) = O. */
#include "ed448.h"
#include "f448.h"
#include "ed448_constants.h"
#include "../src/keccak.h"
#include <string.h>
#if defined(QTED_CT_TEST)
#include <valgrind/memcheck.h>
#define DECLASSIFY(p, n) VALGRIND_MAKE_MEM_DEFINED(p, n)   /* public outputs computed from secrets */
#else
#define DECLASSIFY(p, n) ((void)0)
#endif

typedef __int128 i128;
typedef struct { fe X, Y, Z, T; } pt;                 /* extended coordinates, on E or E' */
typedef struct { fe ypx, ymx, xy2d; } niels;          /* affine point of E': y + x, y - x, 2 (d - 1) x y */
typedef struct { fe YpX, YmX, Z2, T2d; } cached;      /* projective point of E': Y + X, Y - X, 2 Z, 2 (d - 1) T */

#define ED_INLINE static inline __attribute__((always_inline))
#define D_SMALL 39081u                                /* -d */
#define D2X2_SMALL 78164u                             /* -2 (d - 1) */
#define WNAF_A_WINDOW 5
#define WNAF_MAX 450

static void wipe(void *p, size_t n)
{
    volatile uint8_t *v = (volatile uint8_t *)p;
    while (n--) *v++ = 0;
}

static inline uint64_t barrier(uint64_t x)
{
#if defined(__GNUC__)
    __asm__("" : "+r"(x));
#endif
    return x;
}

/* ------------------------------------------------------------------ inversion
 * Bernstein-Yang divsteps on eight signed limbs of 62 bits; (49 * 448 + 57)/17 = 1295 divsteps for a
 * 448-bit modulus: 21 batches of 62.  Same code as the P-521 inversion. */
typedef struct { int64_t v[8]; } s62;
typedef struct { int64_t u, v, q, r; } mat62;
#define M62 ((int64_t)(UINT64_MAX >> 2))
#define INV_BATCHES 21
static const int64_t MOD_P62[8] = {-1, 0, 0, -((int64_t)1 << 38), 0, 0, 0, (int64_t)1 << 14};   /* -1 - 2^224 + 2^448 */
#define MOD_P_INV62 ((uint64_t)M62)                                                               /* p^-1 mod 2^62 */

static int64_t divsteps62(int64_t eta, uint64_t f0, uint64_t g0, mat62 *t)
{
    uint64_t u = 1, v = 0, q = 0, r = 1, f = f0, g = g0, x, y, z, m1, m2;
    for (int i = 0; i < 62; i++) {
        m1 = barrier((uint64_t)(eta >> 63));
        m2 = barrier((uint64_t)0 - (g & 1));
        x = (f ^ m1) - m1; y = (u ^ m1) - m1; z = (v ^ m1) - m1;
        g += x & m2; q += y & m2; r += z & m2;
        m1 &= m2;
        eta = (int64_t)(((uint64_t)eta ^ m1) - (m1 + 1));
        f += g & m1; u += q & m1; v += r & m1;
        g >>= 1; u <<= 1; v <<= 1;
    }
    t->u = (int64_t)u; t->v = (int64_t)v; t->q = (int64_t)q; t->r = (int64_t)r;
    return eta;
}

static void update_de(s62 *d, s62 *e, const mat62 *t)
{
    const int64_t u = t->u, v = t->v, q = t->q, r = t->r;
    const int64_t sd = d->v[7] >> 63, se = e->v[7] >> 63;
    int64_t md = (u & sd) + (v & se), me = (q & sd) + (r & se);
    i128 cd = (i128)u * d->v[0] + (i128)v * e->v[0];
    i128 ce = (i128)q * d->v[0] + (i128)r * e->v[0];
    md -= (int64_t)((MOD_P_INV62 * (uint64_t)cd + (uint64_t)md) & (uint64_t)M62);
    me -= (int64_t)((MOD_P_INV62 * (uint64_t)ce + (uint64_t)me) & (uint64_t)M62);
    cd += (i128)MOD_P62[0] * md; ce += (i128)MOD_P62[0] * me;
    cd >>= 62; ce >>= 62;
    for (int i = 1; i < 8; i++) {
        cd += (i128)u * d->v[i] + (i128)v * e->v[i] + (i128)MOD_P62[i] * md;
        ce += (i128)q * d->v[i] + (i128)r * e->v[i] + (i128)MOD_P62[i] * me;
        d->v[i - 1] = (int64_t)cd & M62; cd >>= 62;
        e->v[i - 1] = (int64_t)ce & M62; ce >>= 62;
    }
    d->v[7] = (int64_t)cd; e->v[7] = (int64_t)ce;
}

static void update_fg(s62 *f, s62 *g, const mat62 *t)
{
    const int64_t u = t->u, v = t->v, q = t->q, r = t->r;
    i128 cf = (i128)u * f->v[0] + (i128)v * g->v[0];
    i128 cg = (i128)q * f->v[0] + (i128)r * g->v[0];
    cf >>= 62; cg >>= 62;
    for (int i = 1; i < 8; i++) {
        cf += (i128)u * f->v[i] + (i128)v * g->v[i];
        cg += (i128)q * f->v[i] + (i128)r * g->v[i];
        f->v[i - 1] = (int64_t)cf & M62; cf >>= 62;
        g->v[i - 1] = (int64_t)cg & M62; cg >>= 62;
    }
    f->v[7] = (int64_t)cf; g->v[7] = (int64_t)cg;
}

void fe_inv(fe *o, const fe *a)
{
    s62 d = {{0}}, e = {{1}}, f, g;
    mat62 t;
    int64_t eta = -1, r[8], m;
    uint8_t b[56];
    uint64_t in[7] = {0}, out[7] = {0};

    fe_tobytes(b, a);
    for (int i = 0; i < 56; i++) in[i >> 3] |= (uint64_t)b[i] << (8 * (i & 7));
    for (int i = 0; i < 8; i++) {
        unsigned bit = 62 * (unsigned)i, j = bit >> 6, s = bit & 63;
        uint64_t x = in[j] >> s;
        if (s > 2 && j + 1 < 7) x |= in[j + 1] << (64 - s);
        g.v[i] = (int64_t)(x & (uint64_t)M62);
        f.v[i] = MOD_P62[i];
    }
    for (int i = 0; i < INV_BATCHES; i++) {
        eta = divsteps62(eta, (uint64_t)f.v[0], (uint64_t)g.v[0], &t);
        update_de(&d, &e, &t);
        update_fg(&f, &g, &t);
    }
    /* f = +-1, the inverse is d times the sign of f; d in (-2p, p) */
    for (int i = 0; i < 8; i++) r[i] = d.v[i];
    m = (int64_t)barrier((uint64_t)(r[7] >> 63));
    for (int i = 0; i < 8; i++) r[i] += MOD_P62[i] & m;
    m = (int64_t)barrier((uint64_t)(f.v[7] >> 63));
    for (int i = 0; i < 8; i++) r[i] = (r[i] ^ m) - m;
    for (int i = 0; i < 7; i++) { r[i + 1] += r[i] >> 62; r[i] &= M62; }
    m = (int64_t)barrier((uint64_t)(r[7] >> 63));
    for (int i = 0; i < 8; i++) r[i] += MOD_P62[i] & m;
    for (int i = 0; i < 7; i++) { r[i + 1] += r[i] >> 62; r[i] &= M62; }
    for (int i = 0; i < 8; i++) {
        unsigned bit = 62 * (unsigned)i, j = bit >> 6, s = bit & 63;
        out[j] |= (uint64_t)r[i] << s;
        if (s > 2 && j + 1 < 7) out[j + 1] |= (uint64_t)r[i] >> (64 - s);
    }
    for (int i = 0; i < 56; i++) b[i] = (uint8_t)(out[i >> 3] >> (8 * (i & 7)));
    fe_frombytes(o, b);
}

/* a^(p - 2) = (a^((p - 3)/4))^4 a */
void fe_inv_fermat(fe *o, const fe *a)
{
    fe t;
    fe_pow_p34(&t, a);
    fe_sqr(&t, &t); fe_sqr(&t, &t);
    fe_mul(o, &t, a);
}

/* ------------------------------------------------------------------ scalars modulo l, 64-bit words
 * l = 2^446 - c with c < 2^224: x = lo + hi 2^446 = lo + hi c mod l.  Three folds take any value below
 * 2^960 below 2l, then one conditional subtraction.  Constant time. */
static void sc_cond_sub(uint64_t r[7], const uint64_t x[7])
{
    uint64_t s[7], borrow = 0, m;
    for (int i = 0; i < 7; i++) {
        f448_u128 dd = (f448_u128)x[i] - ED448_L[i] - borrow;
        s[i] = (uint64_t)dd; borrow = (uint64_t)(dd >> 127);
    }
    m = barrier(borrow - 1);                     /* all ones when x >= l */
    for (int i = 0; i < 7; i++) r[i] = (s[i] & m) | (x[i] & ~m);
}

static void sc_reduce(uint64_t r[7], const uint64_t *x, int n)
{
    uint64_t t[15] = {0};
    memcpy(t, x, (size_t)n * 8);
    for (int round = 0; round < 3; round++) {
        uint64_t hi[9], u[15] = {0};
        for (int i = 0; i < 9; i++) hi[i] = (t[6 + i] >> 62) | (i + 7 < 15 ? t[7 + i] << 2 : 0);
        for (int i = 0; i < 6; i++) u[i] = t[i];
        u[6] = t[6] & (((uint64_t)1 << 62) - 1);
        for (int i = 0; i < 9; i++) {
            f448_u128 c = 0;
            for (int j = 0; j < 4; j++) {
                c += (f448_u128)hi[i] * ED448_LC[j] + u[i + j];
                u[i + j] = (uint64_t)c; c >>= 64;
            }
            for (int j = i + 4; j < 15; j++) { c += u[j]; u[j] = (uint64_t)c; c >>= 64; }
        }
        memcpy(t, u, sizeof t);
    }
    sc_cond_sub(r, t);
    wipe(t, sizeof t);
}

static void sc_frombytes_wide(uint64_t r[7], const uint8_t *in, size_t n)     /* n <= 120 bytes */
{
    uint64_t w[15] = {0};
    for (size_t i = 0; i < n; i++) w[i >> 3] |= (uint64_t)in[i] << (8 * (i & 7));
    sc_reduce(r, w, 15);
    wipe(w, sizeof w);
}

static void sc_tobytes(uint8_t out[57], const uint64_t a[7])
{
    for (int i = 0; i < 56; i++) out[i] = (uint8_t)(a[i >> 3] >> (8 * (i & 7)));
    out[56] = 0;
}

/* 1 when the 57-byte value is below l (public input) */
static int sc_frombytes_canonical(uint64_t r[7], const uint8_t in[57])
{
    if (in[56]) return 0;
    for (int i = 0; i < 7; i++) r[i] = 0;
    for (int i = 0; i < 56; i++) r[i >> 3] |= (uint64_t)in[i] << (8 * (i & 7));
    for (int i = 6; i >= 0; i--) {
        if (r[i] < ED448_L[i]) return 1;
        if (r[i] > ED448_L[i]) return 0;
    }
    return 0;
}

static void sc_add(uint64_t r[7], const uint64_t a[7], const uint64_t b[7])
{
    uint64_t t[7];
    f448_u128 c = 0;
    for (int i = 0; i < 7; i++) { c += (f448_u128)a[i] + b[i]; t[i] = (uint64_t)c; c >>= 64; }
    sc_cond_sub(r, t);                           /* a + b < 2l < 2^448 */
}

static void sc_mul(uint64_t r[7], const uint64_t a[7], const uint64_t b[7])
{
    uint64_t t[14] = {0};
    for (int i = 0; i < 7; i++) {
        f448_u128 c = 0;
        for (int j = 0; j < 7; j++) { c += (f448_u128)a[i] * b[j] + t[i + j]; t[i + j] = (uint64_t)c; c >>= 64; }
        t[i + 7] = (uint64_t)c;
    }
    sc_reduce(r, t, 14);
    wipe(t, sizeof t);
}

/* e = (k + 2^N - 1)/2 mod l, constant time */
static void sc_comb_recode(uint64_t e[7], const uint64_t k[7])
{
    uint64_t t[7], m;
    f448_u128 c = 0;
    sc_add(t, k, ED448_COMB_C);
    m = (uint64_t)0 - (t[0] & 1);
    for (int i = 0; i < 7; i++) { c += (f448_u128)t[i] + (ED448_L[i] & m); t[i] = (uint64_t)c; c >>= 64; }
    for (int i = 0; i < 6; i++) e[i] = (t[i] >> 1) | (t[i + 1] << 63);
    e[6] = (t[6] >> 1) | ((uint64_t)c << 63);
    wipe(t, sizeof t);
}

/* width-w NAF of a public scalar below 2^448, digits indexed by bit position (the method of libsecp256k1:
 * runs of zeros are skipped without shifting the scalar); returns the length */
static int wnaf(int16_t digits[WNAF_MAX], const uint64_t k[7], int w)
{
    int carry = 0, last = 0, bit = 0;
    memset(digits, 0, WNAF_MAX * sizeof digits[0]);
    while (bit < 448) {
        int now, word;
        unsigned pos;
        if ((int)((k[bit >> 6] >> (bit & 63)) & 1) == carry) { bit++; continue; }
        now = w < 448 - bit ? w : 448 - bit;
        pos = (unsigned)bit;
        word = (int)(k[pos >> 6] >> (pos & 63));
        if ((pos & 63) + (unsigned)now > 64 && (pos >> 6) + 1 < 7) word |= (int)(k[(pos >> 6) + 1] << (64 - (pos & 63)));
        word = (word & ((1 << now) - 1)) + carry;
        carry = (word >> (w - 1)) & 1;
        word -= carry << w;
        digits[bit] = (int16_t)word;
        last = bit;
        bit += now;
    }
    if (carry) { digits[448] = 1; last = 448; }
    return last + 1;
}

/* ------------------------------------------------------------------ group law on E' (a = -1)
 * Same formulas as the QtEd code: dbl-2008-hwcd (4M + 4S), add-2008-hwcd-3 (7M mixed, 8M cached).
 * Inputs: coordinates below U (products); the bounds of every operand stay below 2^60. */
ED_INLINE void e2_dbl(pt *r, const pt *p, int need_t)
{
    fe A, B, C, E, F, G, H, t;
    fe_sqr(&A, &p->X);
    fe_sqr(&B, &p->Y);
    fe_sqr(&C, &p->Z);
    fe_add_nc(&t, &p->X, &p->Y);              /* < 2U */
    fe_sqr(&E, &t);
    fe_add_nc(&t, &A, &B);                    /* < 2U */
    fe_sub_nc(&E, &E, &t);                    /* 2XY            < U + 2^58 */
    fe_sub_nc(&G, &B, &A);                    /* B - A          < U + 2^58 */
    fe_add_nc(&C, &C, &C);                    /* 2Z^2           < 2U */
    fe_sub_nc(&F, &G, &C);                    /* G - C          < U + 2^59 */
    fe_neg_nc(&H, &t);                        /* -A - B         < 2^58 */
    fe_mul(&r->X, &E, &F);
    fe_mul(&r->Y, &G, &H);
    fe_mul(&r->Z, &F, &G);
    if (need_t) fe_mul(&r->T, &E, &H);
}

/* r = p + q or p - q, q = (y2 + x2, y2 - x2, z2, 2 (d - 1) t2), z2 = 2 Z2 or NULL for an affine q */
ED_INLINE void e2_add(pt *r, const pt *p, const fe *ypx2, const fe *ymx2, const fe *z2, const fe *t2d2, int need_t, int sub)
{
    fe A, B, C, D, E, F, G, H, t;
    fe_sub_nc(&t, &p->Y, &p->X);              /* < U + 2^58 */
    fe_mul(&A, &t, sub ? ypx2 : ymx2);
    fe_add_nc(&t, &p->Y, &p->X);              /* < 2U */
    fe_mul(&B, &t, sub ? ymx2 : ypx2);
    fe_mul(&C, &p->T, t2d2);
    if (z2) fe_mul(&D, &p->Z, z2); else fe_add_nc(&D, &p->Z, &p->Z);   /* < 2U */
    fe_sub_nc(&E, &B, &A);                    /* < U + 2^58 */
    fe_add_nc(&H, &B, &A);                    /* < 2U */
    if (!sub) { fe_sub_nc(&F, &D, &C); fe_add_nc(&G, &D, &C); }
    else      { fe_add_nc(&F, &D, &C); fe_sub_nc(&G, &D, &C); }
    fe_mul(&r->X, &E, &F);
    fe_mul(&r->Y, &G, &H);
    fe_mul(&r->Z, &F, &G);
    if (need_t) fe_mul(&r->T, &E, &H);
}

static void e2_to_cached(cached *c, const pt *p)
{
    fe t;
    fe_add_nc(&t, &p->Y, &p->X); fe_carry(&c->YpX, &t);
    fe_sub_nc(&t, &p->Y, &p->X); fe_carry(&c->YmX, &t);
    fe_add_nc(&t, &p->Z, &p->Z); fe_carry(&c->Z2, &t);
    fe_mul_small(&t, &p->T, D2X2_SMALL); fe_neg_nc(&t, &t); fe_carry(&c->T2d, &t);
}

static void pt_identity(pt *r) { fe_zero(&r->X); fe_one(&r->Y); fe_one(&r->Z); fe_zero(&r->T); }

/* theta : E -> E', (x, y) -> (2xy / (y^2 - x^2), (y^2 + x^2) / (2 - y^2 - x^2)), 4S + 4M; T of p unused */
static void theta(pt *r, const pt *p)
{
    fe A, B, C, E, F, G, H, t;
    fe_sqr(&A, &p->X);
    fe_sqr(&B, &p->Y);
    fe_sqr(&C, &p->Z);
    fe_add_nc(&t, &p->X, &p->Y);
    fe_sqr(&E, &t);
    fe_add_nc(&G, &A, &B);                    /* y^2 + x^2      < 2U */
    fe_sub_nc(&E, &E, &G);                    /* 2xy */
    fe_sub_nc(&F, &B, &A);                    /* y^2 - x^2 */
    fe_add_nc(&C, &C, &C);
    fe_sub_nc(&H, &C, &G);                    /* 2 - y^2 - x^2  < 2U + 2^58 */
    fe_mul(&r->X, &E, &H);
    fe_mul(&r->Y, &G, &F);
    fe_mul(&r->Z, &F, &H);
    fe_mul(&r->T, &E, &G);
}

/* theta' : E' -> E, (x, y) -> (2xy / (y^2 + x^2), (y^2 - x^2) / (2 - y^2 + x^2)), 4S + 3M (no T) */
static void theta_dual(pt *r, const pt *p)
{
    fe A, B, C, E, F, G, H, t;
    fe_sqr(&A, &p->X);
    fe_sqr(&B, &p->Y);
    fe_sqr(&C, &p->Z);
    fe_add_nc(&t, &p->X, &p->Y);
    fe_sqr(&E, &t);
    fe_add_nc(&G, &A, &B);                    /* y^2 + x^2 */
    fe_sub_nc(&E, &E, &G);                    /* 2xy */
    fe_sub_nc(&F, &B, &A);                    /* y^2 - x^2 */
    fe_add_nc(&C, &C, &C);
    fe_add_nc(&H, &C, &A);
    fe_sub_nc(&H, &H, &B);                    /* 2 - y^2 + x^2  < 3U + 2^58 */
    fe_mul(&r->X, &E, &H);
    fe_mul(&r->Y, &F, &G);
    fe_mul(&r->Z, &G, &H);
    fe_zero(&r->T);
}

/* ------------------------------------------------------------------ encodings on E (RFC 8032, 5.2.2 and 5.2.3) */
static void encode(uint8_t out[57], const pt *p)
{
    fe zi, x, y;
    uint8_t xb[56];
    fe_inv(&zi, &p->Z);
    fe_mul(&x, &p->X, &zi);
    fe_mul(&y, &p->Y, &zi);
    fe_tobytes(out, &y);
    fe_tobytes(xb, &x);
    out[56] = (uint8_t)((xb[0] & 1) << 7);
}

/* affine point of E with Z = 1; 0 for an invalid encoding and for x = 0 (the identity and the point of
 * order 2), which libdecaf and OpenSSL refuse as well (public input, variable time) */
static int decode(pt *r, const uint8_t in[57])
{
    fe y, y2, u, v, w, u2, u3v, x, t;
    uint8_t xb[56];
    int sign = in[56] >> 7;
    if (in[56] & 0x7f) return 0;
    if (!fe_frombytes(&y, in)) return 0;
    fe_sqr(&y2, &y);
    fe_one(&t);
    fe_sub_nc(&u, &y2, &t); fe_carry(&u, &u);                 /* y^2 - 1 */
    if (fe_iszero(&u)) return 0;                              /* x = 0 refused, as by libdecaf and OpenSSL */
    fe_mul_small(&w, &y2, D_SMALL); fe_add_nc(&w, &w, &t);
    fe_neg_nc(&v, &w); fe_carry(&v, &v);                      /* d y^2 - 1 */
    /* x = u^3 v (u^5 v^3)^((p - 3)/4) */
    fe_sqr(&u2, &u);
    fe_mul(&u3v, &u2, &u); fe_mul(&u3v, &u3v, &v);
    fe_sqr(&t, &v); fe_mul(&t, &t, &u2); fe_mul(&t, &t, &u3v);  /* u^5 v^3 */
    fe_pow_p34(&t, &t);
    fe_mul(&x, &u3v, &t);
    fe_sqr(&t, &x); fe_mul(&t, &t, &v);
    if (!fe_eq(&t, &u)) return 0;
    fe_tobytes(xb, &x);
    if (fe_iszero(&x) && sign) return 0;
    if ((xb[0] & 1) != sign) { fe_neg_nc(&x, &x); fe_carry(&x, &x); }
    r->X = x; r->Y = y; fe_one(&r->Z); fe_mul(&r->T, &x, &y);
    return 1;
}

/* 1 when the encoding rb decodes to a point R of E with theta(R) = q (q on E').  theta(R) has the
 * y-coordinate (y^2 + x^2)/(2 - y^2 - x^2) with x^2 = u/v, a rational function of y: q must have it, which
 * leaves q = theta(R) or theta(-R).  Then x = x_q (y^2 - x^2)/(2y) is the x of R, recovered with one
 * inversion instead of the square root of a decoding; its parity selects the sign.  y = 0 (R of order 4)
 * goes through the full decoding. */
static int theta_matches(const pt *q, const uint8_t rb[57])
{
    fe y, y2, u, v, w, one, y2v, n1, d1, l, r, xc, t;
    uint8_t xb[56];
    int sign = rb[56] >> 7;
    if (rb[56] & 0x7f) return 0;
    if (!fe_frombytes(&y, rb)) return 0;
    if (fe_iszero(&y)) {
        pt R, R2;
        if (!decode(&R, rb)) return 0;
        theta(&R2, &R);
        fe_mul(&l, &q->X, &R2.Z); fe_mul(&r, &R2.X, &q->Z);
        if (!fe_eq(&l, &r)) return 0;
        fe_mul(&l, &q->Y, &R2.Z); fe_mul(&r, &R2.Y, &q->Z);
        return fe_eq(&l, &r);
    }
    fe_one(&one);
    fe_sqr(&y2, &y);
    fe_sub_nc(&u, &y2, &one); fe_carry(&u, &u);                  /* y^2 - 1 */
    if (fe_iszero(&u)) return 0;                                 /* x = 0 refused */
    fe_mul_small(&w, &y2, D_SMALL); fe_add_nc(&w, &w, &one);
    fe_neg_nc(&v, &w); fe_carry(&v, &v);                         /* d y^2 - 1 */
    fe_mul(&y2v, &y2, &v);
    fe_add_nc(&n1, &y2v, &u);                                    /* (y^2 + x^2) v */
    fe_add_nc(&d1, &v, &v); fe_sub_nc(&d1, &d1, &n1);            /* (2 - y^2 - x^2) v */
    fe_mul(&l, &q->Y, &d1); fe_mul(&r, &q->Z, &n1);
    if (!fe_eq(&l, &r)) return 0;
    fe_sub_nc(&t, &y2v, &u);                                     /* (y^2 - x^2) v */
    fe_mul(&l, &q->X, &t);
    fe_mul(&r, &q->Z, &y); fe_mul(&r, &r, &v); fe_add_nc(&r, &r, &r);
    fe_inv(&r, &r);
    fe_mul(&xc, &l, &r);
    fe_sqr(&t, &xc); fe_mul(&t, &t, &v);
    if (!fe_eq(&t, &u)) return 0;                                /* the x of R exists */
    fe_tobytes(xb, &xc);
    if (fe_iszero(&xc) && sign) return 0;
    return (xb[0] & 1) == sign;
}

/* ------------------------------------------------------------------ constant-time table lookup
 * out = table[idx] for entries of 24 words, every entry read; AVX2 selected at run time on x86-64.
 * ED448_LOOKUP_PORTABLE and ED448_LOOKUP_SSE2 force the other variants (tests). */
#if defined(__x86_64__) && defined(__GNUC__) && !defined(ED448_LOOKUP_PORTABLE)
#include <immintrin.h>
#if !defined(ED448_LOOKUP_SSE2)
__attribute__((target("avx2"), noinline))
static void lookup24_avx2(uint64_t *out, const uint64_t *table, unsigned entries, unsigned idx)
{
    const __m256i vidx = _mm256_set1_epi32((int)idx), one = _mm256_set1_epi32(1);
    __m256i vj = _mm256_setzero_si256(), a0 = vj, a1 = vj, a2 = vj, a3 = vj, a4 = vj, a5 = vj;
    for (unsigned j = 0; j < entries; j++) {
        const __m256i *e = (const __m256i *)(table + 24 * (size_t)j);
        const __m256i mask = _mm256_cmpeq_epi32(vj, vidx);
        vj = _mm256_add_epi32(vj, one);
        a0 = _mm256_or_si256(a0, _mm256_and_si256(mask, _mm256_loadu_si256(e)));
        a1 = _mm256_or_si256(a1, _mm256_and_si256(mask, _mm256_loadu_si256(e + 1)));
        a2 = _mm256_or_si256(a2, _mm256_and_si256(mask, _mm256_loadu_si256(e + 2)));
        a3 = _mm256_or_si256(a3, _mm256_and_si256(mask, _mm256_loadu_si256(e + 3)));
        a4 = _mm256_or_si256(a4, _mm256_and_si256(mask, _mm256_loadu_si256(e + 4)));
        a5 = _mm256_or_si256(a5, _mm256_and_si256(mask, _mm256_loadu_si256(e + 5)));
    }
    _mm256_storeu_si256((__m256i *)out, a0); _mm256_storeu_si256((__m256i *)out + 1, a1);
    _mm256_storeu_si256((__m256i *)out + 2, a2); _mm256_storeu_si256((__m256i *)out + 3, a3);
    _mm256_storeu_si256((__m256i *)out + 4, a4); _mm256_storeu_si256((__m256i *)out + 5, a5);
}
#endif
#if !defined(__AVX2__) || defined(ED448_LOOKUP_SSE2)
__attribute__((noinline))
static void lookup24_sse2(uint64_t *out, const uint64_t *table, unsigned entries, unsigned idx)
{
    const __m128i vidx = _mm_set1_epi32((int)idx), one = _mm_set1_epi32(1);
    __m128i vj = _mm_setzero_si128(), a[12];
    for (int i = 0; i < 12; i++) a[i] = vj;
    for (unsigned j = 0; j < entries; j++) {
        const __m128i *e = (const __m128i *)(table + 24 * (size_t)j);
        const __m128i mask = _mm_cmpeq_epi32(vj, vidx);
        vj = _mm_add_epi32(vj, one);
        for (int i = 0; i < 12; i++) a[i] = _mm_or_si128(a[i], _mm_and_si128(mask, _mm_loadu_si128(e + i)));
    }
    for (int i = 0; i < 12; i++) _mm_storeu_si128((__m128i *)out + i, a[i]);
}
#endif
static void lookup24(uint64_t *out, const uint64_t *table, unsigned entries, unsigned idx)
{
#if defined(ED448_LOOKUP_SSE2)
    lookup24_sse2(out, table, entries, idx);
#elif defined(__AVX2__)
    lookup24_avx2(out, table, entries, idx);
#else
    if (__builtin_cpu_supports("avx2")) lookup24_avx2(out, table, entries, idx);
    else lookup24_sse2(out, table, entries, idx);
#endif
}
#else
static void lookup24(uint64_t *out, const uint64_t *table, unsigned entries, unsigned idx)
{
    for (unsigned w = 0; w < 24; w++) out[w] = 0;
    for (unsigned j = 0; j < entries; j++) {
        uint64_t m = (uint64_t)0 - (uint64_t)(((j ^ idx) - 1) >> 31);
        for (unsigned w = 0; w < 24; w++) out[w] |= m & table[(size_t)j * 24 + w];
    }
}
#endif

/* seven 64-bit words -> eight 56-bit limbs */
ED_INLINE void fe_unpack(fe *o, const uint64_t w[7])
{
    o->v[0] = w[0] & F448_M56;
    o->v[1] = ((w[0] >> 56) | (w[1] << 8)) & F448_M56;
    o->v[2] = ((w[1] >> 48) | (w[2] << 16)) & F448_M56;
    o->v[3] = ((w[2] >> 40) | (w[3] << 24)) & F448_M56;
    o->v[4] = ((w[3] >> 32) | (w[4] << 32)) & F448_M56;
    o->v[5] = ((w[4] >> 24) | (w[5] << 40)) & F448_M56;
    o->v[6] = ((w[5] >> 16) | (w[6] << 48)) & F448_M56;
    o->v[7] = w[6] >> 8;
}

ED_INLINE void niels_unpack(niels *n, const uint64_t w[21])
{
    fe_unpack(&n->ypx, w); fe_unpack(&n->ymx, w + 7); fe_unpack(&n->xy2d, w + 14);
}

/* ------------------------------------------------------------------ [k]B, k < l, constant time
 * Signed comb on E' (as the QtEd comb): k = sum_{i < N} (2 e_i - 1) 2^i, e = (k + 2^N - 1)/2 mod l;
 * block b adds or subtracts one of its 32 entries; theta' brings the sum of the multiples of B' to E. */
static void base_mul(pt *r, const uint64_t k[7])
{
    uint64_t e[8], w[24];
    pt q;
    sc_comb_recode(e, k);
    e[7] = 0;
    pt_identity(&q);
    for (int i = ED448_COMB_SPACING - 1; i >= 0; i--) {
        if (i != ED448_COMB_SPACING - 1) e2_dbl(&q, &q, 1);
        for (int b = 0; b < ED448_COMB_BLOCKS; b++) {
            unsigned bits = 0, neg, idx;
            uint64_t m;
            niels n;
            for (int j = 0; j < ED448_COMB_TEETH; j++) {
                unsigned pos = (unsigned)((b * ED448_COMB_TEETH + j) * ED448_COMB_SPACING + i);
                bits |= (unsigned)((e[pos >> 6] >> (pos & 63)) & 1) << j;
            }
            neg = 1 ^ (bits >> (ED448_COMB_TEETH - 1));
            idx = (bits ^ (0u - neg)) & ((1u << (ED448_COMB_TEETH - 1)) - 1);
            lookup24(w, (const uint64_t *)ED448_COMB[b], 1u << (ED448_COMB_TEETH - 1), idx);
            niels_unpack(&n, w);
            /* negated entry: y + x and y - x swapped, 2 (d - 1) x y replaced by 4p - 2 (d - 1) x y */
            m = (uint64_t)0 - (uint64_t)neg;
            fe_cswap(&n.ypx, &n.ymx, m);
            for (int l = 0; l < 8; l++) {
                uint64_t bias = l == 4 ? F448_4P4 : F448_4P;
                n.xy2d.v[l] ^= m & (n.xy2d.v[l] ^ (bias - n.xy2d.v[l]));
            }
            e2_add(&q, &q, &n.ypx, &n.ymx, NULL, &n.xy2d, b != ED448_COMB_BLOCKS - 1, 0);
        }
    }
    theta_dual(r, &q);
    wipe(e, sizeof e); wipe(w, sizeof w); wipe(&q, sizeof q);
}

void ed448_base_mul_encode(uint8_t out[57], const uint8_t k[57])
{
    uint64_t s[7];
    pt r;
    sc_frombytes_wide(s, k, 57);
    base_mul(&r, s);
    encode(out, &r);
}

/* ------------------------------------------------------------------ [s]B' - [k]A' on E', variable time
 * Interleaved wNAF: window 12 for B' (static table), window 5 for A' (8 points built here). */
static void double_mul_vartime(pt *r, const uint64_t s[7], const uint64_t k[7], const pt *a2)
{
    int16_t ns[WNAF_MAX], nk[WNAF_MAX];
    int ls = wnaf(ns, s, ED448_WNAF_G_WINDOW), lk = wnaf(nk, k, WNAF_A_WINDOW), top = ls > lk ? ls : lk;
    cached ta[1 << (WNAF_A_WINDOW - 2)], c2;
    pt d2, t, q;

    /* odd multiples of -A' */
    t = *a2;
    fe_neg_nc(&t.X, &t.X); fe_carry(&t.X, &t.X); fe_neg_nc(&t.T, &t.T); fe_carry(&t.T, &t.T);
    e2_dbl(&d2, &t, 1);
    e2_to_cached(&c2, &d2);
    e2_to_cached(&ta[0], &t);
    for (int i = 1; i < (1 << (WNAF_A_WINDOW - 2)); i++) {
        e2_add(&t, &t, &c2.YpX, &c2.YmX, &c2.Z2, &c2.T2d, 1, 0);
        e2_to_cached(&ta[i], &t);
    }
    pt_identity(&q);
    for (int i = top - 1; i >= 0; i--) {
        int ds = i < ls ? ns[i] : 0, dk = i < lk ? nk[i] : 0;
        e2_dbl(&q, &q, ds || dk);
        if (ds) {
            niels n;
            niels_unpack(&n, ED448_WNAF_G[((ds < 0 ? -ds : ds) - 1) >> 1]);
            e2_add(&q, &q, &n.ypx, &n.ymx, NULL, &n.xy2d, dk != 0, ds < 0);
        }
        if (dk) {
            const cached *c = &ta[((dk < 0 ? -dk : dk) - 1) >> 1];
            e2_add(&q, &q, &c->YpX, &c->YmX, &c->Z2, &c->T2d, 0, dk < 0);
        }
    }
    *r = q;
}

/* ------------------------------------------------------------------ Ed448 */
static int hash_init(shake256_ctx *c, const uint8_t *ctx, size_t ctxlen)
{
    uint8_t dom[10] = {'S', 'i', 'g', 'E', 'd', '4', '4', '8', 0, 0};
    if (ctxlen > 255) return 0;
    dom[9] = (uint8_t)ctxlen;
    shake256_init(c);
    shake256_update(c, dom, 10);
    shake256_update(c, ctx, ctxlen);
    return 1;
}

void ed448_keypair_create(ed448_keypair *kp, const uint8_t sk[57])
{
    uint8_t h[114];
    shake256_ctx c;
    pt r;
    shake256_init(&c);
    shake256_update(&c, sk, 57);
    shake256_final(&c, h, 114);
    h[0] &= 0xfc; h[55] |= 0x80; h[56] = 0;
    sc_frombytes_wide(kp->s, h, 57);
    memcpy(kp->prefix, h + 57, 57);
    base_mul(&r, kp->s);
    encode(kp->pk, &r);
    DECLASSIFY(kp->pk, 57);
    wipe(h, sizeof h); wipe(&r, sizeof r);
}

void ed448_pubkey(uint8_t pk[57], const uint8_t sk[57])
{
    ed448_keypair kp;
    ed448_keypair_create(&kp, sk);
    memcpy(pk, kp.pk, 57);
    wipe(&kp, sizeof kp);
}

int ed448_sign_keypair(uint8_t sig[114], const uint8_t *msg, size_t mlen, const uint8_t *ctx, size_t ctxlen,
                       const ed448_keypair *kp)
{
    uint8_t h[114];
    uint64_t r[7], k[7], t[7];
    shake256_ctx c;
    pt R;
    if (!hash_init(&c, ctx, ctxlen)) return 0;
    shake256_update(&c, kp->prefix, 57);
    shake256_update(&c, msg, mlen);
    shake256_final(&c, h, 114);
    sc_frombytes_wide(r, h, 114);
    base_mul(&R, r);
    encode(sig, &R);
    DECLASSIFY(sig, 57);
    hash_init(&c, ctx, ctxlen);
    shake256_update(&c, sig, 57);
    shake256_update(&c, kp->pk, 57);
    shake256_update(&c, msg, mlen);
    shake256_final(&c, h, 114);
    sc_frombytes_wide(k, h, 114);
    sc_mul(t, k, kp->s);
    sc_add(t, t, r);
    sc_tobytes(sig + 57, t);
    DECLASSIFY(sig + 57, 57);
    wipe(h, sizeof h); wipe(r, sizeof r); wipe(t, sizeof t); wipe(&R, sizeof R);
    return 1;
}

int ed448_sign(uint8_t sig[114], const uint8_t *msg, size_t mlen, const uint8_t *ctx, size_t ctxlen, const uint8_t sk[57])
{
    ed448_keypair kp;
    int ok;
    ed448_keypair_create(&kp, sk);
    ok = ed448_sign_keypair(sig, msg, mlen, ctx, ctxlen, &kp);
    wipe(&kp, sizeof kp);
    return ok;
}

int ed448_verify(const uint8_t sig[114], const uint8_t *msg, size_t mlen, const uint8_t *ctx, size_t ctxlen,
                 const uint8_t pk[57])
{
    uint8_t h[114];
    uint64_t s[7], k[7];
    shake256_ctx c;
    pt A, A2, Q;
    if (ctxlen > 255 || !sc_frombytes_canonical(s, sig + 57) || !decode(&A, pk)) return 0;
    hash_init(&c, ctx, ctxlen);
    shake256_update(&c, sig, 57);
    shake256_update(&c, pk, 57);
    shake256_update(&c, msg, mlen);
    shake256_final(&c, h, 114);
    sc_frombytes_wide(k, h, 114);
    sc_add(s, s, s); sc_add(s, s, s);                     /* 4S mod l */
    theta(&A2, &A);
    double_mul_vartime(&Q, s, k, &A2);                    /* theta([S]B - [k]A) */
    return theta_matches(&Q, sig);
}

/* ------------------------------------------------------------------ X448 (RFC 7748, 5) */
int x448(uint8_t out[56], const uint8_t k[56], const uint8_t u[56])
{
    uint8_t kc[56], acc = 0;
    fe x1, x2, z2, x3, z3, A, B, C, D, AA, BB, DA, CB, E, t;
    uint64_t swap = 0;
    memcpy(kc, k, 56);
    kc[0] &= 252; kc[55] |= 128;
    fe_frombytes(&x1, u);                                  /* any value below 2^448, reduced by the arithmetic */
    fe_one(&x2); fe_zero(&z2); x3 = x1; fe_one(&z3);
    for (int i = 447; i >= 0; i--) {
        uint64_t bit = (uint64_t)((kc[i >> 3] >> (i & 7)) & 1);
        swap ^= bit;
        fe_cswap(&x2, &x3, (uint64_t)0 - swap); fe_cswap(&z2, &z3, (uint64_t)0 - swap);
        swap = bit;
        fe_add_nc(&A, &x2, &z2);
        fe_sub_nc(&B, &x2, &z2);
        fe_add_nc(&C, &x3, &z3);
        fe_sub_nc(&D, &x3, &z3);
        fe_sqr(&AA, &A);
        fe_sqr(&BB, &B);
        fe_mul(&DA, &D, &A);
        fe_mul(&CB, &C, &B);
        fe_sub_nc(&E, &AA, &BB);
        fe_add_nc(&t, &DA, &CB); fe_sqr(&x3, &t);
        fe_sub_nc(&t, &DA, &CB); fe_sqr(&t, &t); fe_mul(&z3, &x1, &t);
        fe_mul(&x2, &AA, &BB);
        fe_mul_small(&t, &E, 39081); fe_add_nc(&t, &t, &AA); fe_mul(&z2, &E, &t);
    }
    fe_cswap(&x2, &x3, (uint64_t)0 - swap); fe_cswap(&z2, &z3, (uint64_t)0 - swap);
    fe_inv(&t, &z2);
    fe_mul(&t, &x2, &t);
    fe_tobytes(out, &t);
    for (int i = 0; i < 56; i++) acc |= out[i];
    wipe(kc, sizeof kc); wipe(&x2, sizeof x2); wipe(&x3, sizeof x3); wipe(&z2, sizeof z2); wipe(&z3, sizeof z3);
    return (int)((barrier((uint64_t)acc) + 0xff) >> 8);
}

void x448_pubkey(uint8_t out[56], const uint8_t k[56])
{
    static const uint8_t five[56] = {5};
    x448(out, k, five);
}
