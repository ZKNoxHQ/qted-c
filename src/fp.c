#include "fp.h"
#include <string.h>

static void fp_sqrn(fp *o, const fp *a, int n)
{
    fp_sqr(o, a);
    for (int i = 1; i < n; i++) fp_sqr(o, o);
}

/* a^(2^250 - 1) and a^11, the common part of the inversion and Legendre chains */
static void fp_pow_core(fp *t250, fp *a11, const fp *a)
{
    fp a2, a9, t5, t10, t20, t40, t50, t100, t200, t;
    fp_sqr(&a2, a);
    fp_sqrn(&t, &a2, 2);  fp_mul(&a9, &t, a);
    fp_mul(a11, &a9, &a2);
    fp_sqr(&t, a11);      fp_mul(&t5, &t, &a9);          /* 2^5 - 1 */
    fp_sqrn(&t, &t5, 5);  fp_mul(&t10, &t, &t5);         /* 2^10 - 1 */
    fp_sqrn(&t, &t10, 10); fp_mul(&t20, &t, &t10);       /* 2^20 - 1 */
    fp_sqrn(&t, &t20, 20); fp_mul(&t40, &t, &t20);       /* 2^40 - 1 */
    fp_sqrn(&t, &t40, 10); fp_mul(&t50, &t, &t10);       /* 2^50 - 1 */
    fp_sqrn(&t, &t50, 50); fp_mul(&t100, &t, &t50);      /* 2^100 - 1 */
    fp_sqrn(&t, &t100, 100); fp_mul(&t200, &t, &t100);   /* 2^200 - 1 */
    fp_sqrn(&t, &t200, 50); fp_mul(t250, &t, &t50);      /* 2^250 - 1 */
}

/* ------------------------------------------------------------------ inversion
 * Bernstein-Yang divsteps ("safegcd", half-delta variant), constant time: 10 batches of 59 divsteps on
 * the low words of (f, g) = (p, a), each batch applied to (f, g) and to (d, e) as a 2x2 matrix.
 * 590 divsteps are enough for every modulus below 2^256.  Integers are five signed limbs of 62 bits.
 * Returns 0 for a = 0. */
typedef __int128 fp_i128;
typedef struct { int64_t v[5]; } fp_s62;
typedef struct { int64_t u, v, q, r; } fp_mat;
#define FP_M62 ((int64_t)(UINT64_MAX >> 2))
#define FP_PINV62 UINT64_C(0x39435e50d79435e5)           /* p^-1 mod 2^62 */
#define FP_P62_0 (-19)                                   /* p = -19 + 128 * 2^248 */
#define FP_P62_4 128
_Static_assert((-1 >> 1) == -1, "arithmetic right shift of negative values");

/* 59 divsteps on the low 64 bits; t * (f, g) = 2^62 * (f', g'); zeta = -(delta + 1/2) */
static int64_t fp_divsteps59(int64_t zeta, uint64_t f0, uint64_t g0, fp_mat *t)
{
    uint64_t u = 8, v = 0, q = 0, r = 8, f = f0, g = g0, x, y, z, mask1, mask2;
    volatile uint64_t c1, c2;
    for (int i = 3; i < 62; i++) {
        c1 = (uint64_t)(zeta >> 63);                     /* zeta < 0 */
        mask1 = c1;
        c2 = g & 1;
        mask2 = (uint64_t)0 - c2;                        /* g odd */
        x = (f ^ mask1) - mask1; y = (u ^ mask1) - mask1; z = (v ^ mask1) - mask1;
        g += x & mask2; q += y & mask2; r += z & mask2;  /* g <- g -+ f when g is odd */
        mask1 &= mask2;
        zeta = (int64_t)((uint64_t)zeta ^ mask1) - 1;    /* -zeta - 2 on a swap, zeta - 1 otherwise */
        f += g & mask1; u += q & mask1; v += r & mask1;  /* f <- old g on a swap */
        g >>= 1; u <<= 1; v <<= 1;
    }
    t->u = (int64_t)u; t->v = (int64_t)v; t->q = (int64_t)q; t->r = (int64_t)r;
    return zeta;
}

/* (d, e) <- t * (d, e) / 2^62 mod p, both kept in (-2p, p) */
static void fp_update_de(fp_s62 *d, fp_s62 *e, const fp_mat *t)
{
    const int64_t u = t->u, v = t->v, q = t->q, r = t->r;
    const int64_t sd = d->v[4] >> 63, se = e->v[4] >> 63;
    int64_t md = (u & sd) + (v & se), me = (q & sd) + (r & se);
    fp_i128 cd = (fp_i128)u * d->v[0] + (fp_i128)v * e->v[0];
    fp_i128 ce = (fp_i128)q * d->v[0] + (fp_i128)r * e->v[0];
    /* multiples of p making the low 62 bits vanish */
    md -= (int64_t)((FP_PINV62 * (uint64_t)cd + (uint64_t)md) & (uint64_t)FP_M62);
    me -= (int64_t)((FP_PINV62 * (uint64_t)ce + (uint64_t)me) & (uint64_t)FP_M62);
    cd += (fp_i128)FP_P62_0 * md; ce += (fp_i128)FP_P62_0 * me;
    cd >>= 62; ce >>= 62;
    for (int i = 1; i < 5; i++) {
        cd += (fp_i128)u * d->v[i] + (fp_i128)v * e->v[i];
        ce += (fp_i128)q * d->v[i] + (fp_i128)r * e->v[i];
        if (i == 4) { cd += (fp_i128)FP_P62_4 * md; ce += (fp_i128)FP_P62_4 * me; }
        d->v[i - 1] = (int64_t)cd & FP_M62; cd >>= 62;
        e->v[i - 1] = (int64_t)ce & FP_M62; ce >>= 62;
    }
    d->v[4] = (int64_t)cd; e->v[4] = (int64_t)ce;
}

/* (f, g) <- t * (f, g) / 2^62, exact */
static void fp_update_fg(fp_s62 *f, fp_s62 *g, const fp_mat *t)
{
    const int64_t u = t->u, v = t->v, q = t->q, r = t->r;
    fp_i128 cf = (fp_i128)u * f->v[0] + (fp_i128)v * g->v[0];
    fp_i128 cg = (fp_i128)q * f->v[0] + (fp_i128)r * g->v[0];
    cf >>= 62; cg >>= 62;
    for (int i = 1; i < 5; i++) {
        cf += (fp_i128)u * f->v[i] + (fp_i128)v * g->v[i];
        cg += (fp_i128)q * f->v[i] + (fp_i128)r * g->v[i];
        f->v[i - 1] = (int64_t)cf & FP_M62; cf >>= 62;
        g->v[i - 1] = (int64_t)cg & FP_M62; cg >>= 62;
    }
    f->v[4] = (int64_t)cf; g->v[4] = (int64_t)cg;
}

/* canonical limbs of a: tight and below p */
static void fp_canon(fp *t, const fp *a)
{
    uint64_t c;
    *t = *a;
    fp_carry(t); fp_carry(t);
    /* c = 1 iff t >= p */
    c = (t->v[0] + 19) >> 51;
    c = (t->v[1] + c) >> 51; c = (t->v[2] + c) >> 51; c = (t->v[3] + c) >> 51; c = (t->v[4] + c) >> 51;
    t->v[0] += 19 * c;
    c = t->v[0] >> 51; t->v[0] &= FP_MASK51; t->v[1] += c;
    c = t->v[1] >> 51; t->v[1] &= FP_MASK51; t->v[2] += c;
    c = t->v[2] >> 51; t->v[2] &= FP_MASK51; t->v[3] += c;
    c = t->v[3] >> 51; t->v[3] &= FP_MASK51; t->v[4] += c;
    t->v[4] &= FP_MASK51;
}

void fp_inv(fp *o, const fp *a)
{
    fp_s62 d = {{0, 0, 0, 0, 0}}, e = {{1, 0, 0, 0, 0}}, f = {{FP_P62_0, 0, 0, 0, FP_P62_4}}, g;
    fp_mat t;
    fp c;
    uint64_t w[4];
    int64_t zeta = -1, r[5], m;
    volatile int64_t cond;

    fp_canon(&c, a);
    w[0] = c.v[0] | (c.v[1] << 51);
    w[1] = (c.v[1] >> 13) | (c.v[2] << 38);
    w[2] = (c.v[2] >> 26) | (c.v[3] << 25);
    w[3] = (c.v[3] >> 39) | (c.v[4] << 12);
    g.v[0] = (int64_t)(w[0] & (uint64_t)FP_M62);
    g.v[1] = (int64_t)(((w[0] >> 62) | (w[1] << 2)) & (uint64_t)FP_M62);
    g.v[2] = (int64_t)(((w[1] >> 60) | (w[2] << 4)) & (uint64_t)FP_M62);
    g.v[3] = (int64_t)(((w[2] >> 58) | (w[3] << 6)) & (uint64_t)FP_M62);
    g.v[4] = (int64_t)(w[3] >> 56);

    for (int i = 0; i < 10; i++) {
        zeta = fp_divsteps59(zeta, (uint64_t)f.v[0], (uint64_t)g.v[0], &t);
        fp_update_de(&d, &e, &t);
        fp_update_fg(&f, &g, &t);
    }
    /* g = 0 and f = +-1 (f = +-p when a = 0): the inverse is d times the sign of f.
     * d in (-2p, p): add p when negative, negate when f < 0, carry, add p again when negative. */
    for (int i = 0; i < 5; i++) r[i] = d.v[i];
    cond = r[4] >> 63; m = cond;
    r[0] += FP_P62_0 & m; r[4] += FP_P62_4 & m;
    cond = f.v[4] >> 63; m = cond;
    for (int i = 0; i < 5; i++) r[i] = (r[i] ^ m) - m;
    for (int i = 0; i < 4; i++) { r[i + 1] += r[i] >> 62; r[i] &= FP_M62; }
    cond = r[4] >> 63; m = cond;
    r[0] += FP_P62_0 & m; r[4] += FP_P62_4 & m;
    for (int i = 0; i < 4; i++) { r[i + 1] += r[i] >> 62; r[i] &= FP_M62; }

    w[0] = (uint64_t)r[0] | ((uint64_t)r[1] << 62);
    w[1] = ((uint64_t)r[1] >> 2) | ((uint64_t)r[2] << 60);
    w[2] = ((uint64_t)r[2] >> 4) | ((uint64_t)r[3] << 58);
    w[3] = ((uint64_t)r[3] >> 6) | ((uint64_t)r[4] << 56);
    o->v[0] = w[0] & FP_MASK51;
    o->v[1] = ((w[0] >> 51) | (w[1] << 13)) & FP_MASK51;
    o->v[2] = ((w[1] >> 38) | (w[2] << 26)) & FP_MASK51;
    o->v[3] = ((w[2] >> 25) | (w[3] << 39)) & FP_MASK51;
    o->v[4] = w[3] >> 12;
}

/* a^(p-2), kept as the reference of the tests */
void fp_inv_fermat(fp *o, const fp *a)
{
    fp t250, a11, t;
    fp_pow_core(&t250, &a11, a);
    fp_sqrn(&t, &t250, 5);                               /* 2^255 - 32 */
    fp_mul(o, &t, &a11);                                 /* 2^255 - 21 = p - 2 */
}

int fp_legendre_vartime(const fp *a)
{
    /* a^((p-1)/2) = a^(2^254 - 10) = (a^(2^250 - 1))^16 * a^6 */
    fp t250, a11, t, a2, a6, one;
    fp_pow_core(&t250, &a11, a);
    fp_sqrn(&t, &t250, 4);                               /* 2^254 - 16 */
    fp_sqr(&a2, a); fp_sqr(&a6, &a2); fp_mul(&a6, &a6, &a2);
    fp_mul(&t, &t, &a6);
    fp_set_u64(&one, 1);
    return fp_eq(&t, &one);
}

void fp_tobytes(uint8_t out[32], const fp *a)
{
    fp t;
    uint64_t w[4];
    fp_canon(&t, a);
    w[0] = t.v[0] | (t.v[1] << 51);
    w[1] = (t.v[1] >> 13) | (t.v[2] << 38);
    w[2] = (t.v[2] >> 26) | (t.v[3] << 25);
    w[3] = (t.v[3] >> 39) | (t.v[4] << 12);
    for (int i = 0; i < 4; i++) {
        uint64_t be = __builtin_bswap64(w[3 - i]);
        memcpy(out + 8 * i, &be, 8);
    }
}

int fp_frombytes(fp *o, const uint8_t in[32])
{
    uint64_t w[4];
    uint8_t chk[32];
    for (int i = 0; i < 4; i++) {
        uint64_t be;
        memcpy(&be, in + 8 * i, 8);
        w[3 - i] = __builtin_bswap64(be);
    }
    o->v[0] = w[0] & FP_MASK51;
    o->v[1] = ((w[0] >> 51) | (w[1] << 13)) & FP_MASK51;
    o->v[2] = ((w[1] >> 38) | (w[2] << 26)) & FP_MASK51;
    o->v[3] = ((w[2] >> 25) | (w[3] << 39)) & FP_MASK51;
    o->v[4] = (w[3] >> 12) & FP_MASK51;                  /* bit 255 dropped, caught by the comparison below */
    fp_tobytes(chk, o);
    return memcmp(chk, in, 32) == 0;
}

int fp_iszero(const fp *a)
{
    uint8_t b[32];
    uint8_t acc = 0;
    fp_tobytes(b, a);
    for (int i = 0; i < 32; i++) acc |= b[i];
    return (int)(1 & ((uint32_t)(acc - 1) >> 8));
}

int fp_eq(const fp *a, const fp *b)
{
    fp d;
    fp_sub(&d, a, b);
    return fp_iszero(&d);
}
