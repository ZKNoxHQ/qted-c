/* Arithmetic in F_p, p = 2^255 - 19.  Five 51-bit limbs, 128-bit products, constant time.
 *
 * Limb bounds
 *   tight  limbs < 2^51 + 2^22   output of every function whose name does not end in _nc
 *   loose  limbs < 2^55          accepted by fp_mul, fp_sqr and by the F_p2 multiplication
 * The _nc ("no carry") functions add or subtract limb-wise and leave the result unreduced; the
 * formulas that use them state the bounds they rely on. */
#ifndef QTED_FP_H
#define QTED_FP_H
#include <stdint.h>

typedef unsigned __int128 fp_u128;
typedef struct { uint64_t v[5]; } fp;

#define FP_MASK51 ((UINT64_C(1) << 51) - 1)
#define FP_4P0 UINT64_C(0x1fffffffffffb4) /* limbs of 4p */
#define FP_4P1 UINT64_C(0x1ffffffffffffc)

static inline void fp_carry(fp *o)
{
    uint64_t c;
    c = o->v[0] >> 51; o->v[0] &= FP_MASK51; o->v[1] += c;
    c = o->v[1] >> 51; o->v[1] &= FP_MASK51; o->v[2] += c;
    c = o->v[2] >> 51; o->v[2] &= FP_MASK51; o->v[3] += c;
    c = o->v[3] >> 51; o->v[3] &= FP_MASK51; o->v[4] += c;
    c = o->v[4] >> 51; o->v[4] &= FP_MASK51; o->v[0] += 19 * c;
}

static inline void fp_add_nc(fp *o, const fp *a, const fp *b)
{
    o->v[0] = a->v[0] + b->v[0]; o->v[1] = a->v[1] + b->v[1]; o->v[2] = a->v[2] + b->v[2];
    o->v[3] = a->v[3] + b->v[3]; o->v[4] = a->v[4] + b->v[4];
}

/* o = a - b + 4p.  Requires limbs of b < 2^53 - 76; the limbs of o are below those of a plus 2^53. */
static inline void fp_sub_nc(fp *o, const fp *a, const fp *b)
{
    o->v[0] = a->v[0] + FP_4P0 - b->v[0]; o->v[1] = a->v[1] + FP_4P1 - b->v[1]; o->v[2] = a->v[2] + FP_4P1 - b->v[2];
    o->v[3] = a->v[3] + FP_4P1 - b->v[3]; o->v[4] = a->v[4] + FP_4P1 - b->v[4];
}

static inline void fp_add(fp *o, const fp *a, const fp *b) { fp_add_nc(o, a, b); fp_carry(o); }
static inline void fp_sub(fp *o, const fp *a, const fp *b) { fp_sub_nc(o, a, b); fp_carry(o); }
static inline void fp_dbl(fp *o, const fp *a) { fp_add_nc(o, a, a); fp_carry(o); }
static inline void fp_neg(fp *o, const fp *a)
{
    o->v[0] = FP_4P0 - a->v[0]; o->v[1] = FP_4P1 - a->v[1]; o->v[2] = FP_4P1 - a->v[2];
    o->v[3] = FP_4P1 - a->v[3]; o->v[4] = FP_4P1 - a->v[4];
    fp_carry(o);
}

static inline void fp_set_u64(fp *o, uint64_t x)
{
    o->v[0] = x & FP_MASK51; o->v[1] = x >> 51; o->v[2] = o->v[3] = o->v[4] = 0;
}

/* o = a if flag = 1, unchanged if flag = 0 */
static inline void fp_cmov(fp *o, const fp *a, uint64_t flag)
{
    uint64_t m = (uint64_t)0 - flag;
    o->v[0] ^= m & (o->v[0] ^ a->v[0]); o->v[1] ^= m & (o->v[1] ^ a->v[1]); o->v[2] ^= m & (o->v[2] ^ a->v[2]);
    o->v[3] ^= m & (o->v[3] ^ a->v[3]); o->v[4] ^= m & (o->v[4] ^ a->v[4]);
}

/* The five columns of a product, folded modulo 2^255 - 19 and not carried:
 * t[i] = sum_{j+k=i} a_j b_k + 19 sum_{j+k=i+5} a_j b_k.  Bilinear with non-negative coefficients. */
#define FP_COLUMNS(t, a, b) do { \
    uint64_t a0_ = (a)[0], a1_ = (a)[1], a2_ = (a)[2], a3_ = (a)[3], a4_ = (a)[4]; \
    uint64_t b0_ = (b)[0], b1_ = (b)[1], b2_ = (b)[2], b3_ = (b)[3], b4_ = (b)[4]; \
    uint64_t b1x_ = 19 * b1_, b2x_ = 19 * b2_, b3x_ = 19 * b3_, b4x_ = 19 * b4_; \
    (t)[0] = (fp_u128)a0_ * b0_ + (fp_u128)a1_ * b4x_ + (fp_u128)a2_ * b3x_ + (fp_u128)a3_ * b2x_ + (fp_u128)a4_ * b1x_; \
    (t)[1] = (fp_u128)a0_ * b1_ + (fp_u128)a1_ * b0_ + (fp_u128)a2_ * b4x_ + (fp_u128)a3_ * b3x_ + (fp_u128)a4_ * b2x_; \
    (t)[2] = (fp_u128)a0_ * b2_ + (fp_u128)a1_ * b1_ + (fp_u128)a2_ * b0_ + (fp_u128)a3_ * b4x_ + (fp_u128)a4_ * b3x_; \
    (t)[3] = (fp_u128)a0_ * b3_ + (fp_u128)a1_ * b2_ + (fp_u128)a2_ * b1_ + (fp_u128)a3_ * b0_ + (fp_u128)a4_ * b4x_; \
    (t)[4] = (fp_u128)a0_ * b4_ + (fp_u128)a1_ * b3_ + (fp_u128)a2_ * b2_ + (fp_u128)a3_ * b1_ + (fp_u128)a4_ * b0_; \
} while (0)

/* Carries five columns (each below 2^125) into a tight element. */
static inline void fp_from_columns(fp *o, fp_u128 t0, fp_u128 t1, fp_u128 t2, fp_u128 t3, fp_u128 t4)
{
    uint64_t r0, r1, r2, r3, r4;
    fp_u128 c;
    t1 += t0 >> 51; r0 = (uint64_t)t0 & FP_MASK51;
    t2 += t1 >> 51; r1 = (uint64_t)t1 & FP_MASK51;
    t3 += t2 >> 51; r2 = (uint64_t)t2 & FP_MASK51;
    t4 += t3 >> 51; r3 = (uint64_t)t3 & FP_MASK51;
    r4 = (uint64_t)t4 & FP_MASK51;
    c = (t4 >> 51) * 19 + r0;
    o->v[0] = (uint64_t)c & FP_MASK51;
    o->v[1] = r1 + (uint64_t)(c >> 51);
    o->v[2] = r2; o->v[3] = r3; o->v[4] = r4;
}

static inline void fp_mul(fp *o, const fp *a, const fp *b)
{
    fp_u128 t[5];
    FP_COLUMNS(t, a->v, b->v);
    fp_from_columns(o, t[0], t[1], t[2], t[3], t[4]);
}

static inline void fp_sqr(fp *o, const fp *a)
{
    uint64_t a0 = a->v[0], a1 = a->v[1], a2 = a->v[2], a3 = a->v[3], a4 = a->v[4];
    uint64_t d0 = 2 * a0, d1 = 2 * a1, d2 = 2 * a2, a3x = 19 * a3, a4x = 19 * a4;
    fp_u128 t0 = (fp_u128)a0 * a0 + (fp_u128)d1 * a4x + (fp_u128)d2 * a3x;
    fp_u128 t1 = (fp_u128)d0 * a1 + (fp_u128)d2 * a4x + (fp_u128)a3 * a3x;
    fp_u128 t2 = (fp_u128)d0 * a2 + (fp_u128)a1 * a1 + (fp_u128)(2 * a3) * a4x;
    fp_u128 t3 = (fp_u128)d0 * a3 + (fp_u128)d1 * a2 + (fp_u128)a4 * a4x;
    fp_u128 t4 = (fp_u128)d0 * a4 + (fp_u128)d1 * a3 + (fp_u128)a2 * a2;
    fp_from_columns(o, t0, t1, t2, t3, t4);
}

void fp_inv(fp *o, const fp *a);                 /* constant time (safegcd); 0 for 0 */
void fp_inv_fermat(fp *o, const fp *a);          /* a^(p-2), reference of the tests */
void fp_tobytes(uint8_t out[32], const fp *a);   /* canonical, big endian */
int  fp_frombytes(fp *o, const uint8_t in[32]);  /* big endian; returns 0 if the encoding is not canonical (>= p) */
int  fp_iszero(const fp *a);                     /* 1 if a = 0 mod p */
int  fp_eq(const fp *a, const fp *b);
int  fp_legendre_vartime(const fp *a);           /* 1 if a is a non-zero square, 0 otherwise (public inputs only) */
#endif
