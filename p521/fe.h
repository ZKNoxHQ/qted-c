/* Field of P-521: integers modulo p = 2^521 - 1, nine limbs of 58 bits (the top one of 57), little endian.
 *
 * Bounds are counted in units.  A value of u units has limbs below u (2^58 + 2^14) and a top limb below
 * u (2^57 + 2^14).  Products and squares return 1 unit.  Additions and subtractions do not carry:
 *   fe_add_nc   units add up
 *   FE_SUB(k)   o = a + 2^k p - b, needs b <= 2^k - 1 units (b = 1 unit for k = 1), gives a + 2^k units
 * fe_mul needs units(a) * units(b) <= 240 and units below 16; fe_sqr needs units(a) <= 15. */
#ifndef P521_FE_H
#define P521_FE_H
#include <stdint.h>

typedef unsigned __int128 fe_u128;
typedef struct { uint64_t v[9]; } fe;
#define FE_M58 ((UINT64_C(1) << 58) - 1)
#define FE_M57 ((UINT64_C(1) << 57) - 1)
#define FE_INLINE static inline __attribute__((always_inline))

FE_INLINE void fe_add_nc(fe *o, const fe *a, const fe *b)
{
    for (int i = 0; i < 9; i++) o->v[i] = a->v[i] + b->v[i];
}
/* o = a + 2^k p - b */
#define FE_SUB(o, a, b, k)                                                                   \
    do {                                                                                     \
        for (int fe_i = 0; fe_i < 8; fe_i++) (o)->v[fe_i] = (a)->v[fe_i] + (FE_M58 << (k)) - (b)->v[fe_i]; \
        (o)->v[8] = (a)->v[8] + (FE_M57 << (k)) - (b)->v[8];                                 \
    } while (0)
/* o = c a for a small constant c */
FE_INLINE void fe_mul_small(fe *o, const fe *a, uint64_t c)
{
    for (int i = 0; i < 9; i++) o->v[i] = a->v[i] * c;
}
/* back to 1 unit, limbs of the input below 2^63 */
FE_INLINE void fe_carry(fe *o)
{
    uint64_t c;
    for (int i = 0; i < 8; i++) { c = o->v[i] >> 58; o->v[i] &= FE_M58; o->v[i + 1] += c; }
    c = o->v[8] >> 57; o->v[8] &= FE_M57; o->v[0] += c;
}
/* o = x when flag is 1 */
FE_INLINE void fe_cmov(fe *o, const fe *x, uint64_t flag)
{
    uint64_t m = (uint64_t)0 - flag;
    for (int i = 0; i < 9; i++) o->v[i] ^= m & (o->v[i] ^ x->v[i]);
}
/* o = 2 p - o when flag is 1 (o of 1 unit, result 2 units) */
FE_INLINE void fe_cneg_nc(fe *o, uint64_t flag)
{
    uint64_t m = (uint64_t)0 - flag;
    for (int i = 0; i < 8; i++) o->v[i] ^= m & (o->v[i] ^ ((FE_M58 << 1) - o->v[i]));
    o->v[8] ^= m & (o->v[8] ^ ((FE_M57 << 1) - o->v[8]));
}

/* nine columns to nine limbs: 2^522 = 2, the carry out of bit 521 goes back to limb 0 */
FE_INLINE void fe_from_columns(fe *o, fe_u128 t0, fe_u128 t1, fe_u128 t2, fe_u128 t3, fe_u128 t4, fe_u128 t5,
                               fe_u128 t6, fe_u128 t7, fe_u128 t8)
{
    uint64_t r0, r1;
    fe_u128 s;
    t1 += t0 >> 58; r0 = (uint64_t)t0 & FE_M58;
    t2 += t1 >> 58; r1 = (uint64_t)t1 & FE_M58;
    t3 += t2 >> 58; o->v[2] = (uint64_t)t2 & FE_M58;
    t4 += t3 >> 58; o->v[3] = (uint64_t)t3 & FE_M58;
    t5 += t4 >> 58; o->v[4] = (uint64_t)t4 & FE_M58;
    t6 += t5 >> 58; o->v[5] = (uint64_t)t5 & FE_M58;
    t7 += t6 >> 58; o->v[6] = (uint64_t)t6 & FE_M58;
    t8 += t7 >> 58; o->v[7] = (uint64_t)t7 & FE_M58;
    o->v[8] = (uint64_t)t8 & FE_M57;
    s = (t8 >> 57) + r0;
    o->v[0] = (uint64_t)s & FE_M58;
    o->v[1] = r1 + (uint64_t)(s >> 58);
}

#if !defined(P521_MUL_SCHOOLBOOK)
/* Granger and Scott, "Faster ECC over F_{2^521-1}": a_i b_j + a_j b_i = a_i b_i + a_j b_j - (a_i - a_j)(b_i - b_j).
 * With d_i = a_i b_i and D_k = d_0 + ... + d_k, column k is
 *   2 D_8 - D_k - sum_{i<j, i+j=k} (a_i - a_j)(b_i - b_j) - 2 sum_{i<j, i+j=k+9} (a_i - a_j)(b_i - b_j):
 * 45 products instead of 81.  The sums wrap modulo 2^128, the columns themselves are below 2^128. */
#define FE_M(i, j) ((fe_u128)((__int128)(int64_t)(a->v[i] - a->v[j]) * (int64_t)(b->v[i] - b->v[j])))
#define FE_M2(i, j) ((fe_u128)((__int128)(int64_t)(2 * (a->v[i] - a->v[j])) * (int64_t)(b->v[i] - b->v[j])))
FE_INLINE void fe_mul(fe *o, const fe *a, const fe *b)
{
    fe_u128 D0, D1, D2, D3, D4, D5, D6, D7, D8, t0, t1, t2, t3, t4, t5, t6, t7, t8, top;
    D0 = (fe_u128)a->v[0] * b->v[0];
    D1 = D0 + (fe_u128)a->v[1] * b->v[1];
    D2 = D1 + (fe_u128)a->v[2] * b->v[2];
    D3 = D2 + (fe_u128)a->v[3] * b->v[3];
    D4 = D3 + (fe_u128)a->v[4] * b->v[4];
    D5 = D4 + (fe_u128)a->v[5] * b->v[5];
    D6 = D5 + (fe_u128)a->v[6] * b->v[6];
    D7 = D6 + (fe_u128)a->v[7] * b->v[7];
    D8 = D7 + (fe_u128)a->v[8] * b->v[8];
    top = 2 * D8;
    t0 = top - D0 - FE_M2(1, 8) - FE_M2(2, 7) - FE_M2(3, 6) - FE_M2(4, 5);
    t1 = top - D1 - FE_M(0, 1) - FE_M2(2, 8) - FE_M2(3, 7) - FE_M2(4, 6);
    t2 = top - D2 - FE_M(0, 2) - FE_M2(3, 8) - FE_M2(4, 7) - FE_M2(5, 6);
    t3 = top - D3 - FE_M(0, 3) - FE_M(1, 2) - FE_M2(4, 8) - FE_M2(5, 7);
    t4 = top - D4 - FE_M(0, 4) - FE_M(1, 3) - FE_M2(5, 8) - FE_M2(6, 7);
    t5 = top - D5 - FE_M(0, 5) - FE_M(1, 4) - FE_M(2, 3) - FE_M2(6, 8);
    t6 = top - D6 - FE_M(0, 6) - FE_M(1, 5) - FE_M(2, 4) - FE_M2(7, 8);
    t7 = top - D7 - FE_M(0, 7) - FE_M(1, 6) - FE_M(2, 5) - FE_M(3, 4);
    t8 = top - D8 - FE_M(0, 8) - FE_M(1, 7) - FE_M(2, 6) - FE_M(3, 5);
    fe_from_columns(o, t0, t1, t2, t3, t4, t5, t6, t7, t8);
}
#else
FE_INLINE void fe_mul(fe *o, const fe *a, const fe *b)
{
    uint64_t c1 = 2 * b->v[1], c2 = 2 * b->v[2], c3 = 2 * b->v[3], c4 = 2 * b->v[4], c5 = 2 * b->v[5], c6 = 2 * b->v[6], c7 = 2 * b->v[7], c8 = 2 * b->v[8];
    fe_u128 t0, t1, t2, t3, t4, t5, t6, t7, t8;
    t0 = (fe_u128)a->v[0] * b->v[0] + (fe_u128)a->v[1] * c8 + (fe_u128)a->v[2] * c7 + (fe_u128)a->v[3] * c6 + (fe_u128)a->v[4] * c5 + (fe_u128)a->v[5] * c4 + (fe_u128)a->v[6] * c3 + (fe_u128)a->v[7] * c2 + (fe_u128)a->v[8] * c1;
    t1 = (fe_u128)a->v[0] * b->v[1] + (fe_u128)a->v[1] * b->v[0] + (fe_u128)a->v[2] * c8 + (fe_u128)a->v[3] * c7 + (fe_u128)a->v[4] * c6 + (fe_u128)a->v[5] * c5 + (fe_u128)a->v[6] * c4 + (fe_u128)a->v[7] * c3 + (fe_u128)a->v[8] * c2;
    t2 = (fe_u128)a->v[0] * b->v[2] + (fe_u128)a->v[1] * b->v[1] + (fe_u128)a->v[2] * b->v[0] + (fe_u128)a->v[3] * c8 + (fe_u128)a->v[4] * c7 + (fe_u128)a->v[5] * c6 + (fe_u128)a->v[6] * c5 + (fe_u128)a->v[7] * c4 + (fe_u128)a->v[8] * c3;
    t3 = (fe_u128)a->v[0] * b->v[3] + (fe_u128)a->v[1] * b->v[2] + (fe_u128)a->v[2] * b->v[1] + (fe_u128)a->v[3] * b->v[0] + (fe_u128)a->v[4] * c8 + (fe_u128)a->v[5] * c7 + (fe_u128)a->v[6] * c6 + (fe_u128)a->v[7] * c5 + (fe_u128)a->v[8] * c4;
    t4 = (fe_u128)a->v[0] * b->v[4] + (fe_u128)a->v[1] * b->v[3] + (fe_u128)a->v[2] * b->v[2] + (fe_u128)a->v[3] * b->v[1] + (fe_u128)a->v[4] * b->v[0] + (fe_u128)a->v[5] * c8 + (fe_u128)a->v[6] * c7 + (fe_u128)a->v[7] * c6 + (fe_u128)a->v[8] * c5;
    t5 = (fe_u128)a->v[0] * b->v[5] + (fe_u128)a->v[1] * b->v[4] + (fe_u128)a->v[2] * b->v[3] + (fe_u128)a->v[3] * b->v[2] + (fe_u128)a->v[4] * b->v[1] + (fe_u128)a->v[5] * b->v[0] + (fe_u128)a->v[6] * c8 + (fe_u128)a->v[7] * c7 + (fe_u128)a->v[8] * c6;
    t6 = (fe_u128)a->v[0] * b->v[6] + (fe_u128)a->v[1] * b->v[5] + (fe_u128)a->v[2] * b->v[4] + (fe_u128)a->v[3] * b->v[3] + (fe_u128)a->v[4] * b->v[2] + (fe_u128)a->v[5] * b->v[1] + (fe_u128)a->v[6] * b->v[0] + (fe_u128)a->v[7] * c8 + (fe_u128)a->v[8] * c7;
    t7 = (fe_u128)a->v[0] * b->v[7] + (fe_u128)a->v[1] * b->v[6] + (fe_u128)a->v[2] * b->v[5] + (fe_u128)a->v[3] * b->v[4] + (fe_u128)a->v[4] * b->v[3] + (fe_u128)a->v[5] * b->v[2] + (fe_u128)a->v[6] * b->v[1] + (fe_u128)a->v[7] * b->v[0] + (fe_u128)a->v[8] * c8;
    t8 = (fe_u128)a->v[0] * b->v[8] + (fe_u128)a->v[1] * b->v[7] + (fe_u128)a->v[2] * b->v[6] + (fe_u128)a->v[3] * b->v[5] + (fe_u128)a->v[4] * b->v[4] + (fe_u128)a->v[5] * b->v[3] + (fe_u128)a->v[6] * b->v[2] + (fe_u128)a->v[7] * b->v[1] + (fe_u128)a->v[8] * b->v[0];
    fe_from_columns(o, t0, t1, t2, t3, t4, t5, t6, t7, t8);
}
#endif

FE_INLINE void fe_sqr(fe *o, const fe *a)
{
    uint64_t d1 = 2 * a->v[1], d2 = 2 * a->v[2], d3 = 2 * a->v[3], d4 = 2 * a->v[4], d5 = 2 * a->v[5], d6 = 2 * a->v[6], d7 = 2 * a->v[7], d8 = 2 * a->v[8];
    uint64_t q5 = 4 * a->v[5], q6 = 4 * a->v[6], q7 = 4 * a->v[7], q8 = 4 * a->v[8];
    fe_u128 t0, t1, t2, t3, t4, t5, t6, t7, t8;
    t0 = (fe_u128)a->v[0] * a->v[0] + (fe_u128)a->v[1] * q8 + (fe_u128)a->v[2] * q7 + (fe_u128)a->v[3] * q6 + (fe_u128)a->v[4] * q5;
    t1 = (fe_u128)a->v[0] * d1 + (fe_u128)a->v[2] * q8 + (fe_u128)a->v[3] * q7 + (fe_u128)a->v[4] * q6 + (fe_u128)a->v[5] * d5;
    t2 = (fe_u128)a->v[0] * d2 + (fe_u128)a->v[1] * a->v[1] + (fe_u128)a->v[3] * q8 + (fe_u128)a->v[4] * q7 + (fe_u128)a->v[5] * q6;
    t3 = (fe_u128)a->v[0] * d3 + (fe_u128)a->v[1] * d2 + (fe_u128)a->v[4] * q8 + (fe_u128)a->v[5] * q7 + (fe_u128)a->v[6] * d6;
    t4 = (fe_u128)a->v[0] * d4 + (fe_u128)a->v[1] * d3 + (fe_u128)a->v[2] * a->v[2] + (fe_u128)a->v[5] * q8 + (fe_u128)a->v[6] * q7;
    t5 = (fe_u128)a->v[0] * d5 + (fe_u128)a->v[1] * d4 + (fe_u128)a->v[2] * d3 + (fe_u128)a->v[6] * q8 + (fe_u128)a->v[7] * d7;
    t6 = (fe_u128)a->v[0] * d6 + (fe_u128)a->v[1] * d5 + (fe_u128)a->v[2] * d4 + (fe_u128)a->v[3] * a->v[3] + (fe_u128)a->v[7] * q8;
    t7 = (fe_u128)a->v[0] * d7 + (fe_u128)a->v[1] * d6 + (fe_u128)a->v[2] * d5 + (fe_u128)a->v[3] * d4 + (fe_u128)a->v[8] * d8;
    t8 = (fe_u128)a->v[0] * d8 + (fe_u128)a->v[1] * d7 + (fe_u128)a->v[2] * d6 + (fe_u128)a->v[3] * d5 + (fe_u128)a->v[4] * a->v[4];
    fe_from_columns(o, t0, t1, t2, t3, t4, t5, t6, t7, t8);
}

void p521_fe_canon(fe *o, const fe *a);                      /* canonical limbs: 1 unit and below p */
void p521_fe_tobytes(uint8_t out[66], const fe *a);          /* big endian */
int  p521_fe_frombytes(fe *o, const uint8_t in[66]);         /* 0 if the value is not below p */
void p521_fe_towords(uint64_t w[9], const fe *a);            /* canonical value, 64-bit words */
void p521_fe_fromwords(fe *o, const uint64_t w[9]);          /* value below 2^521 */
uint64_t p521_fe_iszero(const fe *a);                        /* 1 or 0, constant time */
void p521_fe_inv(fe *o, const fe *a);                        /* constant time (divsteps); 0 for 0 */
void p521_fe_inv_fermat(fe *o, const fe *a);                 /* a^(p-2), reference of the tests */
#endif
