/* Field of Ed448 and X448: p = 2^448 - 2^224 - 1 = phi^2 - phi - 1 with phi = 2^224.
 *
 * Eight limbs of 56 bits, the representation of libdecaf (M. Hamburg, MIT licence).  The multiplication
 * keeps its Karatsuba identity on the halves, a b = (a0 b0 + a1 b1) + ((a0 + a1)(b0 + b1) - a0 b0) phi
 * mod p, but computes the three 4x4 products as independent 128-bit columns and carries in two parallel
 * chains, in plain C: libdecaf's x86-64 code issues every product as a volatile asm block, which the
 * compiler cannot schedule (68 cycles against 48 here on the machine of the README).
 *
 * Bounds: a "unit" U is 2^56 + 2^15, the largest limb of a product.  fe_mul and fe_sqr accept limbs
 * below 2^60.  Additions do not carry; a subtraction adds 4p, whose limbs are 2^58 - 4 (2^58 - 8 for limb
 * 4), so the subtrahend must have limbs below 2^58 - 8. */
#ifndef ED448_F448_H
#define ED448_F448_H
#include <stdint.h>
#include <string.h>

#define F448_INLINE static inline __attribute__((always_inline))
typedef unsigned __int128 f448_u128;
typedef struct { uint64_t v[8]; } fe;

#define F448_M56 ((uint64_t)0x00ffffffffffffffULL)
#define F448_4P  ((uint64_t)0x03fffffffffffffcULL)
#define F448_4P4 ((uint64_t)0x03fffffffffffff8ULL)

F448_INLINE void fe_zero(fe *o) { memset(o, 0, sizeof *o); }
F448_INLINE void fe_one(fe *o) { memset(o, 0, sizeof *o); o->v[0] = 1; }
F448_INLINE void fe_add_nc(fe *o, const fe *a, const fe *b) { for (int i = 0; i < 8; i++) o->v[i] = a->v[i] + b->v[i]; }
F448_INLINE void fe_sub_nc(fe *o, const fe *a, const fe *b)
{
    for (int i = 0; i < 8; i++) o->v[i] = a->v[i] + (i == 4 ? F448_4P4 : F448_4P) - b->v[i];
}
F448_INLINE void fe_neg_nc(fe *o, const fe *a) { for (int i = 0; i < 8; i++) o->v[i] = (i == 4 ? F448_4P4 : F448_4P) - a->v[i]; }

/* limbs below 2^64 -> limbs below 2^56, limbs 0 and 4 below 2^56 + 2^9 */
F448_INLINE void fe_carry(fe *o, const fe *a)
{
    uint64_t r[8], t;
    for (int i = 0; i < 8; i++) r[i] = a->v[i];
    for (int i = 0; i < 7; i++) { r[i + 1] += r[i] >> 56; r[i] &= F448_M56; }
    t = r[7] >> 56; r[7] &= F448_M56;
    r[0] += t; r[4] += t;
    for (int i = 0; i < 8; i++) o->v[i] = r[i];
}

/* The two chains of the reduction: columns c0..c3 (weight phi^0) and c4..c7 (weight phi), carried in
 * parallel; the carry out of c3 goes to c4, the carry out of c7 (weight phi^2 = phi + 1) to c0 and c4.
 * Output limbs below 2^56 except limbs 1 and 5, below U. */
#define F448_REDUCE(o, c0, c1, c2, c3, c4, c5, c6, c7)                                             \
    do {                                                                                          \
        f448_u128 t3_, t7_, z0_, z4_;                                                             \
        c1 += c0 >> 56; c5 += c4 >> 56;                                                           \
        c2 += c1 >> 56; c6 += c5 >> 56;                                                           \
        c3 += c2 >> 56; c7 += c6 >> 56;                                                           \
        t3_ = c3 >> 56; t7_ = c7 >> 56;                                                           \
        z0_ = ((uint64_t)c0 & F448_M56) + t7_;                                                    \
        z4_ = ((uint64_t)c4 & F448_M56) + t3_ + t7_;                                              \
        (o)->v[0] = (uint64_t)z0_ & F448_M56; (o)->v[1] = ((uint64_t)c1 & F448_M56) + (uint64_t)(z0_ >> 56); \
        (o)->v[2] = (uint64_t)c2 & F448_M56; (o)->v[3] = (uint64_t)c3 & F448_M56;                 \
        (o)->v[4] = (uint64_t)z4_ & F448_M56; (o)->v[5] = ((uint64_t)c5 & F448_M56) + (uint64_t)(z4_ >> 56); \
        (o)->v[6] = (uint64_t)c6 & F448_M56; (o)->v[7] = (uint64_t)c7 & F448_M56;                 \
    } while (0)

#define F448_MUL(a, b) ((f448_u128)(a) * (b))

/* 48 products: L = a0 b0, H = a1 b1, M = (a0 + a1)(b0 + b1) on 4 limbs each, then
 * c_k = L_k + H_k + M_{k+4} - L_{k+4} and c_{k+4} = M_k - L_k + H_{k+4} + M_{k+4} (k < 4, columns 7 are 0).
 * Inputs below 2^60: M columns below 2^124, every sum below 2^126, no subtraction goes negative. */
F448_INLINE void fe_mul(fe *o, const fe *a, const fe *b)
{
    const uint64_t *x = a->v, *y = b->v;
    const uint64_t s0 = x[0] + x[4], s1 = x[1] + x[5], s2 = x[2] + x[6], s3 = x[3] + x[7];
    const uint64_t t0 = y[0] + y[4], t1 = y[1] + y[5], t2 = y[2] + y[6], t3 = y[3] + y[7];
    f448_u128 l0, l1, l2, l3, l4, l5, l6, h0, h1, h2, h3, h4, h5, h6, m0, m1, m2, m3, m4, m5, m6;
    f448_u128 c0, c1, c2, c3, c4, c5, c6, c7;
    l0 = F448_MUL(x[0], y[0]);
    l1 = F448_MUL(x[0], y[1]) + F448_MUL(x[1], y[0]);
    l2 = F448_MUL(x[0], y[2]) + F448_MUL(x[1], y[1]) + F448_MUL(x[2], y[0]);
    l3 = F448_MUL(x[0], y[3]) + F448_MUL(x[1], y[2]) + F448_MUL(x[2], y[1]) + F448_MUL(x[3], y[0]);
    l4 = F448_MUL(x[1], y[3]) + F448_MUL(x[2], y[2]) + F448_MUL(x[3], y[1]);
    l5 = F448_MUL(x[2], y[3]) + F448_MUL(x[3], y[2]);
    l6 = F448_MUL(x[3], y[3]);
    h0 = F448_MUL(x[4], y[4]);
    h1 = F448_MUL(x[4], y[5]) + F448_MUL(x[5], y[4]);
    h2 = F448_MUL(x[4], y[6]) + F448_MUL(x[5], y[5]) + F448_MUL(x[6], y[4]);
    h3 = F448_MUL(x[4], y[7]) + F448_MUL(x[5], y[6]) + F448_MUL(x[6], y[5]) + F448_MUL(x[7], y[4]);
    h4 = F448_MUL(x[5], y[7]) + F448_MUL(x[6], y[6]) + F448_MUL(x[7], y[5]);
    h5 = F448_MUL(x[6], y[7]) + F448_MUL(x[7], y[6]);
    h6 = F448_MUL(x[7], y[7]);
    m0 = F448_MUL(s0, t0);
    m1 = F448_MUL(s0, t1) + F448_MUL(s1, t0);
    m2 = F448_MUL(s0, t2) + F448_MUL(s1, t1) + F448_MUL(s2, t0);
    m3 = F448_MUL(s0, t3) + F448_MUL(s1, t2) + F448_MUL(s2, t1) + F448_MUL(s3, t0);
    m4 = F448_MUL(s1, t3) + F448_MUL(s2, t2) + F448_MUL(s3, t1);
    m5 = F448_MUL(s2, t3) + F448_MUL(s3, t2);
    m6 = F448_MUL(s3, t3);
    c0 = l0 + h0 + m4 - l4; c1 = l1 + h1 + m5 - l5; c2 = l2 + h2 + m6 - l6; c3 = l3 + h3;
    c4 = m0 - l0 + h4 + m4; c5 = m1 - l1 + h5 + m5; c6 = m2 - l2 + h6 + m6; c7 = m3 - l3;
    F448_REDUCE(o, c0, c1, c2, c3, c4, c5, c6, c7);
}

/* 30 products, same identity; inputs below 2^60 */
F448_INLINE void fe_sqr(fe *o, const fe *a)
{
    const uint64_t *x = a->v;
    const uint64_t s0 = x[0] + x[4], s1 = x[1] + x[5], s2 = x[2] + x[6], s3 = x[3] + x[7];
    const uint64_t dx0 = 2 * x[0], dx1 = 2 * x[1], dx2 = 2 * x[2], dx4 = 2 * x[4], dx5 = 2 * x[5], dx6 = 2 * x[6];
    const uint64_t ds0 = 2 * s0, ds1 = 2 * s1, ds2 = 2 * s2;
    f448_u128 l0, l1, l2, l3, l4, l5, l6, h0, h1, h2, h3, h4, h5, h6, m0, m1, m2, m3, m4, m5, m6;
    f448_u128 c0, c1, c2, c3, c4, c5, c6, c7;
    l0 = F448_MUL(x[0], x[0]); l1 = F448_MUL(dx0, x[1]); l2 = F448_MUL(dx0, x[2]) + F448_MUL(x[1], x[1]);
    l3 = F448_MUL(dx0, x[3]) + F448_MUL(dx1, x[2]); l4 = F448_MUL(dx1, x[3]) + F448_MUL(x[2], x[2]);
    l5 = F448_MUL(dx2, x[3]); l6 = F448_MUL(x[3], x[3]);
    h0 = F448_MUL(x[4], x[4]); h1 = F448_MUL(dx4, x[5]); h2 = F448_MUL(dx4, x[6]) + F448_MUL(x[5], x[5]);
    h3 = F448_MUL(dx4, x[7]) + F448_MUL(dx5, x[6]); h4 = F448_MUL(dx5, x[7]) + F448_MUL(x[6], x[6]);
    h5 = F448_MUL(dx6, x[7]); h6 = F448_MUL(x[7], x[7]);
    m0 = F448_MUL(s0, s0); m1 = F448_MUL(ds0, s1); m2 = F448_MUL(ds0, s2) + F448_MUL(s1, s1);
    m3 = F448_MUL(ds0, s3) + F448_MUL(ds1, s2); m4 = F448_MUL(ds1, s3) + F448_MUL(s2, s2);
    m5 = F448_MUL(ds2, s3); m6 = F448_MUL(s3, s3);
    c0 = l0 + h0 + m4 - l4; c1 = l1 + h1 + m5 - l5; c2 = l2 + h2 + m6 - l6; c3 = l3 + h3;
    c4 = m0 - l0 + h4 + m4; c5 = m1 - l1 + h5 + m5; c6 = m2 - l2 + h6 + m6; c7 = m3 - l3;
    F448_REDUCE(o, c0, c1, c2, c3, c4, c5, c6, c7);
}

/* o = a w, w < 2^20, limbs of a below 2^60; output limbs below 2^56 + 2^25 */
F448_INLINE void fe_mul_small(fe *o, const fe *a, uint32_t w)
{
    f448_u128 c[8];
    uint64_t t;
    for (int i = 0; i < 8; i++) c[i] = F448_MUL(a->v[i], w);
    for (int i = 0; i < 7; i++) { c[i + 1] += c[i] >> 56; c[i] = (uint64_t)c[i] & F448_M56; }
    t = (uint64_t)(c[7] >> 56); c[7] = (uint64_t)c[7] & F448_M56;
    for (int i = 0; i < 8; i++) o->v[i] = (uint64_t)c[i];
    o->v[0] += t; o->v[4] += t;
}

F448_INLINE void fe_sqrn(fe *o, const fe *a, int n)
{
    fe_sqr(o, a);
    while (--n > 0) fe_sqr(o, o);
}

/* canonical value in [0, p), limbs below 2^56 */
F448_INLINE void fe_canon(fe *o, const fe *a)
{
    uint64_t r[8], s[8], borrow = 0, m;
    fe t;
    fe_carry(&t, a); fe_carry(&t, &t); fe_carry(&t, &t);        /* value below 2^448 + 2, limbs below 2^56 */
    for (int i = 0; i < 8; i++) r[i] = t.v[i];
    for (int i = 0; i < 8; i++) {                                 /* s = r - p */
        uint64_t pi = i == 4 ? F448_M56 - 1 : F448_M56;
        uint64_t d = r[i] - pi - borrow;
        borrow = d >> 63;
        s[i] = d & F448_M56;
    }
    m = borrow - 1;                                               /* all ones when r >= p */
    for (int i = 0; i < 8; i++) o->v[i] = (s[i] & m) | (r[i] & ~m);
}

F448_INLINE void fe_tobytes(uint8_t out[56], const fe *a)
{
    fe t;
    fe_canon(&t, a);
    for (int i = 0; i < 8; i++)
        for (int j = 0; j < 7; j++) out[7 * i + j] = (uint8_t)(t.v[i] >> (8 * j));
}

/* 56 bytes little endian; returns 1 when the value is below p */
F448_INLINE int fe_frombytes(fe *o, const uint8_t in[56])
{
    uint64_t ge = 1;
    for (int i = 0; i < 8; i++) {
        uint64_t w = 0;
        for (int j = 0; j < 7; j++) w |= (uint64_t)in[7 * i + j] << (8 * j);
        o->v[i] = w;
    }
    /* below p unless limbs 5..7 are all ones and (limb 4 > 2^56 - 2, or limb 4 = 2^56 - 2 and limbs 0..3 all ones) */
    ge &= (o->v[7] == F448_M56) & (o->v[6] == F448_M56) & (o->v[5] == F448_M56);
    ge &= (o->v[4] == F448_M56) | ((o->v[4] == F448_M56 - 1) & (o->v[3] == F448_M56) & (o->v[2] == F448_M56)
                                   & (o->v[1] == F448_M56) & (o->v[0] == F448_M56));
    return (int)(1 - ge);
}

F448_INLINE int fe_iszero(const fe *a)
{
    fe t;
    uint64_t acc = 0;
    fe_canon(&t, a);
    for (int i = 0; i < 8; i++) acc |= t.v[i];
    return acc == 0;
}

F448_INLINE int fe_eq(const fe *a, const fe *b)
{
    fe t;
    fe_sub_nc(&t, a, b);
    return fe_iszero(&t);
}

F448_INLINE void fe_cswap(fe *a, fe *b, uint64_t m)
{
    for (int i = 0; i < 8; i++) { uint64_t t = m & (a->v[i] ^ b->v[i]); a->v[i] ^= t; b->v[i] ^= t; }
}

/* a^((p - 3)/4), (p - 3)/4 = (2^223 - 1) 2^223 + 2^222 - 1: 445 squarings, 12 multiplications */
F448_INLINE void fe_pow_p34(fe *o, const fe *x)
{
    fe a2, a3, a6, a12, a24, a30, a48, a96, a192, a222, a223, t;
    fe_sqr(&t, x); fe_mul(&a2, &t, x);
    fe_sqr(&t, &a2); fe_mul(&a3, &t, x);
    fe_sqrn(&t, &a3, 3); fe_mul(&a6, &t, &a3);
    fe_sqrn(&t, &a6, 6); fe_mul(&a12, &t, &a6);
    fe_sqrn(&t, &a12, 12); fe_mul(&a24, &t, &a12);
    fe_sqrn(&t, &a24, 6); fe_mul(&a30, &t, &a6);
    fe_sqrn(&t, &a24, 24); fe_mul(&a48, &t, &a24);
    fe_sqrn(&t, &a48, 48); fe_mul(&a96, &t, &a48);
    fe_sqrn(&t, &a96, 96); fe_mul(&a192, &t, &a96);
    fe_sqrn(&t, &a192, 30); fe_mul(&a222, &t, &a30);
    fe_sqr(&t, &a222); fe_mul(&a223, &t, x);
    fe_sqrn(&t, &a223, 223); fe_mul(o, &t, &a222);
}

void fe_inv(fe *o, const fe *a);            /* divsteps, constant time, 0 -> 0 (ed448.c) */
void fe_inv_fermat(fe *o, const fe *a);     /* a^(p - 2), reference of the tests */
#endif
