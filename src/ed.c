#include "ed.h"
#include "qted_constants.h"
#include <string.h>

#if defined(__GNUC__)
#define ED_INLINE static inline __attribute__((always_inline))
#else
#define ED_INLINE static inline
#endif

void ed_identity(ed_pt *r)
{
    fp2_set_u64(&r->X, 0); fp2_set_u64(&r->Y, 1); fp2_set_u64(&r->Z, 1); fp2_set_u64(&r->T, 0);
}

void ed_from_affine(ed_pt *r, const fp2 *x, const fp2 *y)
{
    r->X = *x; r->Y = *y; fp2_set_u64(&r->Z, 1); fp2_mul(&r->T, x, y);
}

void ed_to_cached(ed_cached *r, const ed_pt *p)
{
    r->X = p->X; r->Y = p->Y; r->Z = p->Z; fp2_mul(&r->dT, &p->T, &ED_D);
}

/* ------------------------------------------------------------------ group law
 * Coordinates of points and of table entries are tight; the unreduced intermediate values stay below
 * 2^54 (bounds in the comments), within the 2^55 accepted by the multiplications. */

/* dbl-2008-hwcd with a = sqrt(2): 4S + 4M, 4S + 3M when T is not needed (the next operation is a doubling) */
ED_INLINE void dbl_core(ed_pt *r, const ed_pt *p, int need_t)
{
    fp2 A, B, C, D, E, F, G, H, t;
    fp2_sqr(&A, &p->X);
    fp2_sqr(&B, &p->Y);
    fp2_sqr(&C, &p->Z);
    fp2_add_nc(&t, &p->X, &p->Y);          /* < 2^52 */
    fp2_sqr(&E, &t);
    fp2_add_nc(&t, &A, &B);                /* < 2^52 */
    fp2_sub_nc(&E, &E, &t);                /* E = 2XY                 < 2^51 + 2^53 */
    fp2_add_nc(&C, &C, &C);                /* C = 2Z^2                < 2^52 */
    fp2_mul_s_nc(&D, &A);                  /* D = aA                  < 2^52 */
    fp2_add_nc(&G, &D, &B);                /* G = D + B               < 2^52 + 2^51 */
    fp2_sub_nc(&F, &G, &C);                /* F = G - C               < 2^52 + 2^51 + 2^53 */
    fp2_sub_nc(&H, &D, &B);                /* H = D - B               < 2^52 + 2^53 */
    fp2_mul(&r->X, &E, &F);
    fp2_mul(&r->Y, &G, &H);
    fp2_mul(&r->Z, &F, &G);
    if (need_t) fp2_mul(&r->T, &E, &H);
}

/* add-2008-hwcd, unified, complete on the subgroup of odd order.  r = p + q or p - q, with
 * q = (x2 : y2 : z2) and dt2 = d T2; z2 = NULL for an affine q.  8M (7M without T), one more if z2. */
ED_INLINE void add_core(ed_pt *r, const ed_pt *p, const fp2 *x2, const fp2 *y2, const fp2 *z2, const fp2 *dt2, int need_t, int sub)
{
    fp2 A, B, C, D, E, F, G, H, t, u;
    fp2_mul(&A, &p->X, x2);
    fp2_mul(&B, &p->Y, y2);
    fp2_mul(&C, &p->T, dt2);
    if (z2) fp2_mul(&D, &p->Z, z2); else D = p->Z;
    fp2_add_nc(&t, &p->X, &p->Y);          /* < 2^52 */
    fp2_mul_s_nc(&H, &A);                  /* aA                      < 2^52 */
    if (!sub) {
        fp2_add_nc(&u, y2, x2);            /* < 2^52 */
        fp2_mul(&E, &t, &u);
        fp2_add_nc(&t, &A, &B);
        fp2_sub_nc(&E, &E, &t);            /* E = X1 y2 + Y1 x2       < 2^51 + 2^53 */
        fp2_sub_nc(&F, &D, &C);            /* F = D - C               < 2^51 + 2^53 */
        fp2_add_nc(&G, &D, &C);            /* G = D + C               < 2^52 */
        fp2_sub_nc(&H, &B, &H);            /* H = B - aA              < 2^51 + 2^53 */
    } else {                               /* -q = (-x2, y2): A and C change sign */
        fp2_sub_nc(&u, y2, x2);            /* < 2^51 + 2^53 */
        fp2_mul(&E, &t, &u);
        fp2_add_nc(&E, &E, &A);
        fp2_sub_nc(&E, &E, &B);            /* E = X1 y2 - Y1 x2       < 2^52 + 2^53 */
        fp2_add_nc(&F, &D, &C);
        fp2_sub_nc(&G, &D, &C);
        fp2_add_nc(&H, &B, &H);            /* H = B + aA              < 2^52 + 2^51 */
    }
    fp2_mul(&r->X, &E, &F);
    fp2_mul(&r->Y, &G, &H);
    fp2_mul(&r->Z, &F, &G);
    if (need_t) fp2_mul(&r->T, &E, &H);
}

void ed_dbl(ed_pt *r, const ed_pt *p) { dbl_core(r, p, 1); }
void ed_madd(ed_pt *r, const ed_pt *p, const ed_pre *q) { add_core(r, p, &q->x, &q->y, NULL, &q->dt, 1, 0); }
void ed_add(ed_pt *r, const ed_pt *p, const ed_cached *q) { add_core(r, p, &q->X, &q->Y, &q->Z, &q->dT, 1, 0); }

/* ------------------------------------------------------------------ group law on E' (a = -1), see ed.h
 * The scalar multiplications run here.  Same bounds conventions as above. */

/* dbl-2008-hwcd with a = -1: 4S + 4M, 4S + 3M without T */
ED_INLINE void e2_dbl_core(ed_pt *r, const ed_pt *p, int need_t)
{
    static const fp2 zero = {{{0}}, {{0}}};
    fp2 A, B, C, E, F, G, H, t;
    fp2_sqr(&A, &p->X);
    fp2_sqr(&B, &p->Y);
    fp2_sqr(&C, &p->Z);
    fp2_add_nc(&t, &p->X, &p->Y);          /* < 2^52 + 2^23 */
    fp2_sqr(&E, &t);
    fp2_add_nc(&t, &A, &B);                /* A + B                   < 2^52 + 2^23 */
    fp2_sub_nc(&E, &E, &t);                /* E = 2XY                 < 2^51 + 2^22 + 2^53 */
    fp2_sub_nc(&G, &B, &A);                /* G = B - A               < 2^51 + 2^22 + 2^53 */
    fp2_add_nc(&C, &C, &C);                /* C = 2Z^2                < 2^52 + 2^23 */
    fp2_sub_nc(&F, &G, &C);                /* F = G - C               < 2^51 + 2^22 + 2^54 */
    fp2_sub_nc(&H, &zero, &t);             /* H = -A - B              < 2^53 */
    fp2_mul(&r->X, &E, &F);
    fp2_mul(&r->Y, &G, &H);
    fp2_mul(&r->Z, &F, &G);
    if (need_t) fp2_mul(&r->T, &E, &H);
}

/* add-2008-hwcd-3 (a = -1), complete.  r = p + q or p - q, with q = (y2 + x2, y2 - x2, z2, 2 D t2);
 * z2 = NULL for an affine q.  7M (6M without T) for an affine q, 8M (7M) otherwise. */
ED_INLINE void e2_add_core(ed_pt *r, const ed_pt *p, const fp2 *ypx2, const fp2 *ymx2, const fp2 *z2, const fp2 *t2d2,
                           int need_t, int sub)
{
    fp2 A, B, C, D, E, F, G, H, t;
    fp2_sub_nc(&t, &p->Y, &p->X);          /* < 2^51 + 2^22 + 2^53 */
    fp2_mul(&A, &t, sub ? ypx2 : ymx2);    /* -q = (-x2, y2): y + x and y - x swap, 2 D t2 changes sign */
    fp2_add_nc(&t, &p->Y, &p->X);          /* < 2^52 + 2^23 */
    fp2_mul(&B, &t, sub ? ymx2 : ypx2);
    fp2_mul(&C, &p->T, t2d2);
    if (z2) { fp2_mul(&D, &p->Z, z2); fp2_add_nc(&D, &D, &D); } else fp2_add_nc(&D, &p->Z, &p->Z);   /* < 2^52 + 2^23 */
    fp2_sub_nc(&E, &B, &A);                /* E = 2 (X1 y2 + Y1 x2)   < 2^51 + 2^22 + 2^53 */
    fp2_add_nc(&H, &B, &A);                /* H = 2 (Y1 y2 + X1 x2)   < 2^52 + 2^23 */
    if (!sub) { fp2_sub_nc(&F, &D, &C); fp2_add_nc(&G, &D, &C); }
    else      { fp2_add_nc(&F, &D, &C); fp2_sub_nc(&G, &D, &C); }
    /* F, G                                                           < 2^52 + 2^23 + 2^53 */
    fp2_mul(&r->X, &E, &F);
    fp2_mul(&r->Y, &G, &H);
    fp2_mul(&r->Z, &F, &G);
    if (need_t) fp2_mul(&r->T, &E, &H);
}

static void e2_to_cached(e2_cached *r, const ed_pt *p)
{
    fp2_add(&r->YpX, &p->Y, &p->X);
    fp2_sub(&r->YmX, &p->Y, &p->X);
    r->Z = p->Z;
    fp2_mul(&r->T2d, &p->T, &E2_D2);
}

/* phi: X' = nx dy, Y' = ny dx, Z' = dx dy, T' = nx ny with
 * nx = kappa X (Z^2 - rho^2 Y^2), dx = Z (Z^2 + rho Y^2), ny = Z^2 - rho Y^2, dy = (1 - rho) Y Z.  2S + 11M */
void ed_phi(ed_pt *r, const ed_pt *p)
{
    fp2 YY, ZZ, u, v, nx, dx, ny, dy, t;
    fp2_sqr(&YY, &p->Y);
    fp2_sqr(&ZZ, &p->Z);
    fp2_mul(&u, &YY, &E2_RHO);
    fp2_mul(&v, &YY, &E2_RHO2);
    fp2_sub(&ny, &ZZ, &u);
    fp2_mul(&dy, &p->Y, &p->Z); fp2_mul(&dy, &dy, &E2_C1);
    fp2_sub(&t, &ZZ, &v); fp2_mul(&nx, &p->X, &E2_KAPPA); fp2_mul(&nx, &nx, &t);
    fp2_add(&t, &ZZ, &u); fp2_mul(&dx, &p->Z, &t);
    fp2_mul(&r->X, &nx, &dy);
    fp2_mul(&r->Y, &ny, &dx);
    fp2_mul(&r->Z, &dx, &dy);
    fp2_mul(&r->T, &nx, &ny);
}

/* phihat: X = c X' dn, Y = Y' nm, Z = Y' dn, T = c X' nm with dn = Y'^2 - rho X'^2, nm = X'^2 - Y'^2 + 2 Z'^2.
 * 3S + 6M.  Y' and dn do not vanish on points of odd order. */
void ed_phihat(ed_pt *r, const ed_pt *p)
{
    fp2 XX, YY, ZZ, dn, nm, cx, Y = p->Y;                /* r may be p */
    fp2_sqr(&XX, &p->X);
    fp2_sqr(&YY, &p->Y);
    fp2_sqr(&ZZ, &p->Z);
    fp2_mul(&dn, &XX, &E2_RHO); fp2_sub(&dn, &YY, &dn);
    fp2_sub(&nm, &XX, &YY); fp2_add(&ZZ, &ZZ, &ZZ); fp2_add(&nm, &nm, &ZZ);
    fp2_mul(&cx, &p->X, &E2_CHAT);
    fp2_mul(&r->X, &cx, &dn);
    fp2_mul(&r->Y, &Y, &nm);
    fp2_mul(&r->Z, &Y, &dn);
    fp2_mul(&r->T, &cx, &nm);
}

/* psi(x, y) = ( K1 (1 - yb^2) / (xb yb), (K - xb^2) / (K + xb^2) ), xb, yb the conjugates */
void ed_psi(ed_pt *r, const ed_pt *p)
{
    fp2 X, Y, Z, XX, YY, ZZ, XY, n1, pp, mm;
    fp2_conj(&X, &p->X); fp2_conj(&Y, &p->Y); fp2_conj(&Z, &p->Z);
    fp2_sqr(&XX, &X); fp2_sqr(&YY, &Y); fp2_sqr(&ZZ, &Z); fp2_mul(&XY, &X, &Y);
    fp2_sub(&n1, &ZZ, &YY); fp2_mul(&n1, &n1, &ED_K1);
    fp2_mul(&ZZ, &ZZ, &ED_K);
    fp2_add(&pp, &ZZ, &XX);
    fp2_sub(&mm, &ZZ, &XX);
    fp2_mul(&r->X, &n1, &pp);
    fp2_mul(&r->Y, &XY, &mm);
    fp2_mul(&r->Z, &XY, &pp);
    fp2_mul(&r->T, &n1, &mm);
}

static void monic5(fp2 *r, const fp2 c[5], const fp2 *t)
{
    fp2_add(r, t, &c[4]);
    for (int i = 3; i >= 0; i--) { fp2_mul(r, r, t); fp2_add(r, r, &c[i]); }
}

/* Psi(x, y) = ( cx xb U(t)/V(t), cy E(t) / (yb F(t)) ), t = yb^2 */
void ed_Psi_affine(ed_pt *r, const fp2 *x, const fp2 *y)
{
    fp2 xb, yb, t, al, be, ga, v;
    fp2_conj(&xb, x); fp2_conj(&yb, y);
    fp2_sqr(&t, &yb);
    monic5(&al, ED_PU, &t); fp2_mul(&xb, &xb, &ED_CX); fp2_mul(&al, &al, &xb);
    monic5(&be, ED_PF, &t); fp2_mul(&be, &be, &yb);
    monic5(&ga, ED_PE, &t); fp2_mul(&ga, &ga, &ED_CY);
    monic5(&v, ED_PV, &t);
    fp2_mul(&r->X, &al, &be);
    fp2_mul(&r->Y, &ga, &v);
    fp2_mul(&r->Z, &v, &be);
    fp2_mul(&r->T, &al, &ga);
}

void ed_to_affine(fp2 *x, fp2 *y, const ed_pt *p)
{
    fp2 zi;
    fp2_inv(&zi, &p->Z);
    fp2_mul(x, &p->X, &zi);
    fp2_mul(y, &p->Y, &zi);
}

int ed_eq_affine(const ed_pt *p, const fp2 *x, const fp2 *y)
{
    fp2 t, u;
    fp2_mul(&t, x, &p->Z);
    fp2_mul(&u, y, &p->Z);
    return fp2_eq(&t, &p->X) & fp2_eq(&u, &p->Y) & (1 ^ fp2_iszero(&p->Z));
}

int ed_on_curve(const fp2 *x, const fp2 *y)
{
    fp2 x2, y2, l, r, one;
    fp2_sqr(&x2, x); fp2_sqr(&y2, y);
    fp2_mul_s(&l, &x2); fp2_add(&l, &l, &y2);
    fp2_mul(&r, &x2, &y2); fp2_mul(&r, &r, &ED_D);
    fp2_set_u64(&one, 1); fp2_add(&r, &r, &one);
    return fp2_eq(&l, &r);
}

/* 2-descent: E(F_p2) = Z_N x Z_2 x Z_2, so P has order N iff P is in 2E, iff u and u - rho are
 * squares, where u = BM (1+y)/(1-y) is the Weierstrass abscissa minus 4. */
int ed_in_subgroup_vartime(const fp2 *x, const fp2 *y)
{
    fp2 one, yp, ym, c1, c2, t;
    if (fp2_iszero(x) || !ed_on_curve(x, y)) return 0;
    fp2_set_u64(&one, 1);
    fp2_add(&yp, &one, y); fp2_sub(&ym, &one, y);
    fp2_mul(&c1, &yp, &ym); fp2_mul(&c1, &c1, &ED_BM);
    fp2_mul(&c2, &yp, &ED_BM); fp2_mul(&t, &ym, &ED_RHO); fp2_sub(&c2, &c2, &t); fp2_mul(&c2, &c2, &ym);
    return fp2_is_square_vartime(&c1) && fp2_is_square_vartime(&c2);
}


/* ------------------------------------------------------------------ constant-time table lookup
 * out = table[idx], every entry is read.  n words of 64 bits per entry, n a multiple of 8.
 * On x86-64 the AVX2 variant is selected at run time when the build does not already assume AVX2. */
/* QTED_LOOKUP_PORTABLE and QTED_LOOKUP_SSE2 force the corresponding variant (used by the tests). */
#if defined(__x86_64__) && defined(__GNUC__) && !defined(QTED_LOOKUP_PORTABLE)
#include <immintrin.h>
/* One pass selects K consecutive vectors of an entry; the accumulators are named so that they stay in registers. */
#define CT_ACC5(F) F(0) F(1) F(2) F(3) F(4)
#define CT_ACC6(F) CT_ACC5(F) F(5)
#define CT_ACC10(F) CT_ACC6(F) F(6) F(7) F(8) F(9)
#define CT_ACC12(F) CT_ACC10(F) F(10) F(11)
#define CT_DECL256(i) __m256i a##i = _mm256_setzero_si256();
#define CT_STEP256(i) a##i = _mm256_or_si256(a##i, _mm256_and_si256(mask, _mm256_loadu_si256((const __m256i *)(e + 4 * i))));
#define CT_STORE256(i) _mm256_storeu_si256((__m256i *)(out + 4 * i), a##i);
#define CT_DECL128(i) __m128i a##i = _mm_setzero_si128();
#define CT_STEP128(i) a##i = _mm_or_si128(a##i, _mm_and_si128(mask, _mm_loadu_si128((const __m128i *)(e + 2 * i))));
#define CT_STORE128(i) _mm_storeu_si128((__m128i *)(out + 2 * i), a##i);
#define CT_PASS_AVX2(name, ACC)                                                                              \
    __attribute__((target("avx2"), noinline))                                                                \
    static void name(uint64_t *out, const uint64_t *table, size_t stride, unsigned entries, unsigned idx)    \
    {                                                                                                        \
        const __m256i vidx = _mm256_set1_epi32((int)idx), one = _mm256_set1_epi32(1);                        \
        __m256i vj = _mm256_setzero_si256();                                                                 \
        ACC(CT_DECL256)                                                                                      \
        for (unsigned j = 0; j < entries; j++) {                                                             \
            const uint64_t *e = table + (size_t)j * stride;                                                  \
            const __m256i mask = _mm256_cmpeq_epi32(vj, vidx);                                               \
            vj = _mm256_add_epi32(vj, one);                                                                  \
            ACC(CT_STEP256)                                                                                  \
        }                                                                                                    \
        ACC(CT_STORE256)                                                                                     \
    }
#define CT_PASS_SSE2(name, ACC)                                                                              \
    __attribute__((noinline))                                                                                \
    static void name(uint64_t *out, const uint64_t *table, size_t stride, unsigned entries, unsigned idx)    \
    {                                                                                                        \
        const __m128i vidx = _mm_set1_epi32((int)idx), one = _mm_set1_epi32(1);                              \
        __m128i vj = _mm_setzero_si128();                                                                    \
        ACC(CT_DECL128)                                                                                      \
        for (unsigned j = 0; j < entries; j++) {                                                             \
            const uint64_t *e = table + (size_t)j * stride;                                                  \
            const __m128i mask = _mm_cmpeq_epi32(vj, vidx);                                                  \
            vj = _mm_add_epi32(vj, one);                                                                     \
            ACC(CT_STEP128)                                                                                  \
        }                                                                                                    \
        ACC(CT_STORE128)                                                                                     \
    }
#if !defined(QTED_LOOKUP_SSE2)
CT_PASS_AVX2(ct_pass6_avx2, CT_ACC6)        /* 24 words */
CT_PASS_AVX2(ct_pass10_avx2, CT_ACC10)      /* 40 words */
#define ct_lookup24_avx2(out, table, entries, idx) ct_pass6_avx2(out, table, 24, entries, idx)
#define ct_lookup40_avx2(out, table, entries, idx) ct_pass10_avx2(out, table, 40, entries, idx)
#endif
#if !defined(__AVX2__) || defined(QTED_LOOKUP_SSE2)
CT_PASS_SSE2(ct_pass12_sse2, CT_ACC12)      /* 24 words */
CT_PASS_SSE2(ct_pass10_sse2, CT_ACC10)      /* 20 words, twice for 40 */
#define ct_lookup24_sse2(out, table, entries, idx) ct_pass12_sse2(out, table, 24, entries, idx)
#define ct_lookup40_sse2(out, table, entries, idx) \
    do { ct_pass10_sse2(out, table, 40, entries, idx); ct_pass10_sse2((out) + 20, (table) + 20, 40, entries, idx); } while (0)
#if defined(QTED_LOOKUP_SSE2)
#define CT_DISPATCH(n, out, table, entries, idx) ct_lookup##n##_sse2(out, table, entries, idx)
#else
#define CT_DISPATCH(n, out, table, entries, idx)                                         \
    do {                                                                                 \
        if (__builtin_cpu_supports("avx2")) ct_lookup##n##_avx2(out, table, entries, idx); \
        else ct_lookup##n##_sse2(out, table, entries, idx);                              \
    } while (0)
#endif
#else
#define CT_DISPATCH(n, out, table, entries, idx) ct_lookup##n##_avx2(out, table, entries, idx)
#endif
#else
static void ct_lookup_portable(uint64_t *out, const uint64_t *table, unsigned entries, unsigned n, unsigned idx)
{
    for (unsigned w = 0; w < n; w++) out[w] = 0;
    for (unsigned j = 0; j < entries; j++) {
        uint64_t m = (uint64_t)0 - (uint64_t)(((j ^ idx) - 1) >> 31);
        for (unsigned w = 0; w < n; w++) out[w] |= m & table[(size_t)j * n + w];
    }
}
#define CT_DISPATCH(n, out, table, entries, idx) ct_lookup_portable(out, table, entries, n, idx)
#endif
#define ct_lookup24(out, table, entries, idx) CT_DISPATCH(24, out, table, entries, idx)
#define ct_lookup40(out, table, entries, idx) CT_DISPATCH(40, out, table, entries, idx)

/* x <- 4p - x when m is all ones (limbs of x below 2^53), x unchanged when m is zero */
ED_INLINE void fp2_cneg_nc(fp2 *x, uint64_t m)
{
    for (int l = 0; l < 5; l++) {
        uint64_t bias = l ? FP_4P1 : FP_4P0;
        x->a.v[l] ^= m & (x->a.v[l] ^ (bias - x->a.v[l]));
        x->b.v[l] ^= m & (x->b.v[l] ^ (bias - x->b.v[l]));
    }
}

/* swap x and y when m is all ones */
ED_INLINE void fp2_cswap(fp2 *x, fp2 *y, uint64_t m)
{
    for (int l = 0; l < 5; l++) {
        uint64_t t = m & (x->a.v[l] ^ y->a.v[l]), u = m & (x->b.v[l] ^ y->b.v[l]);
        x->a.v[l] ^= t; y->a.v[l] ^= t; x->b.v[l] ^= u; y->b.v[l] ^= u;
    }
}

/* four 64-bit words (canonical value, little endian) -> five 51-bit limbs */
ED_INLINE void fp_unpack(fp *o, const uint64_t w[4])
{
    o->v[0] = w[0] & FP_MASK51;
    o->v[1] = ((w[0] >> 51) | (w[1] << 13)) & FP_MASK51;
    o->v[2] = ((w[1] >> 38) | (w[2] << 26)) & FP_MASK51;
    o->v[3] = ((w[2] >> 25) | (w[3] << 39)) & FP_MASK51;
    o->v[4] = w[3] >> 12;
}

/* ------------------------------------------------------------------ fixed base, constant time
 * k = sum_{i < n} d_i 2^i with d_i = 2 e_i - 1 in {-1, +1}, e = (k + 2^n - 1)/2 mod N, n = BLOCKS*TEETH*SPACING.
 * Bit (b*TEETH + j)*SPACING + i of e is tooth j of block b at iteration i; a block adds or subtracts one
 * table entry, the sign being given by the top tooth.  The comb runs on E' with G' = phi([1/2] G), and
 * phihat(sum) = [k]G. */
void ed_base_mul(ed_pt *r, const uint64_t k[SC_LIMBS])
{
    uint64_t e[SC_LIMBS + 1];
    ed_pt q;
    sc_comb_recode(e, k, SC_COMB_C);
    e[SC_LIMBS] = 0;
    ed_identity(&q);
    for (int i = ED_COMB_SPACING - 1; i >= 0; i--) {
        if (i != ED_COMB_SPACING - 1) e2_dbl_core(&q, &q, 1);
        for (int b = 0; b < ED_COMB_BLOCKS; b++) {
            unsigned bits = 0, neg, idx;
            uint64_t w[ED_COMB_ENTRY_WORDS], m;
            fp2 ypx, ymx, xy2d;
            for (int j = 0; j < ED_COMB_TEETH; j++) {
                unsigned pos = (unsigned)((b * ED_COMB_TEETH + j) * ED_COMB_SPACING + i);
                bits |= (unsigned)((e[pos >> 6] >> (pos & 63)) & 1) << j;
            }
            neg = 1 ^ (bits >> (ED_COMB_TEETH - 1));
            idx = (bits ^ (0u - neg)) & ((1u << (ED_COMB_TEETH - 1)) - 1);
            ct_lookup24(w, (const uint64_t *)ED_COMB[b], 1u << (ED_COMB_TEETH - 1), idx);
            fp_unpack(&ypx.a, w); fp_unpack(&ypx.b, w + 4); fp_unpack(&ymx.a, w + 8); fp_unpack(&ymx.b, w + 12);
            fp_unpack(&xy2d.a, w + 16); fp_unpack(&xy2d.b, w + 20);
            /* negated entry: y + x and y - x swapped, 2 D x y replaced by 4p - 2 D x y */
            m = (uint64_t)0 - (uint64_t)neg;
            fp2_cswap(&ypx, &ymx, m); fp2_cneg_nc(&xy2d, m);
            e2_add_core(&q, &q, &ypx, &ymx, NULL, &xy2d, b != ED_COMB_BLOCKS - 1, 0);
        }
    }
    ed_phihat(r, &q);
}

/* ------------------------------------------------------------------ images of a point by 1, psi, Psi, psi o Psi */
static void images(ed_pt im[4], const fp2 *x, const fp2 *y)
{
    ed_from_affine(&im[0], x, y);
    ed_psi(&im[1], &im[0]);
    ed_Psi_affine(&im[2], x, y);
    ed_psi(&im[3], &im[2]);
}

/* ------------------------------------------------------------------ variable base, constant time
 * k P = sum_j k_j P_j with the four images P_j of P and mini-scalars k_j < 2^129.
 * Signed recoding aligned on k_0 (made odd): k_0 = sum_i b_i 2^i with b_i = +-1 over ED_MUL_DIGITS digits,
 * k_j = sum_i d_ji 2^i with d_ji in {0, b_i}.  Column i selects P_0 + sum_j |d_ji| P_j in a table of
 * eight points and its sign b_i.  When k_0 is even, k_0 + 1 is used and P is subtracted at the end. */
#define ED_MUL_DIGITS (SC_MINI_BITS + 1)

void ed_mul(ed_pt *r, const uint64_t k[SC_LIMBS], const fp2 *x, const fp2 *y)
{
    uint64_t kh[SC_LIMBS], ks[4][SC_MINI_LIMBS], even, m;
    uint8_t col[ED_MUL_DIGITS], sgn[ED_MUL_DIGITS];
    ed_pt im[4], t, q;
    e2_cached tab[8], e, c0;

    _Static_assert(sizeof(e2_cached) == 40 * sizeof(uint64_t), "cached point of 40 words");
    sc_half(kh, k);                                         /* phihat doubles: run [k/2] on E' */
    sc_decompose(ks, kh);
    even = 1 ^ (ks[0][0] & 1);
    ks[0][0] |= 1;
    for (int i = 0; i < ED_MUL_DIGITS; i++) {
        /* b_i = 2 bit_{i+1}(k_0) - 1 below the top digit, which is +1; sgn = 1 when b_i = -1 */
        unsigned pos = (unsigned)i + 1;
        unsigned bit = i == ED_MUL_DIGITS - 1 ? 1u : (unsigned)((ks[0][pos >> 6] >> (pos & 63)) & 1);
        sgn[i] = (uint8_t)(1 ^ bit);
        col[i] = 0;
    }
    for (int j = 1; j < 4; j++) {
        for (int i = 0; i < ED_MUL_DIGITS; i++) {
            uint64_t bit = ks[j][0] & 1, carry = bit & sgn[i];
            col[i] |= (uint8_t)(bit << (j - 1));
            for (int l = 0; l < SC_MINI_LIMBS - 1; l++) ks[j][l] = (ks[j][l] >> 1) | (ks[j][l + 1] << 63);
            ks[j][SC_MINI_LIMBS - 1] >>= 1;
            for (int l = 0; l < SC_MINI_LIMBS; l++) {         /* (k_j - d)/2 = (k_j >> 1) + [d = -1] */
                ks[j][l] += carry;
                carry &= (uint64_t)(ks[j][l] == 0);
            }
        }
    }
    images(im, x, y);
    for (int j = 0; j < 4; j++) ed_phi(&im[j], &im[j]);
    e2_to_cached(&c0, &im[0]);
    tab[0] = c0;
    for (unsigned i = 1; i < 8; i++) {
        unsigned low = i & (0u - i), b = low - (low >> 2);       /* 1, 2, 4 -> image 1, 2, 3 */
        e2_add_core(&t, &im[b], &tab[i ^ low].YpX, &tab[i ^ low].YmX, &tab[i ^ low].Z, &tab[i ^ low].T2d, 1, 0);
        e2_to_cached(&tab[i], &t);
    }
    ed_identity(&q);
    for (int i = ED_MUL_DIGITS - 1; i >= 0; i--) {
        if (i != ED_MUL_DIGITS - 1) e2_dbl_core(&q, &q, 1);   /* the addition that follows reads T */
        ct_lookup40((uint64_t *)&e, (const uint64_t *)tab, 8, col[i]);
        m = (uint64_t)0 - (uint64_t)sgn[i];
        fp2_cswap(&e.YpX, &e.YmX, m); fp2_cneg_nc(&e.T2d, m);
        e2_add_core(&q, &q, &e.YpX, &e.YmX, &e.Z, &e.T2d, i == 0, 0);
    }
    /* correction of the forced parity: q - P' when k_0 was even */
    e2_add_core(&t, &q, &c0.YpX, &c0.YmX, &c0.Z, &c0.T2d, 0, 1);
    fp2_cmov(&q.X, &t.X, even); fp2_cmov(&q.Y, &t.Y, even); fp2_cmov(&q.Z, &t.Z, even);
    ed_phihat(r, &q);
}

/* ------------------------------------------------------------------ double multiplication, variable time
 * [s]G + [h](-A) as eight mini-scalars in interleaved wNAF: static affine tables for the four images of G
 * (window ED_WNAF_G_WINDOW), tables built on the fly for the four images of -A (window WNAF_A_WINDOW). */
#define WNAF_A_WINDOW 5
#define WNAF_MAX (SC_MINI_BITS + 1)

static int wnaf(int16_t digits[WNAF_MAX], const uint64_t k[SC_MINI_LIMBS], int w)
{
    uint64_t a0 = k[0], a1 = k[1], a2 = k[2];
    int n = 0;
    while (a0 | a1 | a2) {
        int d = 0;
        if (a0 & 1) {
            d = (int)(a0 & ((1u << w) - 1));
            if (d >> (w - 1)) d -= 1 << w;
            /* a -= d */
            if (d > 0) { uint64_t t = a0; a0 -= (uint64_t)d; if (a0 > t) { if (a1-- == 0) a2--; } }
            else { uint64_t t = a0; a0 += (uint64_t)(-d); if (a0 < t) { if (++a1 == 0) a2++; } }
        }
        digits[n++] = (int16_t)d;
        a0 = (a0 >> 1) | (a1 << 63); a1 = (a1 >> 1) | (a2 << 63); a2 >>= 1;
    }
    return n;
}

void ed_double_mul_vartime(ed_pt *r, const uint64_t s[SC_LIMBS], const uint64_t h[SC_LIMBS], const fp2 *ax, const fp2 *ay)
{
    uint64_t ks[8][SC_MINI_LIMBS], hh[SC_LIMBS];
    int16_t naf[8][WNAF_MAX];
    int len[8], top = 0;
    ed_pt im[4], d2, t, q;
    e2_cached ta[4][1 << (WNAF_A_WINDOW - 2)], c2;
    fp2 nx;

    /* phihat(sum s_j G'_j + sum h'_j phi(-A_j)) = [s]G - [2 h']A, so h' = h/2 mod N */
    sc_decompose(ks, s);
    sc_half(hh, h);
    sc_decompose(ks + 4, hh);
    for (int j = 0; j < 8; j++) {
        len[j] = wnaf(naf[j], ks[j], j < 4 ? ED_WNAF_G_WINDOW : WNAF_A_WINDOW);
        if (len[j] > top) top = len[j];
    }
    /* odd multiples of the images of the four images of -A on E' */
    fp2_neg(&nx, ax);
    images(im, &nx, ay);
    for (int j = 0; j < 4; j++) {
        ed_phi(&im[j], &im[j]);
        e2_dbl_core(&d2, &im[j], 1);
        e2_to_cached(&c2, &d2);
        t = im[j];
        e2_to_cached(&ta[j][0], &t);
        for (int i = 1; i < (1 << (WNAF_A_WINDOW - 2)); i++) {
            e2_add_core(&t, &t, &c2.YpX, &c2.YmX, &c2.Z, &c2.T2d, 1, 0);
            e2_to_cached(&ta[j][i], &t);
        }
    }
    ed_identity(&q);
    for (int i = top - 1; i >= 0; i--) {
        int idx[8], cnt = 0;
        for (int j = 0; j < 8; j++)
            if (i < len[j] && naf[j][i]) idx[cnt++] = j;
        e2_dbl_core(&q, &q, cnt != 0);
        for (int c = 0; c < cnt; c++) {
            /* T is needed by the next addition of this iteration only; phihat does not use it */
            int j = idx[c], d = naf[j][i], neg = d < 0, m = ((neg ? -d : d) - 1) >> 1, need_t = c != cnt - 1;
            if (j < 4) {
                const e2_niels *e = &ED_WNAF_G[j][m];
                e2_add_core(&q, &q, &e->ypx, &e->ymx, NULL, &e->xy2d, need_t, neg);
            } else {
                const e2_cached *e = &ta[j - 4][m];
                e2_add_core(&q, &q, &e->YpX, &e->YmX, &e->Z, &e->T2d, need_t, neg);
            }
        }
    }
    ed_phihat(r, &q);
}

/* ------------------------------------------------------------------ precomputed tables of the on-chain verifiers */
static void neg_images(ed_pt im[4], const fp2 *ax, const fp2 *ay)
{
    fp2 nx;
    fp2_neg(&nx, ax);
    images(im, &nx, ay);
}

static void g_images(ed_pt im[4])
{
    for (int j = 0; j < 4; j++) ed_from_affine(&im[j], &ED_G_IMG[j].x, &ED_G_IMG[j].y);
}

void ed_build_table(uint8_t out[ED_TABLE_BYTES], int kind, const fp2 *ax, const fp2 *ay)
{
    ed_pt base[8], t;
    ed_pre e;
    fp2 x, y, dt;
    if (kind == ED_TABLE_JOINT) { g_images(base); neg_images(base + 4, ax, ay); }
    else {
        if (kind == ED_TABLE_G_SPLIT) g_images(base); else neg_images(base, ax, ay);
        for (int j = 0; j < 4; j++) {
            base[4 + j] = base[j];
            for (int i = 0; i < 65; i++) ed_dbl(&base[4 + j], &base[4 + j]);
        }
    }
    /* entry 0: the identity */
    fp2_set_u64(&x, 0); fp2_set_u64(&y, 1);
    fp2_tobytes(out, &x); fp2_tobytes(out + 64, &y); fp2_tobytes(out + 128, &x);
    for (unsigned i = 1; i < 256; i++) {
        unsigned low = i & (0u - i), b = 0;
        while ((1u << b) != low) b++;
        /* entry[i] = base[b] + entry[i ^ low], read back in affine form */
        fp2_frombytes(&e.x, out + 192 * (i ^ low));
        fp2_frombytes(&e.y, out + 192 * (i ^ low) + 64);
        fp2_frombytes(&e.dt, out + 192 * (i ^ low) + 128);
        ed_madd(&t, &base[b], &e);
        ed_to_affine(&x, &y, &t);
        fp2_mul(&dt, &x, &y); fp2_mul(&dt, &dt, &ED_D);
        fp2_tobytes(out + 192 * i, &x); fp2_tobytes(out + 192 * i + 64, &y); fp2_tobytes(out + 192 * i + 128, &dt);
    }
}
