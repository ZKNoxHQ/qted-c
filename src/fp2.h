/* F_p2 = F_p[s] / (s^2 - 2).  Elements a + b*s.  Same limb bounds as fp.h. */
#ifndef QTED_FP2_H
#define QTED_FP2_H
#include "fp.h"

typedef struct { fp a, b; } fp2;

static inline void fp2_set_u64(fp2 *o, uint64_t x) { fp_set_u64(&o->a, x); fp_set_u64(&o->b, 0); }
static inline void fp2_add(fp2 *o, const fp2 *x, const fp2 *y) { fp_add(&o->a, &x->a, &y->a); fp_add(&o->b, &x->b, &y->b); }
static inline void fp2_sub(fp2 *o, const fp2 *x, const fp2 *y) { fp_sub(&o->a, &x->a, &y->a); fp_sub(&o->b, &x->b, &y->b); }
static inline void fp2_neg(fp2 *o, const fp2 *x) { fp_neg(&o->a, &x->a); fp_neg(&o->b, &x->b); }
static inline void fp2_dbl(fp2 *o, const fp2 *x) { fp_dbl(&o->a, &x->a); fp_dbl(&o->b, &x->b); }
static inline void fp2_conj(fp2 *o, const fp2 *x) { o->a = x->a; fp_neg(&o->b, &x->b); }
static inline void fp2_carry(fp2 *o) { fp_carry(&o->a); fp_carry(&o->b); }
static inline void fp2_cmov(fp2 *o, const fp2 *x, uint64_t flag) { fp_cmov(&o->a, &x->a, flag); fp_cmov(&o->b, &x->b, flag); }

/* unreduced variants, see the bounds in fp.h */
static inline void fp2_add_nc(fp2 *o, const fp2 *x, const fp2 *y) { fp_add_nc(&o->a, &x->a, &y->a); fp_add_nc(&o->b, &x->b, &y->b); }
static inline void fp2_sub_nc(fp2 *o, const fp2 *x, const fp2 *y) { fp_sub_nc(&o->a, &x->a, &y->a); fp_sub_nc(&o->b, &x->b, &y->b); }
/* multiplication by sqrt(2), the curve constant a: (2 x.b, x.a), limbs at most doubled */
static inline void fp2_mul_s_nc(fp2 *o, const fp2 *x)
{
    fp t = x->a;
    fp_add_nc(&o->a, &x->b, &x->b);
    o->b = t;
}
static inline void fp2_mul_s(fp2 *o, const fp2 *x) { fp2_mul_s_nc(o, x); fp_carry(&o->a); }

/* Karatsuba on the uncarried columns: 75 products of limbs and two carry chains.
 * (x.a + x.b)(y.a + y.b) - x.a y.a - x.b y.b is non-negative column by column. */
static inline void fp2_mul(fp2 *o, const fp2 *x, const fp2 *y)
{
    fp_u128 t0[5], t1[5], t2[5];
    uint64_t sx[5], sy[5];
    for (int i = 0; i < 5; i++) { sx[i] = x->a.v[i] + x->b.v[i]; sy[i] = y->a.v[i] + y->b.v[i]; }
    FP_COLUMNS(t0, x->a.v, y->a.v);
    FP_COLUMNS(t1, x->b.v, y->b.v);
    FP_COLUMNS(t2, sx, sy);
    fp_from_columns(&o->a, t0[0] + 2 * t1[0], t0[1] + 2 * t1[1], t0[2] + 2 * t1[2], t0[3] + 2 * t1[3], t0[4] + 2 * t1[4]);
    fp_from_columns(&o->b, t2[0] - t0[0] - t1[0], t2[1] - t0[1] - t1[1], t2[2] - t0[2] - t1[2], t2[3] - t0[3] - t1[3], t2[4] - t0[4] - t1[4]);
}

/* (a + b s)^2 = (a + b)(a + 2b) - 3ab + 2ab s: 50 products of limbs */
static inline void fp2_sqr(fp2 *o, const fp2 *x)
{
    fp_u128 t[5], u[5];
    uint64_t sx[5], sy[5];
    for (int i = 0; i < 5; i++) { sx[i] = x->a.v[i] + x->b.v[i]; sy[i] = x->a.v[i] + 2 * x->b.v[i]; }
    FP_COLUMNS(t, x->a.v, x->b.v);
    FP_COLUMNS(u, sx, sy);
    fp_from_columns(&o->a, u[0] - 3 * t[0], u[1] - 3 * t[1], u[2] - 3 * t[2], u[3] - 3 * t[3], u[4] - 3 * t[4]);
    fp_from_columns(&o->b, 2 * t[0], 2 * t[1], 2 * t[2], 2 * t[3], 2 * t[4]);
}

void fp2_inv(fp2 *o, const fp2 *x);
void fp2_tobytes(uint8_t out[64], const fp2 *x);
int  fp2_frombytes(fp2 *o, const uint8_t in[64]);
int  fp2_iszero(const fp2 *x);
int  fp2_eq(const fp2 *x, const fp2 *y);
int  fp2_is_square_vartime(const fp2 *x);         /* non-zero square */
#endif
