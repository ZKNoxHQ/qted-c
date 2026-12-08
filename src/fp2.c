#include "fp2.h"

void fp2_inv(fp2 *o, const fp2 *x)
{
    fp n, t;
    fp_sqr(&n, &x->a);
    fp_sqr(&t, &x->b);
    fp_dbl(&t, &t);
    fp_sub(&n, &n, &t);               /* norm = a^2 - 2 b^2 */
    fp_inv(&n, &n);
    fp_mul(&o->a, &x->a, &n);
    fp_mul(&t, &x->b, &n);
    fp_neg(&o->b, &t);
}

void fp2_tobytes(uint8_t out[64], const fp2 *x) { fp_tobytes(out, &x->a); fp_tobytes(out + 32, &x->b); }
int fp2_frombytes(fp2 *o, const uint8_t in[64])
{
    int ok = fp_frombytes(&o->a, in);
    ok &= fp_frombytes(&o->b, in + 32);
    return ok;
}
int fp2_iszero(const fp2 *x) { return fp_iszero(&x->a) & fp_iszero(&x->b); }
int fp2_eq(const fp2 *x, const fp2 *y) { return fp_eq(&x->a, &y->a) & fp_eq(&x->b, &y->b); }

int fp2_is_square_vartime(const fp2 *x)
{
    fp n, t;
    fp_sqr(&n, &x->a);
    fp_sqr(&t, &x->b);
    fp_dbl(&t, &t);
    fp_sub(&n, &n, &t);
    return fp_legendre_vartime(&n);
}
