/* Internal interfaces of the P-521 code, used by the tests and the benchmarks. */
#ifndef P521_INTERNAL_H
#define P521_INTERNAL_H
#include "fe.h"
#include "p521.h"

typedef struct { fe x, y; } p521_aff;        /* 18 limbs, the layout of the tables */
typedef struct { fe X, Y, Z; } p521_jac;     /* Jacobian, Z = 0 for the point at infinity; coordinates up to 5 units */

/* scalars modulo n: nine 64-bit words, little endian */
void p521_sc_reduce(uint64_t r[9], const uint64_t x[18]);
void p521_sc_mul(uint64_t r[9], const uint64_t a[9], const uint64_t b[9]);
void p521_sc_muladd(uint64_t r[9], const uint64_t a[9], const uint64_t b[9], const uint64_t c[9]);   /* a b + c */
void p521_sc_inv(uint64_t r[9], const uint64_t a[9]);                 /* constant time; 0 for 0 */
int  p521_sc_frombytes(uint64_t r[9], const uint8_t in[66]);          /* 0 if the value is not below n */
void p521_sc_tobytes(uint8_t out[66], const uint64_t a[9]);
void p521_sc_comb_recode(uint64_t e[9], const uint64_t k[9]);         /* (k + 2^L - 1)/2 mod n */

void p521_dbl(p521_jac *r, const p521_jac *p);
void p521_madd(p521_jac *r, const p521_jac *p, const p521_aff *q);    /* incomplete: p != +-q, p not at infinity */
void p521_base_mul(p521_jac *r, const uint64_t k[9]);                 /* [k]G, k < n, constant time */
void p521_mul(p521_jac *r, const uint64_t k[9], const p521_aff *p);   /* [k]P, k < n, constant time */
/* [u1]G + [u2]Q, variable time; returns 0 when the result is the point at infinity */
int  p521_double_mul_vartime(p521_jac *r, const uint64_t u1[9], const uint64_t u2[9], const p521_aff *q);
int  p521_to_affine(p521_aff *r, const p521_jac *p);                  /* 0 for the point at infinity */
int  p521_on_curve(const p521_aff *p);

extern int p521_fallback_count;      /* number of scalar multiplications redone by the variable-time path */
#endif
