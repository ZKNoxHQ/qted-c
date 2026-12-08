/* QtEd: twisted Edwards curve  sqrt(2) x^2 + y^2 = 1 + d x^2 y^2  over F_p2, p = 2^255 - 19
 * (Bernard, Dubois, Masson, ePrint 2018/305).  Extended coordinates (X : Y : Z : T), T = XY/Z. */
#ifndef QTED_ED_H
#define QTED_ED_H
#include "fp2.h"
#include "sc.h"

typedef struct { fp2 X, Y, Z, T; } ed_pt;
typedef struct { fp2 x, y, dt; } ed_pre;         /* affine point with dt = d x y */
typedef struct { fp2 X, Y, Z, dT; } ed_cached;   /* projective point with dT = d T */

/* Internal model.  E has a = sqrt(2), which cannot be changed into -1 (E has no point of order 4).  The
 * 2-isogenous curve
 *   E' : -x^2 + y^2 = 1 + D x^2 y^2,  D = (1 - rho)^2 / (4 rho),  rho^2 = d / a
 * has a = -1 and D not a square: its addition law is complete and costs one F_p2 multiplication less.
 *   phi    : E  -> E'  (x, y) -> ( kappa x (1 - rho^2 y^2) / (1 + rho y^2), (1 - rho y^2) / ((1 - rho) y) )
 *   phihat : E' -> E   (x, y) -> ( c x / y, (x^2 - y^2 + 2) / (y^2 - rho x^2) )
 * kappa^2 = 4 a rho / (1 - rho)^2, c = 2 / (kappa (1 - rho)), phihat o phi = [2], phi o phihat = [2].
 * The scalar multiplications run on E' and return to E with phihat; keys and signatures are unchanged.
 * ed_pt also holds points of E' (extended coordinates). */
typedef struct { fp2 ypx, ymx, xy2d; } e2_niels;     /* affine point of E': (y + x, y - x, 2 D x y) */
typedef struct { fp2 YpX, YmX, Z, T2d; } e2_cached;  /* projective point of E': (Y + X, Y - X, Z, 2 D T) */
void ed_phi(ed_pt *r, const ed_pt *p);               /* E -> E', any Z */
void ed_phihat(ed_pt *r, const ed_pt *p);            /* E' -> E, for points of odd order */

void ed_identity(ed_pt *r);
void ed_from_affine(ed_pt *r, const fp2 *x, const fp2 *y);
void ed_to_cached(ed_cached *r, const ed_pt *p);
void ed_dbl(ed_pt *r, const ed_pt *p);
void ed_madd(ed_pt *r, const ed_pt *p, const ed_pre *q);
void ed_add(ed_pt *r, const ed_pt *p, const ed_cached *q);
void ed_psi(ed_pt *r, const ed_pt *p);                         /* [lambda], lambda^2 = 2 on the subgroup of order N */
void ed_Psi_affine(ed_pt *r, const fp2 *x, const fp2 *y);      /* [mu], mu^2 = -11 */
void ed_to_affine(fp2 *x, fp2 *y, const ed_pt *p);
int  ed_eq_affine(const ed_pt *p, const fp2 *x, const fp2 *y); /* p == (x, y), projective comparison */
int  ed_on_curve(const fp2 *x, const fp2 *y);
int  ed_in_subgroup_vartime(const fp2 *x, const fp2 *y);       /* on the curve and of order N */

/* Precomputed tables for the table-based verifiers: 256 entries of 192 bytes, entry i = (x, y, d x y) of
 * the sum of the base points B_j over the bits j of i.  Public data, variable time.
 *   ED_TABLE_JOINT     B = (G_0..G_3, -A_0..-A_3)             G_j, A_j = images by 1, psi, Psi, psi o Psi
 *   ED_TABLE_KEY_SPLIT B = (-A_0..-A_3, 2^65 (-A_0)..2^65 (-A_3))
 *   ED_TABLE_G_SPLIT   B = (G_0..G_3, 2^65 G_0..2^65 G_3)     (ax, ay unused) */
#define ED_TABLE_BYTES (256 * 192)
enum { ED_TABLE_JOINT, ED_TABLE_KEY_SPLIT, ED_TABLE_G_SPLIT };
void ed_build_table(uint8_t out[ED_TABLE_BYTES], int kind, const fp2 *ax, const fp2 *ay);

/* [k]G, constant time, k < N.  Signed comb on E' on the precomputed table ED_COMB, then phihat. */
void ed_base_mul(ed_pt *r, const uint64_t k[SC_LIMBS]);
/* [k]P, constant time, k < 2^512, P = (x, y) of order N.  Four-dimensional GLV on E': k/2 mod N is
 * decomposed on (1, lambda, mu, lambda mu) and the 129-bit scalars are recoded with signed digits aligned
 * on the first one: 129 doublings, 130 additions from a table of 8 points; phihat doubles the result. */
void ed_mul(ed_pt *r, const uint64_t k[SC_LIMBS], const fp2 *x, const fp2 *y);
/* [s]G - [h]A, variable time, A affine on E.  Interleaved wNAF on E' on the 8 scalars of the
 * decomposition of s and h/2 mod N, then phihat.  The result is exact for A of order N; for A with a
 * 2-torsion component T it is [s]G - [h](A - T): phihat o phi kills the 2-torsion. */
void ed_double_mul_vartime(ed_pt *r, const uint64_t s[SC_LIMBS], const uint64_t h[SC_LIMBS], const fp2 *ax, const fp2 *ay);
#endif
