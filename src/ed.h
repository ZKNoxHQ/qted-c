/* QtEd: twisted Edwards curve  sqrt(2) x^2 + y^2 = 1 + d x^2 y^2  over F_p2, p = 2^255 - 19
 * (Bernard, Dubois, Masson, ePrint 2018/305).  Extended coordinates (X : Y : Z : T), T = XY/Z. */
#ifndef QTED_ED_H
#define QTED_ED_H
#include "fp2.h"
#include "sc.h"

typedef struct { fp2 X, Y, Z, T; } ed_pt;
typedef struct { fp2 x, y, dt; } ed_pre;         /* affine point with dt = d x y */
typedef struct { fp2 X, Y, Z, dT; } ed_cached;   /* projective point with dT = d T */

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

/* [k]G, constant time, k < N.  Signed comb on the precomputed table ED_COMB. */
void ed_base_mul(ed_pt *r, const uint64_t k[SC_LIMBS]);
/* [k]P, constant time, k < 2^512, P = (x, y) of order N.  Four-dimensional GLV: k is decomposed on
 * (1, lambda, mu, lambda mu) and the 129-bit scalars are recoded with signed digits aligned on the
 * first one: 129 doublings, 130 additions from a table of 8 points. */
void ed_mul(ed_pt *r, const uint64_t k[SC_LIMBS], const fp2 *x, const fp2 *y);
/* [s]G - [h]A, variable time, A affine of order N.  Interleaved wNAF on the 8 scalars of the decomposition. */
void ed_double_mul_vartime(ed_pt *r, const uint64_t s[SC_LIMBS], const uint64_t h[SC_LIMBS], const fp2 *ax, const fp2 *ay);
#endif
