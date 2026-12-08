/* Scalars modulo N (508-bit prime order) as eight 64-bit little-endian limbs, and the
 * 4-dimensional GLV decomposition.  Constant time unless the name says vartime. */
#ifndef QTED_SC_H
#define QTED_SC_H
#include <stdint.h>

#define SC_LIMBS 8
#define SC_MINI_LIMBS 3                 /* mini-scalars are < 2^129 */
#define SC_MINI_BITS 129

void sc_frombytes(uint64_t r[SC_LIMBS], const uint8_t in[64]);               /* big endian, no reduction */
void sc_tobytes(uint8_t out[64], const uint64_t a[SC_LIMBS]);
void sc_reduce_bytes(uint64_t r[SC_LIMBS], const uint8_t *in, int nbytes);   /* big endian, nbytes in {64, 128}; r = in mod N */
void sc_muladd(uint64_t r[SC_LIMBS], const uint64_t a[SC_LIMBS], const uint64_t b[SC_LIMBS], const uint64_t c[SC_LIMBS]); /* a*b + c mod N */
int  sc_is_canonical_vartime(const uint64_t a[SC_LIMBS]);                    /* a < N */
/* e = (a + c)/2 mod N for a < N, c < N: with c = (2^n - 1) mod N, the n bits e_i of e give the signed digits
 * d_i = 2 e_i - 1 of a, a = sum d_i 2^i mod N (recoding of the fixed-base comb) */
void sc_comb_recode(uint64_t e[SC_LIMBS], const uint64_t a[SC_LIMBS], const uint64_t c[SC_LIMBS]);
/* a < 2^512 -> k[0..3] in [0, 2^129) with a = k0 + k1 lambda + k2 mu + k3 lambda mu (mod N) */
void sc_decompose(uint64_t k[4][SC_MINI_LIMBS], const uint64_t a[SC_LIMBS]);
/* r = a / 2 mod N as an integer below 2^512: (a + (a odd) N) / 2, for any a < 2^512, constant time */
void sc_half(uint64_t r[SC_LIMBS], const uint64_t a[SC_LIMBS]);
#endif
