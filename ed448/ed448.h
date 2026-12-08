/* Ed448 (RFC 8032, pure EdDSA with context) and X448 (RFC 7748).
 *
 * Derived from libdecaf (M. Hamburg, MIT licence): same field representation and the same 4-isogenous
 * twisted curve for the scalar multiplications, with the optimizations of the QtEd code (see README). */
#ifndef ED448_H
#define ED448_H
#include <stddef.h>
#include <stdint.h>

#define ED448_KEY_BYTES 57
#define ED448_SIG_BYTES 114
#define X448_BYTES 56

/* secret key, expanded secret scalar (mod l), prefix and public key; holds secret material, wipe it */
typedef struct { uint64_t s[7]; uint8_t prefix[57]; uint8_t pk[57]; } ed448_keypair;

void ed448_pubkey(uint8_t pk[ED448_KEY_BYTES], const uint8_t sk[ED448_KEY_BYTES]);
void ed448_keypair_create(ed448_keypair *kp, const uint8_t sk[ED448_KEY_BYTES]);
/* ctx: context of at most 255 bytes (NULL, 0 for none); the functions return 0 for a longer context */
int  ed448_sign_keypair(uint8_t sig[ED448_SIG_BYTES], const uint8_t *msg, size_t mlen,
                        const uint8_t *ctx, size_t ctxlen, const ed448_keypair *kp);
int  ed448_sign(uint8_t sig[ED448_SIG_BYTES], const uint8_t *msg, size_t mlen,
                const uint8_t *ctx, size_t ctxlen, const uint8_t sk[ED448_KEY_BYTES]);  /* recomputes the key */
/* [4][S]B = [4]R + [4][k]A, as libdecaf and RFC 8032 5.2.7; S < l, A and R canonical encodings of
 * points with x != 0 (libdecaf and OpenSSL refuse the identity and the point of order 2 too) */
int  ed448_verify(const uint8_t sig[ED448_SIG_BYTES], const uint8_t *msg, size_t mlen,
                  const uint8_t *ctx, size_t ctxlen, const uint8_t pk[ED448_KEY_BYTES]);

/* X448(k, u), constant time in k; returns 0 when the result is zero (u of small order) */
int  x448(uint8_t out[X448_BYTES], const uint8_t k[X448_BYTES], const uint8_t u[X448_BYTES]);
void x448_pubkey(uint8_t out[X448_BYTES], const uint8_t k[X448_BYTES]);

/* for the tests: [k]B encoded, k below l (57 bytes, little endian) */
void ed448_base_mul_encode(uint8_t out[ED448_KEY_BYTES], const uint8_t k[ED448_KEY_BYTES]);
#endif
