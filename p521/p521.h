/* NIST P-521 (secp521r1): key generation, ECDSA, ECDH and a Schnorr signature built as the QtEd
 * signature.  Written with the techniques of the QtEd code (c/src) to compare the two curves at the same
 * security level and at equal effort: see README.md and DECISIONS.md, ADR-024 and after.
 *
 * Encodings: field elements and scalars on 66 bytes, big endian; points as x || y. */
#ifndef P521_H
#define P521_H
#include <stddef.h>
#include <stdint.h>

#define P521_SCALAR_BYTES 66
#define P521_POINT_BYTES 132
#define P521_DIGEST_BYTES 64
#define P521_ECDSA_SIG_BYTES 132            /* r || s */
#define P521_SCHNORR_SIG_BYTES 198          /* R || s */

/* pk = [sk]G.  Returns 0 if sk is not in [1, n-1].  Constant time in sk. */
int p521_pubkey_create(uint8_t pk[P521_POINT_BYTES], const uint8_t sk[P521_SCALAR_BYTES]);
/* 1 if pk is a point of the curve (the group has prime order, there is no subgroup to check) */
int p521_pubkey_is_valid(const uint8_t pk[P521_POINT_BYTES]);

/* ECDSA over a 64-byte digest (SHA-512 of the message, computed by the caller).  The nonce is derived
 * from the key and the digest with Keccak (deterministic, not RFC 6979).  Constant time in sk. */
int p521_ecdsa_sign(uint8_t sig[P521_ECDSA_SIG_BYTES], const uint8_t digest[P521_DIGEST_BYTES],
                    const uint8_t sk[P521_SCALAR_BYTES]);
int p521_ecdsa_verify(const uint8_t sig[P521_ECDSA_SIG_BYTES], const uint8_t digest[P521_DIGEST_BYTES],
                      const uint8_t pk[P521_POINT_BYTES]);

/* out = x coordinate of [sk]P.  Returns 0 if sk or the point is invalid.  Constant time in sk. */
int p521_ecdh(uint8_t out[P521_SCALAR_BYTES], const uint8_t sk[P521_SCALAR_BYTES], const uint8_t pk[P521_POINT_BYTES]);

/* Schnorr signature with the construction of QtEd (c/src/qted.h): a, prefix, r, h derived with the same
 * tagged Keccak calls, R = [r]G, s = r + h a mod n, verification [s]G - [h]A == R. */
typedef struct {
    uint64_t a[9];
    uint8_t prefix[64];
    uint8_t pk[P521_POINT_BYTES];
} p521_keypair;
void p521_schnorr_keypair_create(p521_keypair *kp, const uint8_t seed[32]);
void p521_schnorr_sign(uint8_t sig[P521_SCHNORR_SIG_BYTES], const uint8_t *msg, size_t mlen, const p521_keypair *kp);
int  p521_schnorr_verify(const uint8_t sig[P521_SCHNORR_SIG_BYTES], const uint8_t *msg, size_t mlen,
                         const uint8_t pk[P521_POINT_BYTES]);
#endif
