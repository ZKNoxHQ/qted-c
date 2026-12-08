/* QtEd signatures: EdDSA-style Schnorr signatures on the four-dimensional GLV curve of
 * Bernard, Dubois, Masson (ePrint 2018/305), with a Keccak-256 based challenge so that the
 * verifier is cheap on the EVM.
 *
 *   secret key   32-byte seed
 *   public key   A = [a]G, 128 bytes: x || y, each coordinate a0 || a1 (32-byte big endian), x = a0 + a1 sqrt(2)
 *   signature    R || s, 192 bytes: R = [r]G as above, s = r + h a mod N on 64 bytes big endian
 *   challenge    h = keccak256(0x00 || R || A || M) || keccak256(0x01 || R || A || M), a 512-bit integer
 */
#ifndef QTED_H
#define QTED_H
#include <stddef.h>
#include <stdint.h>

#define QTED_SEED_BYTES 32
#define QTED_PK_BYTES 128
#define QTED_SIG_BYTES 192
#define QTED_TABLE_BYTES 49152

void qted_keygen(uint8_t pk[QTED_PK_BYTES], const uint8_t seed[QTED_SEED_BYTES]);
void qted_sign(uint8_t sig[QTED_SIG_BYTES], const uint8_t *msg, size_t mlen, const uint8_t seed[QTED_SEED_BYTES]);

/* Expanded secret key: the secret scalar, the nonce prefix and the public key, all derived from the seed.
 * qted_sign recomputes it at each call (one more fixed-base multiplication); a signer that keeps the
 * keypair pays for it once.  Secret material: wipe it when done. */
typedef struct {
    uint64_t a[8];
    uint8_t prefix[64];
    uint8_t pk[QTED_PK_BYTES];
} qted_keypair;
void qted_keypair_create(qted_keypair *kp, const uint8_t seed[QTED_SEED_BYTES]);
void qted_sign_keypair(uint8_t sig[QTED_SIG_BYTES], const uint8_t *msg, size_t mlen, const qted_keypair *kp);

/* out = [k]P for a scalar k (64 bytes big endian, any value) and a point P of order N: the variable-base
 * multiplication with the four-dimensional decomposition, constant time in k.  Returns 0, and writes
 * nothing, if P is not a valid public key.  A building block (key agreement), not used by the signatures. */
int qted_point_mul(uint8_t out[QTED_PK_BYTES], const uint8_t k[64], const uint8_t point[QTED_PK_BYTES]);
/* 1 if the signature is valid, 0 otherwise.  Variable time (public data only). */
int qted_verify(const uint8_t sig[QTED_SIG_BYTES], const uint8_t *msg, size_t mlen, const uint8_t pk[QTED_PK_BYTES]);
/* 1 if pk is a canonical encoding of a point of order N.  To be called once when a key is registered. */
int qted_pk_is_valid(const uint8_t pk[QTED_PK_BYTES]);

/* Precomputed tables of the on-chain verifiers for a known public key (256 entries of 192 bytes).
 * qted_table8:   joint table of QtEdVerifierT8  (G and -A, their images by psi, Psi, psi o Psi)
 * qted_table16:  key table of QtEdVerifierT16   (-A, its images, and their multiples by 2^65)
 * qted_gtable16: constant G table of QtEdVerifierT16
 * The first two return 0, and write nothing, if pk is not a valid public key. */
int qted_table8(uint8_t table[QTED_TABLE_BYTES], const uint8_t pk[QTED_PK_BYTES]);
int qted_table16(uint8_t table[QTED_TABLE_BYTES], const uint8_t pk[QTED_PK_BYTES]);
void qted_gtable16(uint8_t table[QTED_TABLE_BYTES]);
#endif
