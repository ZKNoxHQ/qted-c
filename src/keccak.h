/* Keccak-256 with the original padding (0x01), as used by the EVM. */
#ifndef QTED_KECCAK_H
#define QTED_KECCAK_H
#include <stddef.h>
#include <stdint.h>

typedef struct { uint64_t s[25]; uint8_t buf[136]; size_t len; } keccak256_ctx;

void keccak256_init(keccak256_ctx *c);
void keccak256_update(keccak256_ctx *c, const uint8_t *in, size_t n);
void keccak256_final(keccak256_ctx *c, uint8_t out[32]);

/* SHAKE256 with a single output block (outlen <= 136 bytes), for Ed448 */
typedef keccak256_ctx shake256_ctx;
#define shake256_init keccak256_init
#define shake256_update keccak256_update
void shake256_final(shake256_ctx *c, uint8_t *out, size_t outlen);

/* out[32 i] = keccak256((tag + i) || d1 || d2 || d3) for i < count; the hashes are computed four at a
 * time with AVX2 when the processor has it (count from 2 to 4).  The _ref variant computes them one
 * after the other and is the reference of the tests. */
void keccak256_tagged(uint8_t *out, int count, uint8_t tag, const uint8_t *d1, size_t n1,
                      const uint8_t *d2, size_t n2, const uint8_t *d3, size_t n3);
void keccak256_tagged_ref(uint8_t *out, int count, uint8_t tag, const uint8_t *d1, size_t n1,
                          const uint8_t *d2, size_t n2, const uint8_t *d3, size_t n3);
#endif
