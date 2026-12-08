#include "keccak.h"
#include <string.h>

#define ROL(x, n) (((x) << (n)) | ((x) >> (64 - (n))))

static const uint64_t RC[24] = {
    0x0000000000000001ULL, 0x0000000000008082ULL, 0x800000000000808aULL, 0x8000000080008000ULL,
    0x000000000000808bULL, 0x0000000080000001ULL, 0x8000000080008081ULL, 0x8000000000008009ULL,
    0x000000000000008aULL, 0x0000000000000088ULL, 0x0000000080008009ULL, 0x000000008000000aULL,
    0x000000008000808bULL, 0x800000000000008bULL, 0x8000000000008089ULL, 0x8000000000008003ULL,
    0x8000000000008002ULL, 0x8000000000000080ULL, 0x000000000000800aULL, 0x800000008000000aULL,
    0x8000000080008081ULL, 0x8000000000008080ULL, 0x0000000080000001ULL, 0x8000000080008008ULL};
/* One round on 25 local lanes, a[x + 5y]; generated from the rho offsets and the pi permutation. */
static void keccak_f(uint64_t s[25])
{
    uint64_t a00, a01, a02, a03, a04, a05, a06, a07, a08, a09, a10, a11, a12, a13, a14, a15, a16, a17, a18, a19, a20, a21, a22, a23, a24;
    uint64_t b00, b01, b02, b03, b04, b05, b06, b07, b08, b09, b10, b11, b12, b13, b14, b15, b16, b17, b18, b19, b20, b21, b22, b23, b24;
    uint64_t c0, c1, c2, c3, c4, d0, d1, d2, d3, d4;
    a00 = s[0];
    a01 = s[1];
    a02 = s[2];
    a03 = s[3];
    a04 = s[4];
    a05 = s[5];
    a06 = s[6];
    a07 = s[7];
    a08 = s[8];
    a09 = s[9];
    a10 = s[10];
    a11 = s[11];
    a12 = s[12];
    a13 = s[13];
    a14 = s[14];
    a15 = s[15];
    a16 = s[16];
    a17 = s[17];
    a18 = s[18];
    a19 = s[19];
    a20 = s[20];
    a21 = s[21];
    a22 = s[22];
    a23 = s[23];
    a24 = s[24];
    for (int r = 0; r < 24; r++) {
        /* theta */
        c0 = a00 ^ a05 ^ a10 ^ a15 ^ a20;
        c1 = a01 ^ a06 ^ a11 ^ a16 ^ a21;
        c2 = a02 ^ a07 ^ a12 ^ a17 ^ a22;
        c3 = a03 ^ a08 ^ a13 ^ a18 ^ a23;
        c4 = a04 ^ a09 ^ a14 ^ a19 ^ a24;
        d0 = c4 ^ ROL(c1, 1);
        d1 = c0 ^ ROL(c2, 1);
        d2 = c1 ^ ROL(c3, 1);
        d3 = c2 ^ ROL(c4, 1);
        d4 = c3 ^ ROL(c0, 1);
        /* rho, pi: b[y][2x + 3y] = rol(a[x][y] ^ d[x], r[x][y]) */
        b00 = a00 ^ d0;
        b16 = ROL(a05 ^ d0, 36);
        b07 = ROL(a10 ^ d0, 3);
        b23 = ROL(a15 ^ d0, 41);
        b14 = ROL(a20 ^ d0, 18);
        b10 = ROL(a01 ^ d1, 1);
        b01 = ROL(a06 ^ d1, 44);
        b17 = ROL(a11 ^ d1, 10);
        b08 = ROL(a16 ^ d1, 45);
        b24 = ROL(a21 ^ d1, 2);
        b20 = ROL(a02 ^ d2, 62);
        b11 = ROL(a07 ^ d2, 6);
        b02 = ROL(a12 ^ d2, 43);
        b18 = ROL(a17 ^ d2, 15);
        b09 = ROL(a22 ^ d2, 61);
        b05 = ROL(a03 ^ d3, 28);
        b21 = ROL(a08 ^ d3, 55);
        b12 = ROL(a13 ^ d3, 25);
        b03 = ROL(a18 ^ d3, 21);
        b19 = ROL(a23 ^ d3, 56);
        b15 = ROL(a04 ^ d4, 27);
        b06 = ROL(a09 ^ d4, 20);
        b22 = ROL(a14 ^ d4, 39);
        b13 = ROL(a19 ^ d4, 8);
        b04 = ROL(a24 ^ d4, 14);
        /* chi, iota */
        a00 = b00 ^ (~b01 & b02);
        a01 = b01 ^ (~b02 & b03);
        a02 = b02 ^ (~b03 & b04);
        a03 = b03 ^ (~b04 & b00);
        a04 = b04 ^ (~b00 & b01);
        a05 = b05 ^ (~b06 & b07);
        a06 = b06 ^ (~b07 & b08);
        a07 = b07 ^ (~b08 & b09);
        a08 = b08 ^ (~b09 & b05);
        a09 = b09 ^ (~b05 & b06);
        a10 = b10 ^ (~b11 & b12);
        a11 = b11 ^ (~b12 & b13);
        a12 = b12 ^ (~b13 & b14);
        a13 = b13 ^ (~b14 & b10);
        a14 = b14 ^ (~b10 & b11);
        a15 = b15 ^ (~b16 & b17);
        a16 = b16 ^ (~b17 & b18);
        a17 = b17 ^ (~b18 & b19);
        a18 = b18 ^ (~b19 & b15);
        a19 = b19 ^ (~b15 & b16);
        a20 = b20 ^ (~b21 & b22);
        a21 = b21 ^ (~b22 & b23);
        a22 = b22 ^ (~b23 & b24);
        a23 = b23 ^ (~b24 & b20);
        a24 = b24 ^ (~b20 & b21);
        a00 ^= RC[r];
    }
    s[0] = a00;
    s[1] = a01;
    s[2] = a02;
    s[3] = a03;
    s[4] = a04;
    s[5] = a05;
    s[6] = a06;
    s[7] = a07;
    s[8] = a08;
    s[9] = a09;
    s[10] = a10;
    s[11] = a11;
    s[12] = a12;
    s[13] = a13;
    s[14] = a14;
    s[15] = a15;
    s[16] = a16;
    s[17] = a17;
    s[18] = a18;
    s[19] = a19;
    s[20] = a20;
    s[21] = a21;
    s[22] = a22;
    s[23] = a23;
    s[24] = a24;
}

static void absorb_block(keccak256_ctx *c, const uint8_t *b)
{
    for (int i = 0; i < 17; i++) {
        uint64_t w = 0;
        for (int j = 0; j < 8; j++) w |= (uint64_t)b[8 * i + j] << (8 * j);
        c->s[i] ^= w;
    }
    keccak_f(c->s);
}

void keccak256_init(keccak256_ctx *c) { memset(c, 0, sizeof *c); }

void keccak256_update(keccak256_ctx *c, const uint8_t *in, size_t n)
{
    while (n) {
        size_t take = 136 - c->len;
        if (take > n) take = n;
        memcpy(c->buf + c->len, in, take);
        c->len += take; in += take; n -= take;
        if (c->len == 136) { absorb_block(c, c->buf); c->len = 0; }
    }
}

void keccak256_final(keccak256_ctx *c, uint8_t out[32])
{
    memset(c->buf + c->len, 0, 136 - c->len);
    c->buf[c->len] ^= 0x01;
    c->buf[135] ^= 0x80;
    absorb_block(c, c->buf);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 8; j++) out[8 * i + j] = (uint8_t)(c->s[i] >> (8 * j));
    memset(c, 0, sizeof *c);
}

/* SHAKE256 (FIPS 202): same rate as Keccak-256, padding 0x1f; one squeezed block, outlen <= 136 */
void shake256_final(shake256_ctx *c, uint8_t *out, size_t outlen)
{
    memset(c->buf + c->len, 0, 136 - c->len);
    c->buf[c->len] ^= 0x1f;
    c->buf[135] ^= 0x80;
    absorb_block(c, c->buf);
    for (size_t i = 0; i < outlen; i++) out[i] = (uint8_t)(c->s[i >> 3] >> (8 * (i & 7)));
    memset(c, 0, sizeof *c);
}

/* ------------------------------------------------------------------ several tagged hashes
 * out[32 i] = keccak256((tag + i) || d1 || d2 || d3) for i < count <= 4: the form of every hash of the
 * signature scheme.  The messages have the same length, so the four sponges advance together. */
void keccak256_tagged_ref(uint8_t *out, int count, uint8_t tag, const uint8_t *d1, size_t n1,
                          const uint8_t *d2, size_t n2, const uint8_t *d3, size_t n3)
{
    for (int i = 0; i < count; i++) {
        keccak256_ctx c;
        uint8_t t = (uint8_t)(tag + i);
        keccak256_init(&c);
        keccak256_update(&c, &t, 1);
        if (n1) keccak256_update(&c, d1, n1);
        if (n2) keccak256_update(&c, d2, n2);
        if (n3) keccak256_update(&c, d3, n3);
        keccak256_final(&c, out + 32 * i);
    }
}

#if defined(__x86_64__) && defined(__GNUC__) && !defined(QTED_KECCAK_PORTABLE)
#include <immintrin.h>
#define K4_ROL(v, n) _mm256_or_si256(_mm256_slli_epi64(v, n), _mm256_srli_epi64(v, 64 - (n)))

/* Keccak-f[1600] on four states, one per 64-bit lane of the vectors */
__attribute__((target("avx2")))
static void keccak_f_x4(__m256i s[25])
{
    __m256i a0 = s[0], a1 = s[1], a2 = s[2], a3 = s[3], a4 = s[4], a5 = s[5], a6 = s[6], a7 = s[7], a8 = s[8], a9 = s[9];
    __m256i a10 = s[10], a11 = s[11], a12 = s[12], a13 = s[13], a14 = s[14], a15 = s[15], a16 = s[16], a17 = s[17];
    __m256i a18 = s[18], a19 = s[19], a20 = s[20], a21 = s[21], a22 = s[22], a23 = s[23], a24 = s[24];
    __m256i b0, b1, b2, b3, b4, b5, b6, b7, b8, b9, b10, b11, b12, b13, b14, b15, b16, b17, b18, b19, b20, b21, b22, b23, b24;
    __m256i c0, c1, c2, c3, c4, d0, d1, d2, d3, d4;
    for (int round = 0; round < 24; round++) {
        /* theta */
        c0 = _mm256_xor_si256(_mm256_xor_si256(_mm256_xor_si256(a0, a5), _mm256_xor_si256(a10, a15)), a20);
        c1 = _mm256_xor_si256(_mm256_xor_si256(_mm256_xor_si256(a1, a6), _mm256_xor_si256(a11, a16)), a21);
        c2 = _mm256_xor_si256(_mm256_xor_si256(_mm256_xor_si256(a2, a7), _mm256_xor_si256(a12, a17)), a22);
        c3 = _mm256_xor_si256(_mm256_xor_si256(_mm256_xor_si256(a3, a8), _mm256_xor_si256(a13, a18)), a23);
        c4 = _mm256_xor_si256(_mm256_xor_si256(_mm256_xor_si256(a4, a9), _mm256_xor_si256(a14, a19)), a24);
        d0 = _mm256_xor_si256(c4, K4_ROL(c1, 1));
        d1 = _mm256_xor_si256(c0, K4_ROL(c2, 1));
        d2 = _mm256_xor_si256(c1, K4_ROL(c3, 1));
        d3 = _mm256_xor_si256(c2, K4_ROL(c4, 1));
        d4 = _mm256_xor_si256(c3, K4_ROL(c0, 1));
        /* rho and pi */
        b0 = _mm256_xor_si256(a0, d0);
        b10 = K4_ROL(_mm256_xor_si256(a1, d1), 1);
        b20 = K4_ROL(_mm256_xor_si256(a2, d2), 62);
        b5 = K4_ROL(_mm256_xor_si256(a3, d3), 28);
        b15 = K4_ROL(_mm256_xor_si256(a4, d4), 27);
        b16 = K4_ROL(_mm256_xor_si256(a5, d0), 36);
        b1 = K4_ROL(_mm256_xor_si256(a6, d1), 44);
        b11 = K4_ROL(_mm256_xor_si256(a7, d2), 6);
        b21 = K4_ROL(_mm256_xor_si256(a8, d3), 55);
        b6 = K4_ROL(_mm256_xor_si256(a9, d4), 20);
        b7 = K4_ROL(_mm256_xor_si256(a10, d0), 3);
        b17 = K4_ROL(_mm256_xor_si256(a11, d1), 10);
        b2 = K4_ROL(_mm256_xor_si256(a12, d2), 43);
        b12 = K4_ROL(_mm256_xor_si256(a13, d3), 25);
        b22 = K4_ROL(_mm256_xor_si256(a14, d4), 39);
        b23 = K4_ROL(_mm256_xor_si256(a15, d0), 41);
        b8 = K4_ROL(_mm256_xor_si256(a16, d1), 45);
        b18 = K4_ROL(_mm256_xor_si256(a17, d2), 15);
        b3 = K4_ROL(_mm256_xor_si256(a18, d3), 21);
        b13 = K4_ROL(_mm256_xor_si256(a19, d4), 8);
        b14 = K4_ROL(_mm256_xor_si256(a20, d0), 18);
        b24 = K4_ROL(_mm256_xor_si256(a21, d1), 2);
        b9 = K4_ROL(_mm256_xor_si256(a22, d2), 61);
        b19 = K4_ROL(_mm256_xor_si256(a23, d3), 56);
        b4 = K4_ROL(_mm256_xor_si256(a24, d4), 14);
        /* chi and iota */
        a0 = _mm256_xor_si256(b0, _mm256_andnot_si256(b1, b2));
        a1 = _mm256_xor_si256(b1, _mm256_andnot_si256(b2, b3));
        a2 = _mm256_xor_si256(b2, _mm256_andnot_si256(b3, b4));
        a3 = _mm256_xor_si256(b3, _mm256_andnot_si256(b4, b0));
        a4 = _mm256_xor_si256(b4, _mm256_andnot_si256(b0, b1));
        a5 = _mm256_xor_si256(b5, _mm256_andnot_si256(b6, b7));
        a6 = _mm256_xor_si256(b6, _mm256_andnot_si256(b7, b8));
        a7 = _mm256_xor_si256(b7, _mm256_andnot_si256(b8, b9));
        a8 = _mm256_xor_si256(b8, _mm256_andnot_si256(b9, b5));
        a9 = _mm256_xor_si256(b9, _mm256_andnot_si256(b5, b6));
        a10 = _mm256_xor_si256(b10, _mm256_andnot_si256(b11, b12));
        a11 = _mm256_xor_si256(b11, _mm256_andnot_si256(b12, b13));
        a12 = _mm256_xor_si256(b12, _mm256_andnot_si256(b13, b14));
        a13 = _mm256_xor_si256(b13, _mm256_andnot_si256(b14, b10));
        a14 = _mm256_xor_si256(b14, _mm256_andnot_si256(b10, b11));
        a15 = _mm256_xor_si256(b15, _mm256_andnot_si256(b16, b17));
        a16 = _mm256_xor_si256(b16, _mm256_andnot_si256(b17, b18));
        a17 = _mm256_xor_si256(b17, _mm256_andnot_si256(b18, b19));
        a18 = _mm256_xor_si256(b18, _mm256_andnot_si256(b19, b15));
        a19 = _mm256_xor_si256(b19, _mm256_andnot_si256(b15, b16));
        a20 = _mm256_xor_si256(b20, _mm256_andnot_si256(b21, b22));
        a21 = _mm256_xor_si256(b21, _mm256_andnot_si256(b22, b23));
        a22 = _mm256_xor_si256(b22, _mm256_andnot_si256(b23, b24));
        a23 = _mm256_xor_si256(b23, _mm256_andnot_si256(b24, b20));
        a24 = _mm256_xor_si256(b24, _mm256_andnot_si256(b20, b21));
        a0 = _mm256_xor_si256(a0, _mm256_set1_epi64x((long long)RC[round]));
    }
    s[0] = a0; s[1] = a1; s[2] = a2; s[3] = a3; s[4] = a4; s[5] = a5; s[6] = a6; s[7] = a7; s[8] = a8; s[9] = a9;
    s[10] = a10; s[11] = a11; s[12] = a12; s[13] = a13; s[14] = a14; s[15] = a15; s[16] = a16; s[17] = a17;
    s[18] = a18; s[19] = a19; s[20] = a20; s[21] = a21; s[22] = a22; s[23] = a23; s[24] = a24;
}

__attribute__((target("avx2")))
static void keccak256_tagged_x4(uint8_t *out, int count, uint8_t tag, const uint8_t *d1, size_t n1,
                                const uint8_t *d2, size_t n2, const uint8_t *d3, size_t n3)
{
    __m256i s[25];
    uint8_t blk[136];
    uint64_t lanes[4];
    const size_t total = 1 + n1 + n2 + n3;               /* byte 0 of the message is the tag */
    size_t pos = 0;
    int last = 0;
    volatile uint8_t *w;

    for (int i = 0; i < 25; i++) s[i] = _mm256_setzero_si256();
    /* the tags differ, everything else is common: they are added to the first lane of the first block */
    s[0] = _mm256_set_epi64x((uint8_t)(tag + 3), (uint8_t)(tag + 2), (uint8_t)(tag + 1), tag);
    while (!last) {
        size_t fill = 0;
        while (fill < 136 && pos < total) {
            size_t off, avail, take;
            const uint8_t *src;
            if (pos == 0) { blk[fill++] = 0; pos = 1; continue; }
            off = pos - 1;
            if (off < n1) { src = d1 + off; avail = n1 - off; }
            else if (off < n1 + n2) { src = d2 + (off - n1); avail = n1 + n2 - off; }
            else { src = d3 + (off - n1 - n2); avail = total - pos; }
            take = avail < 136 - fill ? avail : 136 - fill;
            memcpy(blk + fill, src, take);
            fill += take; pos += take;
        }
        if (fill < 136) {
            memset(blk + fill, 0, 136 - fill);
            blk[fill] ^= 0x01; blk[135] ^= 0x80;
            last = 1;
        }
        for (int i = 0; i < 17; i++) {
            uint64_t v;
            memcpy(&v, blk + 8 * i, 8);
            s[i] = _mm256_xor_si256(s[i], _mm256_set1_epi64x((long long)v));
        }
        keccak_f_x4(s);
    }
    for (int j = 0; j < 4; j++) {
        _mm256_storeu_si256((__m256i *)lanes, s[j]);
        for (int i = 0; i < count; i++) memcpy(out + 32 * i + 8 * j, &lanes[i], 8);
    }
    w = (volatile uint8_t *)s;    for (size_t i = 0; i < sizeof s; i++) w[i] = 0;
    w = (volatile uint8_t *)blk;  for (size_t i = 0; i < sizeof blk; i++) w[i] = 0;
    w = (volatile uint8_t *)lanes; for (size_t i = 0; i < sizeof lanes; i++) w[i] = 0;
}

void keccak256_tagged(uint8_t *out, int count, uint8_t tag, const uint8_t *d1, size_t n1,
                      const uint8_t *d2, size_t n2, const uint8_t *d3, size_t n3)
{
    if (count >= 2 && count <= 4 && __builtin_cpu_supports("avx2")) keccak256_tagged_x4(out, count, tag, d1, n1, d2, n2, d3, n3);
    else keccak256_tagged_ref(out, count, tag, d1, n1, d2, n2, d3, n3);
}
#else
void keccak256_tagged(uint8_t *out, int count, uint8_t tag, const uint8_t *d1, size_t n1,
                      const uint8_t *d2, size_t n2, const uint8_t *d3, size_t n3)
{
    keccak256_tagged_ref(out, count, tag, d1, n1, d2, n2, d3, n3);
}
#endif
