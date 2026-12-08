/* NIST P-521: field and scalar helpers, group law, scalar multiplications and signature schemes.
 *
 *   field        nine limbs of 58 bits, lazy reduction, Granger-Scott multiplication (fe.h)
 *   inversions   Bernstein-Yang divsteps on nine signed limbs of 62 bits, modulo p and modulo n
 *   group        Jacobian coordinates, a = -3: doubling 3M + 5S, mixed addition 7M + 4S
 *   [k]G         signed comb, digits +-1, constant-time lookups
 *   [k]P         regular signed windows of 5 bits on odd multiples in affine form, constant time
 *   [u]G + [v]Q  interleaved wNAF, variable time
 *
 * The Jacobian addition is incomplete.  In the two constant-time multiplications no addition can meet
 * P = +-Q except for a handful of scalars (found by ref/p521.py for the comb, k = 0 mod n otherwise);
 * such an event leaves Z = 0 until the end, where it is detected and the multiplication is redone by a
 * variable-time double-and-add. */
#include "p521_internal.h"
#include "p521_constants.h"
#include "../src/keccak.h"
#include <string.h>

typedef unsigned __int128 u128;
typedef __int128 i128;

#if defined(QTED_CT_TEST)
#include <valgrind/memcheck.h>
#define DECLASSIFY(p, n) VALGRIND_MAKE_MEM_DEFINED(p, n)
#else
#define DECLASSIFY(p, n) ((void)0)
#endif

int p521_fallback_count = 0;

static const fe FE_ONE = {{1, 0, 0, 0, 0, 0, 0, 0, 0}};
static const fe FE_ZERO = {{0, 0, 0, 0, 0, 0, 0, 0, 0}};

static void wipe(void *p, size_t n)
{
    volatile uint8_t *v = (volatile uint8_t *)p;
    while (n--) *v++ = 0;
}

/* the compiler must not turn a mask back into a branch */
static inline uint64_t barrier(uint64_t x)
{
#if defined(__GNUC__)
    __asm__("" : "+r"(x));
#endif
    return x;
}

/* ------------------------------------------------------------------ inversion modulo p and modulo n
 * Bernstein-Yang divsteps ("safegcd"), constant time.  The state (f, g) starts at (modulus, x); a batch
 * of 62 divsteps is computed on the low words as a 2x2 matrix, then applied to (f, g) and to (d, e).
 * Theorem 11.2 of the paper gives (49 d + 57)/17 = 1505 divsteps for 521-bit inputs: 25 batches. */
typedef struct { int64_t v[9]; } s62;
typedef struct { int64_t u, v, q, r; } mat62;
typedef struct { int64_t m[9]; uint64_t minv; } modinfo;         /* modulus in limbs of 62 bits, modulus^-1 mod 2^62 */
#define M62 ((int64_t)(UINT64_MAX >> 2))
#define MODINV_BATCHES 25
_Static_assert((-1 >> 1) == -1, "arithmetic right shift of negative values");

static const modinfo MOD_P = {{-1, 0, 0, 0, 0, 0, 0, 0, (int64_t)1 << 25}, (uint64_t)M62};   /* p = -1 + 2^25 2^496 */
static const modinfo MOD_N = {{P521_N62_LIMBS}, P521_NINV62};

/* 62 divsteps; t (f, g) = 2^62 (f', g'); eta = -delta */
static int64_t divsteps62(int64_t eta, uint64_t f0, uint64_t g0, mat62 *t)
{
    uint64_t u = 1, v = 0, q = 0, r = 1, f = f0, g = g0, x, y, z, m1, m2;
    for (int i = 0; i < 62; i++) {
        m1 = barrier((uint64_t)(eta >> 63));                  /* delta > 0 */
        m2 = barrier((uint64_t)0 - (g & 1));                  /* g odd */
        x = (f ^ m1) - m1; y = (u ^ m1) - m1; z = (v ^ m1) - m1;
        g += x & m2; q += y & m2; r += z & m2;                /* g <- g -+ f when g is odd */
        m1 &= m2;
        eta = (int64_t)(((uint64_t)eta ^ m1) - (m1 + 1));     /* -eta - 1 on a swap, eta - 1 otherwise */
        f += g & m1; u += q & m1; v += r & m1;                /* f <- old g on a swap */
        g >>= 1; u <<= 1; v <<= 1;
    }
    t->u = (int64_t)u; t->v = (int64_t)v; t->q = (int64_t)q; t->r = (int64_t)r;
    return eta;
}

/* (d, e) <- t (d, e) / 2^62 modulo the modulus, both kept in (-2 modulus, modulus) */
static void update_de(s62 *d, s62 *e, const mat62 *t, const modinfo *mi)
{
    const int64_t u = t->u, v = t->v, q = t->q, r = t->r;
    const int64_t sd = d->v[8] >> 63, se = e->v[8] >> 63;
    int64_t md = (u & sd) + (v & se), me = (q & sd) + (r & se);
    i128 cd = (i128)u * d->v[0] + (i128)v * e->v[0];
    i128 ce = (i128)q * d->v[0] + (i128)r * e->v[0];
    /* multiples of the modulus that make the low 62 bits vanish */
    md -= (int64_t)((mi->minv * (uint64_t)cd + (uint64_t)md) & (uint64_t)M62);
    me -= (int64_t)((mi->minv * (uint64_t)ce + (uint64_t)me) & (uint64_t)M62);
    cd += (i128)mi->m[0] * md; ce += (i128)mi->m[0] * me;
    cd >>= 62; ce >>= 62;
    for (int i = 1; i < 9; i++) {
        cd += (i128)u * d->v[i] + (i128)v * e->v[i] + (i128)mi->m[i] * md;
        ce += (i128)q * d->v[i] + (i128)r * e->v[i] + (i128)mi->m[i] * me;
        d->v[i - 1] = (int64_t)cd & M62; cd >>= 62;
        e->v[i - 1] = (int64_t)ce & M62; ce >>= 62;
    }
    d->v[8] = (int64_t)cd; e->v[8] = (int64_t)ce;
}

/* (f, g) <- t (f, g) / 2^62, exact */
static void update_fg(s62 *f, s62 *g, const mat62 *t)
{
    const int64_t u = t->u, v = t->v, q = t->q, r = t->r;
    i128 cf = (i128)u * f->v[0] + (i128)v * g->v[0];
    i128 cg = (i128)q * f->v[0] + (i128)r * g->v[0];
    cf >>= 62; cg >>= 62;
    for (int i = 1; i < 9; i++) {
        cf += (i128)u * f->v[i] + (i128)v * g->v[i];
        cg += (i128)q * f->v[i] + (i128)r * g->v[i];
        f->v[i - 1] = (int64_t)cf & M62; cf >>= 62;
        g->v[i - 1] = (int64_t)cg & M62; cg >>= 62;
    }
    f->v[8] = (int64_t)cf; g->v[8] = (int64_t)cg;
}

/* out = in^-1 modulo the modulus (0 for 0); in below the modulus, 64-bit words */
static void modinv(uint64_t out[9], const uint64_t in[9], const modinfo *mi)
{
    s62 d = {{0}}, e = {{1}}, f, g;
    mat62 t;
    int64_t eta = -1, r[9], m;

    for (int i = 0; i < 9; i++) {
        unsigned bit = 62 * (unsigned)i, j = bit >> 6, s = bit & 63;
        uint64_t x = in[j] >> s;
        if (s > 2 && j + 1 < 9) x |= in[j + 1] << (64 - s);
        g.v[i] = (int64_t)(x & (uint64_t)M62);
        f.v[i] = mi->m[i];
    }
    for (int i = 0; i < MODINV_BATCHES; i++) {
        eta = divsteps62(eta, (uint64_t)f.v[0], (uint64_t)g.v[0], &t);
        update_de(&d, &e, &t, mi);
        update_fg(&f, &g, &t);
    }
    /* g = 0 and f = +-1 (f = +-modulus when in = 0): the inverse is d times the sign of f.
     * d in (-2 modulus, modulus): add the modulus when negative, negate when f < 0, carry, add again. */
    for (int i = 0; i < 9; i++) r[i] = d.v[i];
    m = (int64_t)barrier((uint64_t)(r[8] >> 63));
    for (int i = 0; i < 9; i++) r[i] += mi->m[i] & m;
    m = (int64_t)barrier((uint64_t)(f.v[8] >> 63));
    for (int i = 0; i < 9; i++) r[i] = (r[i] ^ m) - m;
    for (int i = 0; i < 8; i++) { r[i + 1] += r[i] >> 62; r[i] &= M62; }
    m = (int64_t)barrier((uint64_t)(r[8] >> 63));
    for (int i = 0; i < 9; i++) r[i] += mi->m[i] & m;
    for (int i = 0; i < 8; i++) { r[i + 1] += r[i] >> 62; r[i] &= M62; }

    for (int j = 0; j < 9; j++) out[j] = 0;
    for (int i = 0; i < 9; i++) {
        unsigned bit = 62 * (unsigned)i, j = bit >> 6, s = bit & 63;
        out[j] |= (uint64_t)r[i] << s;
        if (s > 2 && j + 1 < 9) out[j + 1] |= (uint64_t)r[i] >> (64 - s);
    }
}

/* ------------------------------------------------------------------ field, outside the inline part */
void p521_fe_canon(fe *o, const fe *a)
{
    uint64_t c;
    *o = *a;
    fe_carry(o); fe_carry(o);                      /* value in [0, p] */
    c = 1;                                         /* c = 1 iff value + 1 >= 2^521, that is value = p */
    for (int i = 0; i < 8; i++) c = (o->v[i] + c) >> 58;
    c = (o->v[8] + c) >> 57;
    o->v[0] += c;
    for (int i = 0; i < 8; i++) { c = o->v[i] >> 58; o->v[i] &= FE_M58; o->v[i + 1] += c; }
    o->v[8] &= FE_M57;
}

void p521_fe_towords(uint64_t w[9], const fe *a)
{
    fe t;
    p521_fe_canon(&t, a);
    for (int j = 0; j < 9; j++) w[j] = 0;
    for (int i = 0; i < 9; i++) {
        unsigned bit = 58 * (unsigned)i, j = bit >> 6, s = bit & 63;
        w[j] |= t.v[i] << s;
        if (s > 6 && j + 1 < 9) w[j + 1] |= t.v[i] >> (64 - s);
    }
}

void p521_fe_fromwords(fe *o, const uint64_t w[9])
{
    for (int i = 0; i < 9; i++) {
        unsigned bit = 58 * (unsigned)i, j = bit >> 6, s = bit & 63;
        uint64_t x = w[j] >> s;
        if (s > 6 && j + 1 < 9) x |= w[j + 1] << (64 - s);
        o->v[i] = x & FE_M58;
    }
}

static void words_tobytes(uint8_t out[66], const uint64_t w[9])
{
    for (int k = 0; k < 66; k++) out[65 - k] = (uint8_t)(w[k >> 3] >> (8 * (k & 7)));
}

static void words_frombytes(uint64_t w[9], const uint8_t *in, size_t n)      /* n <= 72 bytes, big endian */
{
    for (int j = 0; j < 9; j++) w[j] = 0;
    for (size_t k = 0; k < n; k++) w[k >> 3] |= (uint64_t)in[n - 1 - k] << (8 * (k & 7));
}

void p521_fe_tobytes(uint8_t out[66], const fe *a)
{
    uint64_t w[9];
    p521_fe_towords(w, a);
    words_tobytes(out, w);
}

int p521_fe_frombytes(fe *o, const uint8_t in[66])
{
    uint64_t w[9], all = UINT64_MAX;
    words_frombytes(w, in, 66);
    for (int j = 0; j < 8; j++) all &= w[j];
    p521_fe_fromwords(o, w);
    return w[8] < 0x200 && !(w[8] == 0x1ff && all == UINT64_MAX);        /* below 2^521 and not p */
}

uint64_t p521_fe_iszero(const fe *a)
{
    fe t;
    uint64_t x = 0;
    p521_fe_canon(&t, a);
    for (int i = 0; i < 9; i++) x |= t.v[i];
    return 1 ^ ((x | (0 - x)) >> 63);
}

void p521_fe_inv(fe *o, const fe *a)
{
    uint64_t w[9];
    p521_fe_towords(w, a);
    modinv(w, w, &MOD_P);
    p521_fe_fromwords(o, w);
}

static void fe_sqrn(fe *o, const fe *a, int n)
{
    fe_sqr(o, a);
    for (int i = 1; i < n; i++) fe_sqr(o, o);
}

/* a^(p-2) = a^(2^521 - 3) = (a^(2^519 - 1))^4 a */
void p521_fe_inv_fermat(fe *o, const fe *a)
{
    fe x1 = *a, x2, x4, x8, x16, x32, x64, x128, x256, x512, t;
    fe_carry(&x1);
    fe_sqr(&t, &x1); fe_mul(&x2, &t, &x1);
    fe_sqrn(&t, &x2, 2); fe_mul(&x4, &t, &x2);
    fe_sqrn(&t, &x4, 4); fe_mul(&x8, &t, &x4);
    fe_sqrn(&t, &x8, 8); fe_mul(&x16, &t, &x8);
    fe_sqrn(&t, &x16, 16); fe_mul(&x32, &t, &x16);
    fe_sqrn(&t, &x32, 32); fe_mul(&x64, &t, &x32);
    fe_sqrn(&t, &x64, 64); fe_mul(&x128, &t, &x64);
    fe_sqrn(&t, &x128, 128); fe_mul(&x256, &t, &x128);
    fe_sqrn(&t, &x256, 256); fe_mul(&x512, &t, &x256);
    fe_sqrn(&t, &x512, 4); fe_mul(&t, &t, &x4);          /* 2^516 - 1 */
    fe_sqrn(&t, &t, 2); fe_mul(&t, &t, &x2);             /* 2^518 - 1 */
    fe_sqr(&t, &t); fe_mul(&t, &t, &x1);                 /* 2^519 - 1 */
    fe_sqrn(&t, &t, 2); fe_mul(o, &t, &x1);
}

/* ------------------------------------------------------------------ scalars modulo n */
static uint64_t words_sub(uint64_t r[9], const uint64_t a[9], const uint64_t b[9])
{
    uint64_t borrow = 0;
    for (int i = 0; i < 9; i++) {
        u128 d = (u128)a[i] - b[i] - borrow;
        r[i] = (uint64_t)d; borrow = (uint64_t)(d >> 64) & 1;
    }
    return borrow;
}

static void words_cmov(uint64_t r[9], const uint64_t x[9], uint64_t flag)
{
    uint64_t m = barrier((uint64_t)0 - flag);
    for (int i = 0; i < 9; i++) r[i] ^= m & (r[i] ^ x[i]);
}

static uint64_t words_iszero(const uint64_t a[9])
{
    uint64_t x = 0;
    for (int i = 0; i < 9; i++) x |= a[i];
    return 1 ^ ((x | (0 - x)) >> 63);
}

/* r < 2n -> r mod n */
static void sc_cond_sub(uint64_t r[9])
{
    uint64_t t[9], borrow = words_sub(t, r, P521_N);
    words_cmov(r, t, 1 ^ borrow);
}

/* Barrett reduction (HAC 14.42, b = 2^64, k = 9): x below 2^1152 */
void p521_sc_reduce(uint64_t r[9], const uint64_t x[18])
{
    uint64_t q2[20], r2[10], t[10], s[10], carry, borrow, m;
    memset(q2, 0, sizeof q2); memset(r2, 0, sizeof r2);
    for (int i = 0; i < 10; i++) {                                       /* q2 = floor(x / b^8) mu */
        carry = 0;
        for (int j = 0; j < 10; j++) {
            u128 p = (u128)x[8 + i] * P521_MU[j] + q2[i + j] + carry;
            q2[i + j] = (uint64_t)p; carry = (uint64_t)(p >> 64);
        }
        q2[i + 10] = carry;
    }
    for (int i = 0; i < 10; i++) {                                       /* r2 = floor(q2 / b^10) n mod b^10 */
        carry = 0;
        for (int j = 0; j < 9 && i + j < 10; j++) {
            u128 p = (u128)q2[10 + i] * P521_N[j] + r2[i + j] + carry;
            r2[i + j] = (uint64_t)p; carry = (uint64_t)(p >> 64);
        }
        if (i == 0) r2[9] = carry;
    }
    borrow = 0;
    for (int i = 0; i < 10; i++) {                                       /* t = x - r2 mod b^10, below 3n */
        u128 d = (u128)x[i] - r2[i] - borrow;
        t[i] = (uint64_t)d; borrow = (uint64_t)(d >> 64) & 1;
    }
    for (int pass = 0; pass < 2; pass++) {
        borrow = 0;
        for (int i = 0; i < 10; i++) {
            u128 d = (u128)t[i] - (i < 9 ? P521_N[i] : 0) - borrow;
            s[i] = (uint64_t)d; borrow = (uint64_t)(d >> 64) & 1;
        }
        m = barrier(borrow - 1);                                         /* all ones when t >= n */
        for (int i = 0; i < 10; i++) t[i] ^= m & (t[i] ^ s[i]);
    }
    memcpy(r, t, 9 * sizeof(uint64_t));
}

static void words_mul(uint64_t r[18], const uint64_t a[9], const uint64_t b[9])
{
    memset(r, 0, 18 * sizeof(uint64_t));
    for (int i = 0; i < 9; i++) {
        uint64_t carry = 0;
        for (int j = 0; j < 9; j++) {
            u128 p = (u128)a[i] * b[j] + r[i + j] + carry;
            r[i + j] = (uint64_t)p; carry = (uint64_t)(p >> 64);
        }
        r[i + 9] = carry;
    }
}

void p521_sc_mul(uint64_t r[9], const uint64_t a[9], const uint64_t b[9])
{
    uint64_t t[18];
    words_mul(t, a, b);
    p521_sc_reduce(r, t);
}

void p521_sc_muladd(uint64_t r[9], const uint64_t a[9], const uint64_t b[9], const uint64_t c[9])
{
    uint64_t t[18], carry = 0;
    words_mul(t, a, b);
    for (int i = 0; i < 18; i++) {
        u128 s = (u128)t[i] + (i < 9 ? c[i] : 0) + carry;
        t[i] = (uint64_t)s; carry = (uint64_t)(s >> 64);
    }
    p521_sc_reduce(r, t);
}

void p521_sc_inv(uint64_t r[9], const uint64_t a[9]) { modinv(r, a, &MOD_N); }

int p521_sc_frombytes(uint64_t r[9], const uint8_t in[66])
{
    uint64_t t[9];
    words_frombytes(r, in, 66);
    return (int)words_sub(t, r, P521_N);                                  /* borrow: r < n */
}

void p521_sc_tobytes(uint8_t out[66], const uint64_t a[9]) { words_tobytes(out, a); }

/* 128 bytes, big endian, reduced modulo n */
static void sc_from_wide(uint64_t r[9], const uint8_t in[128])
{
    uint64_t x[18];
    memset(x, 0, sizeof x);
    for (size_t k = 0; k < 128; k++) x[k >> 3] |= (uint64_t)in[127 - k] << (8 * (k & 7));
    p521_sc_reduce(r, x);
}

/* e = (k + c)/2 mod n with c = 2^L - 1 mod n, for k < n */
void p521_sc_comb_recode(uint64_t e[9], const uint64_t k[9])
{
    uint64_t carry = 0, m;
    for (int i = 0; i < 9; i++) {
        u128 s = (u128)k[i] + P521_COMB_C[i] + carry;
        e[i] = (uint64_t)s; carry = (uint64_t)(s >> 64);
    }
    sc_cond_sub(e);
    m = barrier((uint64_t)0 - (e[0] & 1));                                /* odd: add n before halving */
    carry = 0;
    for (int i = 0; i < 9; i++) {
        u128 s = (u128)e[i] + (P521_N[i] & m) + carry;
        e[i] = (uint64_t)s; carry = (uint64_t)(s >> 64);
    }
    for (int i = 0; i < 8; i++) e[i] = (e[i] >> 1) | (e[i + 1] << 63);
    e[8] >>= 1;
}

/* n bits (n <= 16) of a at position pos; bits beyond 576 read as zero */
static inline unsigned words_bits(const uint64_t a[9], unsigned pos, unsigned n)
{
    unsigned j = pos >> 6, s = pos & 63;
    uint64_t x;
    if (j >= 9) return 0;
    x = a[j] >> s;
    if (s + n > 64 && j + 1 < 9) x |= a[j + 1] << (64 - s);
    return (unsigned)x & ((1u << n) - 1);
}

/* ------------------------------------------------------------------ constant-time lookup of 18 words
 * out = table[idx], every entry is read.  P521_LOOKUP_PORTABLE and P521_LOOKUP_SSE2 force a variant. */
#if defined(__x86_64__) && defined(__GNUC__) && !defined(P521_LOOKUP_PORTABLE)
#include <immintrin.h>
#if !defined(P521_LOOKUP_SSE2)
__attribute__((target("avx2"), noinline))
static void lookup18_avx2(uint64_t *out, const uint64_t *table, unsigned entries, unsigned idx)
{
    const __m256i vidx = _mm256_set1_epi32((int)idx), one = _mm256_set1_epi32(1);
    __m256i vj = _mm256_setzero_si256(), a0 = vj, a1 = vj, a2 = vj, a3 = vj;
    __m128i a4 = _mm_setzero_si128();
    for (unsigned j = 0; j < entries; j++) {
        const uint64_t *e = table + 18 * (size_t)j;
        const __m256i mask = _mm256_cmpeq_epi32(vj, vidx);
        vj = _mm256_add_epi32(vj, one);
        a0 = _mm256_or_si256(a0, _mm256_and_si256(mask, _mm256_loadu_si256((const __m256i *)e)));
        a1 = _mm256_or_si256(a1, _mm256_and_si256(mask, _mm256_loadu_si256((const __m256i *)(e + 4))));
        a2 = _mm256_or_si256(a2, _mm256_and_si256(mask, _mm256_loadu_si256((const __m256i *)(e + 8))));
        a3 = _mm256_or_si256(a3, _mm256_and_si256(mask, _mm256_loadu_si256((const __m256i *)(e + 12))));
        a4 = _mm_or_si128(a4, _mm_and_si128(_mm256_castsi256_si128(mask), _mm_loadu_si128((const __m128i *)(e + 16))));
    }
    _mm256_storeu_si256((__m256i *)out, a0); _mm256_storeu_si256((__m256i *)(out + 4), a1);
    _mm256_storeu_si256((__m256i *)(out + 8), a2); _mm256_storeu_si256((__m256i *)(out + 12), a3);
    _mm_storeu_si128((__m128i *)(out + 16), a4);
}
#endif
#if !defined(__AVX2__) || defined(P521_LOOKUP_SSE2)
__attribute__((noinline))
static void lookup18_sse2(uint64_t *out, const uint64_t *table, unsigned entries, unsigned idx)
{
    const __m128i vidx = _mm_set1_epi32((int)idx), one = _mm_set1_epi32(1);
    __m128i vj = _mm_setzero_si128(), a0 = vj, a1 = vj, a2 = vj, a3 = vj, a4 = vj, a5 = vj, a6 = vj, a7 = vj, a8 = vj;
    for (unsigned j = 0; j < entries; j++) {
        const __m128i *e = (const __m128i *)(table + 18 * (size_t)j);
        const __m128i mask = _mm_cmpeq_epi32(vj, vidx);
        vj = _mm_add_epi32(vj, one);
        a0 = _mm_or_si128(a0, _mm_and_si128(mask, _mm_loadu_si128(e)));
        a1 = _mm_or_si128(a1, _mm_and_si128(mask, _mm_loadu_si128(e + 1)));
        a2 = _mm_or_si128(a2, _mm_and_si128(mask, _mm_loadu_si128(e + 2)));
        a3 = _mm_or_si128(a3, _mm_and_si128(mask, _mm_loadu_si128(e + 3)));
        a4 = _mm_or_si128(a4, _mm_and_si128(mask, _mm_loadu_si128(e + 4)));
        a5 = _mm_or_si128(a5, _mm_and_si128(mask, _mm_loadu_si128(e + 5)));
        a6 = _mm_or_si128(a6, _mm_and_si128(mask, _mm_loadu_si128(e + 6)));
        a7 = _mm_or_si128(a7, _mm_and_si128(mask, _mm_loadu_si128(e + 7)));
        a8 = _mm_or_si128(a8, _mm_and_si128(mask, _mm_loadu_si128(e + 8)));
    }
    __m128i *o = (__m128i *)out;
    _mm_storeu_si128(o, a0); _mm_storeu_si128(o + 1, a1); _mm_storeu_si128(o + 2, a2); _mm_storeu_si128(o + 3, a3);
    _mm_storeu_si128(o + 4, a4); _mm_storeu_si128(o + 5, a5); _mm_storeu_si128(o + 6, a6); _mm_storeu_si128(o + 7, a7);
    _mm_storeu_si128(o + 8, a8);
}
#endif
static inline void lookup18(uint64_t *out, const uint64_t *table, unsigned entries, unsigned idx)
{
#if defined(P521_LOOKUP_SSE2)
    lookup18_sse2(out, table, entries, idx);
#elif defined(__AVX2__)
    lookup18_avx2(out, table, entries, idx);
#else
    if (__builtin_cpu_supports("avx2")) lookup18_avx2(out, table, entries, idx);
    else lookup18_sse2(out, table, entries, idx);
#endif
}
#else
static void lookup18(uint64_t *out, const uint64_t *table, unsigned entries, unsigned idx)
{
    for (unsigned w = 0; w < 18; w++) out[w] = 0;
    for (unsigned j = 0; j < entries; j++) {
        uint64_t m = (uint64_t)0 - (uint64_t)(((j ^ idx) - 1) >> 31);
        for (unsigned w = 0; w < 18; w++) out[w] |= m & table[18 * (size_t)j + w];
    }
}
#endif

/* ------------------------------------------------------------------ group law
 * Units after each operation are given in the comments; the coordinates of a point stay within 5 units. */

/* dbl-2001-b, a = -3: 3M + 5S */
FE_INLINE void dbl_core(p521_jac *r, const p521_jac *p)
{
    fe delta, gamma, beta4, alpha, t1, t2;
    fe_sqr(&delta, &p->Z);                         /* 1 */
    fe_sqr(&gamma, &p->Y);                         /* 1 */
    fe_mul_small(&t1, &gamma, 4);                  /* 4 */
    fe_mul(&beta4, &p->X, &t1);                    /* 5 x 4 -> 1: 4 X1 Y1^2 */
    FE_SUB(&t1, &p->X, &delta, 1);                 /* 7 */
    fe_add_nc(&t2, &p->X, &delta);                 /* 6 */
    fe_mul(&alpha, &t1, &t2);                      /* 7 x 6 -> 1 */
    fe_mul_small(&alpha, &alpha, 3);               /* 3: 3 (X1 - Z1^2)(X1 + Z1^2) */
    fe_add_nc(&t1, &p->Y, &p->Z);                  /* 10 */
    fe_sqr(&t1, &t1);                              /* 1 */
    fe_add_nc(&t2, &gamma, &delta);                /* 2 */
    FE_SUB(&r->Z, &t1, &t2, 2);                    /* 5: Z3 = (Y1 + Z1)^2 - Y1^2 - Z1^2 */
    fe_sqr(&t1, &alpha);                           /* 1 */
    fe_mul_small(&t2, &beta4, 2);                  /* 2 */
    FE_SUB(&r->X, &t1, &t2, 2);                    /* 5: X3 = alpha^2 - 8 X1 Y1^2 */
    FE_SUB(&t1, &beta4, &r->X, 3);                 /* 9 */
    fe_mul(&t1, &alpha, &t1);                      /* 3 x 9 -> 1 */
    fe_mul_small(&t2, &gamma, 2);                  /* 2 */
    fe_sqr(&t2, &t2);                              /* 1: 4 Y1^4 */
    fe_mul_small(&t2, &t2, 2);                     /* 2 */
    FE_SUB(&r->Y, &t1, &t2, 2);                    /* 5: Y3 = alpha (4 X1 Y1^2 - X3) - 8 Y1^4 */
}

/* madd-2007-bl: 7M + 4S.  (x2, y2) affine with x2 of 1 unit and y2 of at most 2 units.
 * Incomplete: for P1 = +-P2 or P1 at infinity the result has Z3 = 0. */
FE_INLINE void madd_core(p521_jac *r, const p521_jac *p, const fe *x2, const fe *y2)
{
    fe zz, u2, s2, h, hh, i, j, rr, v, t;
    fe_sqr(&zz, &p->Z);                            /* 1 */
    fe_mul(&u2, x2, &zz);                          /* 1 */
    fe_mul(&t, &p->Z, &zz);                        /* 1 */
    fe_mul(&s2, y2, &t);                           /* 1 */
    FE_SUB(&h, &u2, &p->X, 3);                     /* 9: H = U2 - X1 */
    FE_SUB(&rr, &s2, &p->Y, 3);                    /* 9 */
    fe_carry(&rr);                                 /* 1 */
    fe_mul_small(&rr, &rr, 2);                     /* 2: r = 2 (S2 - Y1) */
    fe_sqr(&hh, &h);                               /* 1 */
    fe_mul_small(&i, &hh, 4);                      /* 4 */
    fe_mul(&j, &h, &i);                            /* 9 x 4 -> 1 */
    fe_mul(&v, &p->X, &i);                         /* 5 x 4 -> 1 */
    fe_add_nc(&t, &p->Z, &h);                      /* 14 */
    fe_sqr(&t, &t);                                /* 1 */
    fe_add_nc(&zz, &zz, &hh);                      /* 2 */
    fe_mul(&s2, &p->Y, &j);                        /* 1: Y1 J */
    FE_SUB(&r->Z, &t, &zz, 2);                     /* 5: Z3 = (Z1 + H)^2 - Z1^2 - H^2 */
    fe_sqr(&t, &rr);                               /* 1 */
    fe_mul_small(&u2, &v, 2);                      /* 2 */
    fe_add_nc(&u2, &u2, &j);                       /* 3 */
    FE_SUB(&r->X, &t, &u2, 2);                     /* 5: X3 = r^2 - J - 2V */
    FE_SUB(&t, &v, &r->X, 3);                      /* 9 */
    fe_mul(&t, &rr, &t);                           /* 2 x 9 -> 1 */
    fe_mul_small(&s2, &s2, 2);                     /* 2 */
    FE_SUB(&r->Y, &t, &s2, 2);                     /* 5: Y3 = r (V - X3) - 2 Y1 J */
}

void p521_dbl(p521_jac *r, const p521_jac *p) { dbl_core(r, p); }
void p521_madd(p521_jac *r, const p521_jac *p, const p521_aff *q) { madd_core(r, p, &q->x, &q->y); }

int p521_on_curve(const p521_aff *p)
{
    static const fe three = {{3, 0, 0, 0, 0, 0, 0, 0, 0}};
    fe l, t, b;
    memcpy(&b, P521_B, sizeof b);
    fe_sqr(&l, &p->y);
    fe_sqr(&t, &p->x);
    FE_SUB(&t, &t, &three, 1);                     /* x^2 - 3 */
    fe_mul(&t, &p->x, &t);
    fe_add_nc(&t, &t, &b);                         /* 2 */
    FE_SUB(&l, &l, &t, 2);
    return (int)p521_fe_iszero(&l);
}

int p521_to_affine(p521_aff *r, const p521_jac *p)
{
    fe zi, zi2;
    p521_fe_inv(&zi, &p->Z);
    fe_sqr(&zi2, &zi);
    fe_mul(&r->x, &p->X, &zi2);
    fe_mul(&zi2, &zi2, &zi);
    fe_mul(&r->y, &p->Y, &zi2);
    return 1 ^ (int)p521_fe_iszero(&p->Z);
}

/* out[i] = in[i] in affine form, one inversion; no point at infinity among them */
static void batch_to_affine(p521_aff *out, const p521_jac *in, int n)
{
    fe acc[32], inv, zi, zi2;
    acc[0] = in[0].Z;
    for (int i = 1; i < n; i++) fe_mul(&acc[i], &acc[i - 1], &in[i].Z);
    p521_fe_inv(&inv, &acc[n - 1]);
    for (int i = n - 1; i >= 0; i--) {
        if (i) { fe_mul(&zi, &inv, &acc[i - 1]); fe_mul(&inv, &inv, &in[i].Z); } else zi = inv;
        fe_sqr(&zi2, &zi);
        fe_mul(&out[i].x, &in[i].X, &zi2);
        fe_mul(&zi2, &zi2, &zi);
        fe_mul(&out[i].y, &in[i].Y, &zi2);
    }
}

/* tab[i] = (2i + 1) P in affine form, n <= 32.  The multiples are computed on the curve isomorphic by
 * (x, y) -> (x Zd^2, y Zd^3), where 2P = (Xd : Yd : Zd) becomes the affine point (Xd, Yd): the additions
 * are mixed and do not depend on the coefficient a. */
static void odd_multiples(p521_aff *tab, int n, const p521_aff *p)
{
    p521_jac d, t, pts[32];
    fe c, c3;
    t.X = p->x; t.Y = p->y; t.Z = FE_ONE;
    dbl_core(&d, &t);
    fe_carry(&d.X); fe_carry(&d.Y); fe_carry(&d.Z);
    fe_sqr(&c, &d.Z);
    fe_mul(&c3, &c, &d.Z);
    fe_mul(&t.X, &p->x, &c);
    fe_mul(&t.Y, &p->y, &c3);
    for (int i = 1; i < n; i++) {
        madd_core(&t, &t, &d.X, &d.Y);
        pts[i].X = t.X; pts[i].Y = t.Y;
        fe_mul(&pts[i].Z, &t.Z, &d.Z);
    }
    tab[0] = *p;
    if (n > 1) batch_to_affine(tab + 1, pts + 1, n - 1);
}

/* ------------------------------------------------------------------ variable-time accumulator */
typedef struct { p521_jac p; int inf; } vacc;

/* a = 0 mod p, for limbs below 2^63; variable time.  After one carry pass the value is in [0, 2^521 + 2^7)
 * and the only representations of 0 are all limbs zero and the limbs of p. */
static int fe_iszero_vartime(const fe *a)
{
    fe t = *a;
    uint64_t z = 0, o = FE_M58;
    fe_carry(&t);
    if (t.v[1] != 0 && t.v[1] != FE_M58) return 0;
    for (int i = 0; i < 8; i++) { z |= t.v[i]; o &= t.v[i]; }
    return (z | t.v[8]) == 0 || (o == FE_M58 && t.v[8] == FE_M57);
}

/* a += (x2, y2), every case handled; x2 of 1 unit and canonical in the tables, y2 of at most 2 units */
static void vacc_add(vacc *a, const fe *x2, const fe *y2)
{
    if (a->inf) { a->p.X = *x2; a->p.Y = *y2; a->p.Z = FE_ONE; a->inf = 0; return; }
    madd_core(&a->p, &a->p, x2, y2);
    if (fe_iszero_vartime(&a->p.Z)) {
        /* same x.  With H = 0 the formulas give X3 = r^2, r = 2 (S2 - Y1): r = 0 is the doubling of
         * the affine point, r != 0 means opposite points */
        if (fe_iszero_vartime(&a->p.X)) {
            a->p.X = *x2; a->p.Y = *y2; a->p.Z = FE_ONE;
            dbl_core(&a->p, &a->p);
        } else a->inf = 1;
    }
}

static void vacc_out(p521_jac *r, const vacc *a)
{
    *r = a->p;
    if (a->inf) { r->X = FE_ONE; r->Y = FE_ONE; r->Z = FE_ZERO; }
}

/* [k]P by double-and-add: the path taken when a constant-time multiplication met an exceptional case */
static void mul_fallback(p521_jac *r, const uint64_t k[9], const fe *x, const fe *y)
{
    vacc a;
    a.inf = 1;
    for (int i = 520; i >= 0; i--) {
        if (!a.inf) dbl_core(&a.p, &a.p);
        if (words_bits(k, (unsigned)i, 1)) vacc_add(&a, x, y);
    }
    vacc_out(r, &a);
    p521_fallback_count++;
}

/* ------------------------------------------------------------------ fixed base, constant time */
_Static_assert(P521_COMB_BLOCKS * P521_COMB_TEETH * P521_COMB_SPACING >= 521, "comb covers the scalars");
_Static_assert(P521_COMB_BLOCKS * P521_COMB_TEETH * P521_COMB_SPACING <= 576, "comb digits within nine words");

void p521_base_mul(p521_jac *r, const uint64_t k[9])
{
    uint64_t e[9], bad;
    p521_jac q;
    p521_aff t;
    int first = 1;

    p521_sc_comb_recode(e, k);
    for (int i = P521_COMB_SPACING - 1; i >= 0; i--) {
        if (!first) dbl_core(&q, &q);
        for (int b = 0; b < P521_COMB_BLOCKS; b++) {
            unsigned bits = 0, neg, idx;
            for (int j = 0; j < P521_COMB_TEETH; j++)
                bits |= words_bits(e, (unsigned)((b * P521_COMB_TEETH + j) * P521_COMB_SPACING + i), 1) << j;
            neg = 1 ^ (bits >> (P521_COMB_TEETH - 1));
            idx = (bits ^ (0u - neg)) & ((1u << (P521_COMB_TEETH - 1)) - 1);
            lookup18((uint64_t *)&t, (const uint64_t *)P521_COMB[b], 1u << (P521_COMB_TEETH - 1), idx);
            fe_cneg_nc(&t.y, neg);
            if (first) { q.X = t.x; q.Y = t.y; q.Z = FE_ONE; first = 0; }
            else madd_core(&q, &q, &t.x, &t.y);
        }
    }
    bad = p521_fe_iszero(&q.Z);
    DECLASSIFY(&bad, sizeof bad);
    if (bad) {
        memcpy(&t, P521_WNAF_G[0], sizeof t);
        mul_fallback(&q, k, &t.x, &t.y);
    }
    *r = q;
    wipe(e, sizeof e);
}

/* ------------------------------------------------------------------ variable base, constant time
 * k is made odd (n - k when even, the result is negated).  An odd k below 2^521 is
 *   k = sum_{i < 105} d_i 32^i,  d_i = (bits 5i .. 5i+5 of k, bit 5i forced to 1) - 32 for i < 104, d_104 = 1:
 * every digit is odd, between -31 and 31.  104 times: five doublings and one addition of +-(2j + 1)P. */
void p521_mul(p521_jac *r, const uint64_t k[9], const p521_aff *p)
{
    uint64_t kk[9], nk[9], even, bad;
    p521_aff tab[16], t;
    p521_jac q;
    fe ny;

    even = 1 ^ (k[0] & 1);
    memcpy(kk, k, sizeof kk);
    words_sub(nk, P521_N, k);
    words_cmov(kk, nk, even);
    odd_multiples(tab, 16, p);
    q.X = p->x; q.Y = p->y; q.Z = FE_ONE;
    for (int i = 103; i >= 0; i--) {
        unsigned low = words_bits(kk, 5 * (unsigned)i, 6) | 1;           /* 1 .. 63, odd */
        unsigned neg = 1 ^ (low >> 5);                                   /* digit d = low - 32 */
        int d = (int)low - 32, m = -(int)neg;
        unsigned mag = (unsigned)(((d ^ m) - m) - 1) >> 1;               /* (|d| - 1)/2 */
        for (int j = 0; j < 5; j++) dbl_core(&q, &q);
        lookup18((uint64_t *)&t, (const uint64_t *)tab, 16, mag);
        fe_cneg_nc(&t.y, neg);
        madd_core(&q, &q, &t.x, &t.y);
    }
    FE_SUB(&ny, &FE_ZERO, &q.Y, 3);                                      /* -Y, 8 units */
    fe_carry(&ny); fe_carry(&q.Y);
    fe_cmov(&q.Y, &ny, even);
    bad = p521_fe_iszero(&q.Z);
    DECLASSIFY(&bad, sizeof bad);
    if (bad) mul_fallback(&q, k, &p->x, &p->y);
    *r = q;
    wipe(kk, sizeof kk); wipe(nk, sizeof nk);
}

/* ------------------------------------------------------------------ [u1]G + [u2]Q, variable time */
#ifndef P521_WNAF_Q_WINDOW
#define P521_WNAF_Q_WINDOW 5
#endif
#define WNAF_Q_WINDOW P521_WNAF_Q_WINDOW
#define WNAF_LEN 580

/* width-w non-adjacent form of a scalar below 2^521; returns the number of digits */
static int wnaf(int16_t *digits, const uint64_t k[9], int w)
{
    int len = 0, carry = 0;
    unsigned bit = 0;
    memset(digits, 0, WNAF_LEN * sizeof(int16_t));
    while (bit < 523 || carry) {
        int word;
        if ((int)words_bits(k, bit, 1) == carry) { bit++; continue; }
        word = (int)words_bits(k, bit, (unsigned)w) + carry;
        carry = (word >> (w - 1)) & 1;
        word -= carry << w;
        digits[bit] = (int16_t)word;
        len = (int)bit + 1;
        bit += (unsigned)w;
    }
    return len;
}

int p521_double_mul_vartime(p521_jac *r, const uint64_t u1[9], const uint64_t u2[9], const p521_aff *q)
{
    int16_t na[WNAF_LEN], nb[WNAF_LEN];
    int la = wnaf(na, u1, P521_WNAF_G_WINDOW), lb = wnaf(nb, u2, WNAF_Q_WINDOW);
    p521_aff tq[1 << (WNAF_Q_WINDOW - 2)];
    vacc a;
    fe y;

    odd_multiples(tq, 1 << (WNAF_Q_WINDOW - 2), q);
    a.inf = 1;
    for (int i = (la > lb ? la : lb) - 1; i >= 0; i--) {
        if (!a.inf) dbl_core(&a.p, &a.p);
        if (i < la && na[i]) {
            int d = na[i];
            const p521_aff *e = (const p521_aff *)P521_WNAF_G[((d < 0 ? -d : d) - 1) >> 1];
            if (d < 0) { FE_SUB(&y, &FE_ZERO, &e->y, 1); vacc_add(&a, &e->x, &y); } else vacc_add(&a, &e->x, &e->y);
        }
        if (i < lb && nb[i]) {
            int d = nb[i];
            const p521_aff *e = &tq[((d < 0 ? -d : d) - 1) >> 1];
            if (d < 0) { FE_SUB(&y, &FE_ZERO, &e->y, 1); vacc_add(&a, &e->x, &y); } else vacc_add(&a, &e->x, &e->y);
        }
    }
    vacc_out(r, &a);
    return !a.inf;
}

/* ------------------------------------------------------------------ keys, ECDSA, ECDH */
static void encode_point(uint8_t out[P521_POINT_BYTES], const p521_jac *p)
{
    p521_aff a;
    p521_to_affine(&a, p);
    p521_fe_tobytes(out, &a.x);
    p521_fe_tobytes(out + 66, &a.y);
}

static int decode_point(p521_aff *a, const uint8_t in[P521_POINT_BYTES])
{
    return p521_fe_frombytes(&a->x, in) && p521_fe_frombytes(&a->y, in + 66) && p521_on_curve(a);
}

/* 1 if sk is in [1, n-1]; the answer is public */
static int decode_seckey(uint64_t d[9], const uint8_t sk[66])
{
    uint64_t ok = (uint64_t)p521_sc_frombytes(d, sk) & (1 ^ words_iszero(d));
    DECLASSIFY(&ok, sizeof ok);
    return (int)ok;
}

int p521_pubkey_create(uint8_t pk[P521_POINT_BYTES], const uint8_t sk[P521_SCALAR_BYTES])
{
    uint64_t d[9];
    p521_jac q;
    if (!decode_seckey(d, sk)) return 0;
    p521_base_mul(&q, d);
    encode_point(pk, &q);
    DECLASSIFY(pk, P521_POINT_BYTES);
    wipe(d, sizeof d);
    return 1;
}

int p521_pubkey_is_valid(const uint8_t pk[P521_POINT_BYTES])
{
    p521_aff a;
    return decode_point(&a, pk);
}

int p521_ecdsa_sign(uint8_t sig[P521_ECDSA_SIG_BYTES], const uint8_t digest[P521_DIGEST_BYTES],
                    const uint8_t sk[P521_SCALAR_BYTES])
{
    uint64_t d[9], z[9], k[9], rw[9], s[9], t[9], bad;
    uint8_t hb[128];
    p521_jac q;
    fe zi, x;

    if (!decode_seckey(d, sk)) return 0;
    words_frombytes(z, digest, P521_DIGEST_BYTES);
    for (uint8_t tag = 0x50;; tag = (uint8_t)(tag + 4)) {
        /* k = (K(tag || sk || digest) || ... four blocks) mod n */
        keccak256_tagged(hb, 4, tag, sk, P521_SCALAR_BYTES, digest, P521_DIGEST_BYTES, NULL, 0);
        sc_from_wide(k, hb);
        bad = words_iszero(k);
        DECLASSIFY(&bad, sizeof bad);
        if (bad) continue;
        p521_base_mul(&q, k);
        p521_fe_inv(&zi, &q.Z);
        fe_sqr(&zi, &zi);
        fe_mul(&x, &q.X, &zi);
        p521_fe_towords(rw, &x);
        sc_cond_sub(rw);                                 /* r = x mod n, x < p < 2n */
        p521_sc_muladd(t, rw, d, z);                     /* z + r d */
        p521_sc_inv(s, k);
        p521_sc_mul(s, s, t);
        bad = words_iszero(rw) | words_iszero(s);
        DECLASSIFY(&bad, sizeof bad);
        if (!bad) break;
    }
    p521_sc_tobytes(sig, rw);
    p521_sc_tobytes(sig + 66, s);
    DECLASSIFY(sig, P521_ECDSA_SIG_BYTES);
    wipe(d, sizeof d); wipe(k, sizeof k); wipe(t, sizeof t); wipe(hb, sizeof hb);
    return 1;
}

int p521_ecdsa_verify(const uint8_t sig[P521_ECDSA_SIG_BYTES], const uint8_t digest[P521_DIGEST_BYTES],
                      const uint8_t pk[P521_POINT_BYTES])
{
    uint64_t rw[9], s[9], z[9], w[9], u1[9], u2[9], t[9];
    p521_aff a;
    p521_jac q;
    fe zz, x, d;

    if (!p521_sc_frombytes(rw, sig) || !p521_sc_frombytes(s, sig + 66)) return 0;
    if (words_iszero(rw) || words_iszero(s) || !decode_point(&a, pk)) return 0;
    words_frombytes(z, digest, P521_DIGEST_BYTES);
    p521_sc_inv(w, s);
    p521_sc_mul(u1, z, w);
    p521_sc_mul(u2, rw, w);
    if (!p521_double_mul_vartime(&q, u1, u2, &a)) return 0;
    /* x(R) mod n == r without inversion: X == r Z^2, or X == (r + n) Z^2 when r + n < p */
    fe_sqr(&zz, &q.Z);
    p521_fe_fromwords(&x, rw);
    fe_mul(&x, &x, &zz);
    FE_SUB(&d, &x, &q.X, 3);
    if (p521_fe_iszero(&d)) return 1;
    if (words_sub(t, rw, P521_P_MINUS_N)) {              /* r < p - n */
        uint64_t carry = 0;
        for (int i = 0; i < 9; i++) {
            u128 sum = (u128)rw[i] + P521_N[i] + carry;
            t[i] = (uint64_t)sum; carry = (uint64_t)(sum >> 64);
        }
        p521_fe_fromwords(&x, t);
        fe_mul(&x, &x, &zz);
        FE_SUB(&d, &x, &q.X, 3);
        return (int)p521_fe_iszero(&d);
    }
    return 0;
}

int p521_ecdh(uint8_t out[P521_SCALAR_BYTES], const uint8_t sk[P521_SCALAR_BYTES], const uint8_t pk[P521_POINT_BYTES])
{
    uint64_t d[9];
    p521_aff a;
    p521_jac q;
    if (!decode_point(&a, pk) || !decode_seckey(d, sk)) return 0;
    p521_mul(&q, d, &a);
    p521_to_affine(&a, &q);
    p521_fe_tobytes(out, &a.x);
    wipe(d, sizeof d); wipe(&q, sizeof q);
    return 1;
}

/* ------------------------------------------------------------------ Schnorr signature, construction of QtEd */
void p521_schnorr_keypair_create(p521_keypair *kp, const uint8_t seed[32])
{
    uint8_t hb[128];
    p521_jac q;
    keccak256_tagged(hb, 4, 0x10, seed, 32, NULL, 0, NULL, 0);
    sc_from_wide(kp->a, hb);
    keccak256_tagged(kp->prefix, 2, 0x20, seed, 32, NULL, 0, NULL, 0);
    p521_base_mul(&q, kp->a);
    encode_point(kp->pk, &q);
    DECLASSIFY(kp->pk, P521_POINT_BYTES);
    wipe(hb, sizeof hb);
}

void p521_schnorr_sign(uint8_t sig[P521_SCHNORR_SIG_BYTES], const uint8_t *msg, size_t mlen, const p521_keypair *kp)
{
    uint8_t hb[128];
    uint64_t r[9], h[9], s[9];
    p521_jac q;
    keccak256_tagged(hb, 4, 0x30, kp->prefix, 64, msg, mlen, NULL, 0);
    sc_from_wide(r, hb);
    p521_base_mul(&q, r);
    encode_point(sig, &q);
    DECLASSIFY(sig, P521_POINT_BYTES);
    keccak256_tagged(hb, 2, 0x00, sig, P521_POINT_BYTES, kp->pk, P521_POINT_BYTES, msg, mlen);
    words_frombytes(h, hb, 64);                          /* 512 bits, below n */
    p521_sc_muladd(s, h, kp->a, r);
    p521_sc_tobytes(sig + P521_POINT_BYTES, s);
    DECLASSIFY(sig + P521_POINT_BYTES, P521_SCALAR_BYTES);
    wipe(r, sizeof r); wipe(hb, sizeof hb);
}

int p521_schnorr_verify(const uint8_t sig[P521_SCHNORR_SIG_BYTES], const uint8_t *msg, size_t mlen,
                        const uint8_t pk[P521_POINT_BYTES])
{
    uint8_t hb[64];
    uint64_t s[9], h[9];
    p521_aff a;
    p521_jac q;
    fe rx, ry, zz, t, d;

    if (!p521_sc_frombytes(s, sig + P521_POINT_BYTES) || !decode_point(&a, pk)) return 0;
    if (!p521_fe_frombytes(&rx, sig) || !p521_fe_frombytes(&ry, sig + 66)) return 0;
    keccak256_tagged(hb, 2, 0x00, sig, P521_POINT_BYTES, pk, P521_POINT_BYTES, msg, mlen);
    words_frombytes(h, hb, 64);
    FE_SUB(&a.y, &FE_ZERO, &a.y, 1);                     /* -A */
    fe_carry(&a.y);
    if (!p521_double_mul_vartime(&q, s, h, &a)) return 0;
    fe_sqr(&zz, &q.Z);                                   /* X == x_R Z^2 and Y == y_R Z^3 */
    fe_mul(&t, &rx, &zz);
    FE_SUB(&d, &t, &q.X, 3);
    if (!p521_fe_iszero(&d)) return 0;
    fe_mul(&t, &zz, &q.Z);
    fe_mul(&t, &ry, &t);
    FE_SUB(&d, &t, &q.Y, 3);
    return (int)p521_fe_iszero(&d);
}
