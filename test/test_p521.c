/* Self tests of the P-521 code: field and scalar arithmetic, known answers from the Python reference
 * (ref/p521.py), keys, signatures and shared secrets produced by OpenSSL, rejection cases. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../p521/p521_internal.h"
#include "../p521/p521_constants.h"
#include "../src/keccak.h"
#include "p521_kat.h"

static int failures = 0, checks = 0;
#define CHECK(cond, what) do { checks++; if (!(cond)) { failures++; printf("  FAIL %s (line %d)\n", what, __LINE__); } } while (0)
#define COUNT(a) (sizeof(a) / sizeof((a)[0]))

static size_t unhex(uint8_t *out, const char *s)
{
    size_t n = strlen(s) / 2;
    for (size_t i = 0; i < n; i++) { unsigned v; sscanf(s + 2 * i, "%2x", &v); out[i] = (uint8_t)v; }
    return n;
}

static uint8_t rng_state[32];
static void rng_bytes(uint8_t *out, size_t n)
{
    while (n) {
        keccak256_ctx c;
        size_t take = n < 32 ? n : 32;
        keccak256_init(&c); keccak256_update(&c, rng_state, 32); keccak256_final(&c, rng_state);
        memcpy(out, rng_state, take); out += take; n -= take;
    }
}
static void rng_fe(fe *x) { uint8_t b[66]; do { rng_bytes(b, 66); b[0] &= 1; } while (!p521_fe_frombytes(x, b)); }
static void rng_sc(uint64_t k[9]) { uint8_t b[66]; do { rng_bytes(b, 66); b[0] &= 1; } while (!p521_sc_frombytes(k, b)); }
static int fe_same(const fe *a, const fe *b) { uint8_t x[66], y[66]; p521_fe_tobytes(x, a); p521_fe_tobytes(y, b); return !memcmp(x, y, 66); }

static void encode(uint8_t out[132], const p521_jac *p)
{
    p521_aff a;
    memset(out, 0, 132);
    if (p521_to_affine(&a, p)) { p521_fe_tobytes(out, &a.x); p521_fe_tobytes(out + 66, &a.y); }
}

static void test_field(void)
{
    fe a, b, c, x, y, z, one = {{1}};
    int bad = 0;
    printf("field\n");
    for (int i = 0; i < 2000; i++) {
        rng_fe(&a); rng_fe(&b); rng_fe(&c);
        fe_mul(&x, &a, &b); fe_mul(&y, &b, &a); bad += !fe_same(&x, &y);                       /* commutative */
        fe_mul(&x, &x, &c); fe_mul(&y, &b, &c); fe_mul(&y, &a, &y); bad += !fe_same(&x, &y);  /* associative */
        fe_add_nc(&x, &a, &b); fe_mul(&x, &x, &c);
        fe_mul(&y, &a, &c); fe_mul(&z, &b, &c); fe_add_nc(&y, &y, &z); bad += !fe_same(&x, &y); /* distributive */
        fe_sqr(&x, &a); fe_mul(&y, &a, &a); bad += !fe_same(&x, &y);
        FE_SUB(&x, &a, &b, 1); fe_add_nc(&x, &x, &b); bad += !fe_same(&x, &a);
    }
    CHECK(bad == 0, "ring identities on random values");
    bad = 0;
    for (int i = 0; i < 500; i++) {                 /* operands at the largest allowed bounds against carried ones */
        fe la, lb, ca, cb;
        rng_fe(&a); rng_fe(&b);
        if (i < 4) for (int l = 0; l < 9; l++) { a.v[l] = l == 8 ? FE_M57 : FE_M58; if (i & 1) b.v[l] = a.v[l]; if (i & 2) b.v[l] = 0; }
        fe_mul_small(&la, &a, 15); fe_mul_small(&lb, &b, 15);
        ca = la; cb = lb; fe_carry(&ca); fe_carry(&cb);
        fe_mul(&x, &la, &lb); fe_mul(&y, &ca, &cb); bad += !fe_same(&x, &y);
        fe_mul(&x, &lb, &la); bad += !fe_same(&x, &y);
        fe_sqr(&x, &la); fe_sqr(&y, &ca); bad += !fe_same(&x, &y);
        FE_SUB(&x, &la, &lb, 4); FE_SUB(&y, &ca, &cb, 1); bad += !fe_same(&x, &y);
    }
    CHECK(bad == 0, "products and squares of 15-unit operands equal those of the carried operands");
    bad = 0;
    for (int i = 0; i < 3000; i++) {
        rng_fe(&a);
        if (i < 600) {
            memset(&a, 0, sizeof a); a.v[0] = (uint64_t)(i / 3);
            if (i % 3 == 1) { memset(&b, 0, sizeof b); FE_SUB(&a, &b, &a, 1); }      /* p - k */
            if (i % 3 == 2) { memset(&a, 0, sizeof a); a.v[(i / 3) % 9] = UINT64_C(1) << ((i / 27) % 57); }
        }
        if (i & 1) fe_mul_small(&a, &a, 7);
        p521_fe_inv(&x, &a); p521_fe_inv_fermat(&y, &a); bad += !fe_same(&x, &y);
        fe_mul(&z, &x, &a); bad += !(p521_fe_iszero(&a) ? (int)p521_fe_iszero(&x) : fe_same(&z, &one));
    }
    CHECK(bad == 0, "inversion (divsteps) equals a^(p-2): random, small, opposite and sparse values, 0");
    {
        uint8_t enc[66], dec[66];
        memset(enc, 0xff, 66); enc[0] = 1;
        CHECK(!p521_fe_frombytes(&a, enc), "p is not a canonical encoding");
        enc[65] = 0xfe; CHECK(p521_fe_frombytes(&a, enc), "p - 1 is");
        p521_fe_tobytes(dec, &a); CHECK(!memcmp(enc, dec, 66), "encoding round trip");
        enc[0] = 2; CHECK(!p521_fe_frombytes(&a, enc), "2^521 and above rejected");
        memset(&a, 0, sizeof a); for (int l = 0; l < 9; l++) a.v[l] = l == 8 ? FE_M57 : FE_M58;
        CHECK(p521_fe_iszero(&a), "p is zero"); fe_mul_small(&a, &a, 6); CHECK(p521_fe_iszero(&a), "6p is zero");
    }
}

static void test_scalars(void)
{
    uint64_t a[9], b[9], c[9], x[9], y[9], one[9] = {1}, zero[9] = {0};
    uint8_t enc[66];
    int bad = 0;
    printf("scalars\n");
    for (int i = 0; i < 2000; i++) {
        rng_sc(a); rng_sc(b); rng_sc(c);
        p521_sc_mul(x, a, b); p521_sc_mul(x, x, c); p521_sc_mul(y, b, c); p521_sc_mul(y, a, y); bad += memcmp(x, y, 72) != 0;
        p521_sc_muladd(x, a, b, c); p521_sc_mul(y, a, b); p521_sc_muladd(y, y, one, c); bad += memcmp(x, y, 72) != 0;
        p521_sc_inv(x, a); p521_sc_mul(y, x, a); bad += memcmp(y, one, 72) != 0 && memcmp(a, zero, 72) != 0;
        p521_sc_tobytes(enc, x); bad += !p521_sc_frombytes(y, enc) || memcmp(x, y, 72) != 0;
    }
    CHECK(bad == 0, "associativity, a b + c, inverse, encoding on random scalars");
    p521_sc_inv(x, zero); CHECK(!memcmp(x, zero, 72), "inverse of 0 is 0");
    p521_sc_inv(x, one); CHECK(!memcmp(x, one, 72), "inverse of 1 is 1");
    memcpy(a, P521_N, 72); a[0] -= 1;                                                  /* n - 1 */
    p521_sc_mul(x, a, a); CHECK(!memcmp(x, one, 72), "(n-1)^2 = 1");
    p521_sc_inv(x, a); CHECK(!memcmp(x, a, 72), "inverse of n - 1");
    p521_sc_tobytes(enc, P521_N); CHECK(!p521_sc_frombytes(x, enc), "n is not a canonical scalar");
    {
        uint64_t w[18];
        for (int i = 0; i < 18; i++) w[i] = UINT64_MAX;
        p521_sc_reduce(x, w);                                                           /* 2^1152 - 1 mod n */
        memset(w, 0, sizeof w); memcpy(w, x, 72);
        p521_sc_reduce(y, w); CHECK(!memcmp(x, y, 72) && x[8] <= 0x1ff, "reduction of the largest input is reduced");
    }
}

static void test_base(void)
{
    uint8_t kb[66], want[132], got[132];
    uint64_t k[9];
    p521_jac q;
    int bad = 0, before;
    printf("fixed-base multiplication\n");
    before = p521_fallback_count;
    for (size_t i = 0; i < COUNT(P521_KAT_BASE); i++) {
        unhex(kb, P521_KAT_BASE[i].k); memset(want, 0, 132); unhex(want, P521_KAT_BASE[i].point);
        p521_sc_frombytes(k, kb);
        p521_base_mul(&q, k); encode(got, &q);
        bad += memcmp(got, want, 132) != 0;
    }
    CHECK(bad == 0, "known answers, with 0, 1, n - 1 and powers of two");
    CHECK(p521_fallback_count == before + 1, "the comb is exact on all of them but k = 0");
    bad = 0; before = p521_fallback_count;
    for (size_t i = 0; i < P521_KAT_BASE_FALLBACK_COUNT; i++) {
        unhex(kb, P521_KAT_BASE_FALLBACK[i].k); unhex(want, P521_KAT_BASE_FALLBACK[i].point);
        p521_sc_frombytes(k, kb);
        p521_base_mul(&q, k); encode(got, &q);
        bad += memcmp(got, want, 132) != 0;
    }
    CHECK(bad == 0, "scalars for which the comb adds a point to itself");
    CHECK(p521_fallback_count == before + P521_KAT_BASE_FALLBACK_COUNT, "they go through the fallback");
}

static void test_mul(void)
{
    uint8_t kb[66], pb[132], want[132], got[132];
    uint64_t k[9], j[9], kj[9], zero[9] = {0};
    p521_aff p, g;
    p521_jac q, r;
    int bad = 0, before;
    printf("variable-base multiplication\n");
    for (size_t i = 0; i < COUNT(P521_KAT_MUL); i++) {
        unhex(kb, P521_KAT_MUL[i].k); unhex(pb, P521_KAT_MUL[i].p); unhex(want, P521_KAT_MUL[i].point);
        p521_sc_frombytes(k, kb); p521_fe_frombytes(&p.x, pb); p521_fe_frombytes(&p.y, pb + 66);
        CHECK(p521_on_curve(&p), "point of the vector on the curve");
        p521_mul(&q, k, &p); encode(got, &q);
        bad += memcmp(got, want, 132) != 0;
    }
    CHECK(bad == 0, "known answers, with small scalars and n - small");
    bad = 0; before = p521_fallback_count;
    for (int i = 0; i < 40; i++) {                                 /* [k]([j]G) = [k j]G */
        rng_sc(k); rng_sc(j);
        if (i == 0) memset(k, 0, 72), k[0] = 2;
        p521_base_mul(&q, j); p521_to_affine(&p, &q);
        p521_mul(&r, k, &p); encode(got, &r);
        p521_sc_mul(kj, k, j); p521_base_mul(&q, kj); encode(want, &q);
        bad += memcmp(got, want, 132) != 0;
    }
    CHECK(bad == 0, "[k]([j]G) = [k j]G on random scalars");
    CHECK(p521_fallback_count == before, "no fallback on random scalars");
    memcpy(&g, P521_WNAF_G[0], sizeof g);
    p521_mul(&q, zero, &g); CHECK(p521_fe_iszero(&q.Z) && p521_fallback_count == before + 1, "[0]P is the point at infinity, by the fallback");
    memset(&p, 0, sizeof p); p.x.v[0] = 1; p.y.v[0] = 1;
    CHECK(!p521_on_curve(&p) && p521_on_curve(&g), "on-curve test");
}

static void test_double_mul(void)
{
    uint8_t want[132], got[132];
    uint64_t u1[9], u2[9], s[9], t[9], zero[9] = {0}, one[9] = {1}, nm1[9];
    p521_aff qa, g;
    p521_jac q, r;
    int bad = 0;
    printf("double multiplication\n");
    memcpy(&g, P521_WNAF_G[0], sizeof g);
    memcpy(nm1, P521_N, 72); nm1[0] -= 1;
    for (int i = 0; i < 60; i++) {                                 /* [u1]G + [u2]([s]G) = [u1 + u2 s]G */
        rng_sc(u1); rng_sc(u2); rng_sc(s);
        if (i == 1) memcpy(u1, zero, 72);
        if (i == 2) memcpy(u2, one, 72);
        if (i == 3) memcpy(s, one, 72);                            /* Q = G: the two streams add the same points */
        if (i == 4) { memcpy(s, one, 72); memcpy(u2, u1, 72); }
        if (i == 5) { memcpy(s, nm1, 72); memcpy(u2, one, 72); memcpy(u1, one, 72); u1[0] = 3; }
        p521_base_mul(&q, s); p521_to_affine(&qa, &q);
        p521_sc_muladd(t, u2, s, u1); p521_base_mul(&q, t); encode(want, &q);
        if (!p521_double_mul_vartime(&r, u1, u2, &qa)) memset(got, 0, 132); else encode(got, &r);
        bad += memcmp(got, want, 132) != 0;
    }
    CHECK(bad == 0, "[u1]G + [u2]Q against the fixed-base multiplication, with Q = +-G");
    CHECK(!p521_double_mul_vartime(&r, zero, zero, &g), "0 G + 0 Q is the point at infinity");
    CHECK(!p521_double_mul_vartime(&r, one, nm1, &g), "G + [n-1]G is the point at infinity");
    CHECK(p521_double_mul_vartime(&r, one, one, &g), "G + G is a doubling");
    one[0] = 2; p521_base_mul(&q, one); encode(want, &q); encode(got, &r);
    CHECK(!memcmp(got, want, 132), "and equals [2]G");
}

static void test_schemes(void)
{
    uint8_t sk[66], pk[132], pk2[132], digest[64], sig[198], sig2[198], seed[32], msg[400], out[66], want[66];
    int bad = 0;
    printf("keys, ECDSA, ECDH, Schnorr\n");
    for (size_t i = 0; i < COUNT(P521_KAT_ECDSA); i++) {
        unhex(sk, P521_KAT_ECDSA[i].sk); unhex(pk, P521_KAT_ECDSA[i].pk); unhex(digest, P521_KAT_ECDSA[i].digest); unhex(sig, P521_KAT_ECDSA[i].sig);
        bad += !p521_pubkey_create(pk2, sk) || memcmp(pk, pk2, 132);
        bad += !p521_ecdsa_sign(sig2, digest, sk) || memcmp(sig, sig2, 132);
        bad += !p521_ecdsa_verify(sig, digest, pk);
    }
    CHECK(bad == 0, "ECDSA: keys and signatures of the reference reproduced and verified");
    bad = 0;
    for (size_t i = 0; i < COUNT(P521_KAT_ECDSA_OPENSSL); i++) {
        const p521_kat_ecdsa *v = &P521_KAT_ECDSA_OPENSSL[i];
        unhex(sk, v->sk); unhex(pk, v->pk); unhex(digest, v->digest); unhex(sig, v->sig);
        bad += !p521_pubkey_create(pk2, sk) || memcmp(pk, pk2, 132);
        bad += !p521_ecdsa_verify(sig, digest, pk);
        digest[i % 64] ^= 1; bad += p521_ecdsa_verify(sig, digest, pk); digest[i % 64] ^= 1;
        sig[(7 * i) % 132] ^= 0x10; bad += p521_ecdsa_verify(sig, digest, pk); sig[(7 * i) % 132] ^= 0x10;
        pk[(11 * i) % 132] ^= 2; bad += p521_ecdsa_verify(sig, digest, pk); pk[(11 * i) % 132] ^= 2;
        memcpy(sig2, sig, 132); memset(sig2, 0, 66); bad += p521_ecdsa_verify(sig2, digest, pk);            /* r = 0 */
        memcpy(sig2, sig, 132); memset(sig2 + 66, 0, 66); bad += p521_ecdsa_verify(sig2, digest, pk);       /* s = 0 */
        memcpy(sig2, sig, 132); p521_sc_tobytes(sig2 + 66, P521_N); bad += p521_ecdsa_verify(sig2, digest, pk);  /* s = n */
        bad += !p521_ecdsa_sign(sig2, digest, sk) || !p521_ecdsa_verify(sig2, digest, pk);
    }
    CHECK(bad == 0, "ECDSA: OpenSSL keys and signatures accepted, altered ones rejected");
    memset(sk, 0, 66); CHECK(!p521_pubkey_create(pk2, sk) && !p521_ecdsa_sign(sig2, digest, sk), "secret key 0 rejected");
    p521_sc_tobytes(sk, P521_N); CHECK(!p521_pubkey_create(pk2, sk), "secret key n rejected");
    bad = 0;
    for (size_t i = 0; i < COUNT(P521_KAT_ECDH_OPENSSL); i++) {
        unhex(sk, P521_KAT_ECDH_OPENSSL[i].sk); unhex(pk, P521_KAT_ECDH_OPENSSL[i].pk); unhex(want, P521_KAT_ECDH_OPENSSL[i].shared);
        bad += !p521_ecdh(out, sk, pk) || memcmp(out, want, 66);
        bad += !p521_pubkey_is_valid(pk);
        pk[131] ^= 1; bad += p521_ecdh(out, sk, pk) || p521_pubkey_is_valid(pk); pk[131] ^= 1;
    }
    CHECK(bad == 0, "ECDH: OpenSSL shared secrets reproduced, points off the curve rejected");
    bad = 0;
    for (size_t i = 0; i < COUNT(P521_KAT_SCHNORR); i++) {
        p521_keypair kp;
        size_t mlen = unhex(msg, P521_KAT_SCHNORR[i].msg);
        unhex(seed, P521_KAT_SCHNORR[i].seed); unhex(pk, P521_KAT_SCHNORR[i].pk); unhex(sig, P521_KAT_SCHNORR[i].sig);
        p521_schnorr_keypair_create(&kp, seed); bad += memcmp(kp.pk, pk, 132) != 0;
        p521_schnorr_sign(sig2, msg, mlen, &kp); bad += memcmp(sig, sig2, 198) != 0;
        bad += !p521_schnorr_verify(sig, msg, mlen, pk);
        msg[0] ^= 1; bad += p521_schnorr_verify(sig, msg, mlen ? mlen : 1, pk); msg[0] ^= 1;
        sig[(13 * i + 5) % 198] ^= 4; bad += p521_schnorr_verify(sig, msg, mlen, pk); sig[(13 * i + 5) % 198] ^= 4;
        pk[(17 * i) % 132] ^= 1; bad += p521_schnorr_verify(sig, msg, mlen, pk); pk[(17 * i) % 132] ^= 1;
        memcpy(sig2, sig, 198); p521_sc_tobytes(sig2 + 132, P521_N); bad += p521_schnorr_verify(sig2, msg, mlen, pk);
    }
    CHECK(bad == 0, "Schnorr: keys and signatures of the reference reproduced and verified, altered ones rejected");
}

int main(void)
{
    memset(rng_state, 0x52, sizeof rng_state);
    test_field();
    test_scalars();
    test_base();
    test_mul();
    test_double_mul();
    test_schemes();
    printf("%d checks, %d failures\n", checks, failures);
    return failures != 0;
}
