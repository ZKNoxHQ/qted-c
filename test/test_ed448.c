/* Tests of the Ed448 and X448 code (ed448/): field, known answers of ref/ed448.py, RFC 8032 and RFC 7748
 * vectors, keys, signatures and shared secrets produced by OpenSSL, rejections. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../ed448/ed448.h"
#include "../ed448/f448.h"
#include "../src/keccak.h"
#include "ed448_kat.h"

static int checks = 0, failures = 0;
#define CHECK(cond, what) do { checks++; if (!(cond)) { failures++; printf("  FAIL %s (line %d)\n", what, __LINE__); } } while (0)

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

static void rand_fe(fe *a)
{
    uint8_t b[56];
    rng_bytes(b, 56);
    b[55] &= 0x7f;
    fe_frombytes(a, b);
}

/* limbs pushed up to the bounds the arithmetic accepts, same value: + 4p on every limb, twice */
static void inflate(fe *o, const fe *a)
{
    for (int i = 0; i < 8; i++) o->v[i] = a->v[i] + 2 * (i == 4 ? F448_4P4 : F448_4P);
}

static void test_field(void)
{
    uint8_t b[56], c[56];
    fe x, y, z, w, one;
    int bad = 0;
    printf("field\n");
    fe_one(&one);
    for (int i = 0; i < 200; i++) {
        rand_fe(&x); rand_fe(&y);
        fe_mul(&z, &x, &y); fe_mul(&w, &y, &x); bad += !fe_eq(&z, &w);
        fe_sqr(&z, &x); fe_mul(&w, &x, &x); bad += !fe_eq(&z, &w);
        inflate(&z, &x); inflate(&w, &y);                          /* limbs near 2^59 */
        fe_mul(&z, &z, &w); fe_mul(&w, &x, &y); bad += !fe_eq(&z, &w);
        inflate(&z, &x); fe_sqr(&z, &z); fe_sqr(&w, &x); bad += !fe_eq(&z, &w);
        fe_inv(&z, &x); fe_mul(&w, &z, &x); bad += !(fe_iszero(&x) || fe_eq(&w, &one));
        fe_inv_fermat(&w, &x); bad += !fe_eq(&z, &w);
        fe_tobytes(b, &x); fe_frombytes(&z, b); fe_tobytes(c, &z); bad += memcmp(b, c, 56) != 0;
        fe_mul_small(&z, &x, 39081); fe_zero(&w); w.v[0] = 39081; fe_mul(&w, &w, &x); bad += !fe_eq(&z, &w);
    }
    CHECK(bad == 0, "mul, sqr, bounds, inversion (divsteps and Fermat), encoding, small multiplication");
    {
        /* (p - 1)^2 = 1, inverse of 0 is 0, inverse of p - 1 is p - 1 */
        memset(b, 0xff, 56); b[28] = 0xfe; b[0] = 0xfe;             /* p - 1; p is ff..ff with byte 28 = fe */
        CHECK(fe_frombytes(&x, b), "p - 1 accepted");
        fe_sqr(&z, &x); CHECK(fe_eq(&z, &one), "(p - 1)^2 = 1");
        fe_inv(&z, &x); CHECK(fe_eq(&z, &x), "(p - 1)^-1 = p - 1");
        fe_zero(&x); fe_inv(&z, &x); CHECK(fe_iszero(&z), "0^-1 = 0");
        { uint8_t pb[56]; memset(pb, 0xff, 56); pb[28] = 0xfe; CHECK(!fe_frombytes(&x, pb), "p rejected"); }
        { uint8_t pb[56]; memset(pb, 0xff, 56); pb[28] = 0xfe; pb[0] = 0xfe; CHECK(fe_frombytes(&x, pb), "p - 1 accepted (bytes)"); }
        { uint8_t pb[56]; memset(pb, 0xff, 56); CHECK(!fe_frombytes(&x, pb), "2^448 - 1 rejected"); }
    }
}

static void test_base(void)
{
    uint8_t k[57], want[57], got[57];
    int bad = 0;
    printf("fixed-base multiplication (comb on E', theta')\n");
    for (size_t i = 0; i < sizeof ED448_KAT_BASE / sizeof ED448_KAT_BASE[0]; i++) {
        unhex(k, ED448_KAT_BASE[i].k); unhex(want, ED448_KAT_BASE[i].point);
        ed448_base_mul_encode(got, k);
        bad += memcmp(got, want, 57) != 0;
    }
    CHECK(bad == 0, "[k]B matches the reference (0, 1, l - 1, random)");
}

static void test_signatures(void)
{
    uint8_t sk[57], pk[57], want[114], sig[114], msg[1100], ctx[260], t[114], pk2[57];
    int bad_pk = 0, bad_sig = 0, bad_kp = 0, bad_ver = 0, bad_rej = 0;
    ed448_keypair kp;
    printf("Ed448: RFC 8032, OpenSSL, reference\n");
    for (size_t i = 0; i < sizeof ED448_KAT_SIG / sizeof ED448_KAT_SIG[0]; i++) {
        const ed448_kat_sig *v = &ED448_KAT_SIG[i];
        size_t ml, cl;
        unhex(sk, v->sk); unhex(pk, v->pk); ml = unhex(msg, v->msg); cl = unhex(ctx, v->ctx); unhex(want, v->sig);
        ed448_pubkey(pk2, sk); bad_pk += memcmp(pk2, pk, 57) != 0;
        bad_sig += !ed448_sign(sig, msg, ml, ctx, cl, sk) || memcmp(sig, want, 114) != 0;
        ed448_keypair_create(&kp, sk);
        bad_kp += !ed448_sign_keypair(sig, msg, ml, ctx, cl, &kp) || memcmp(sig, want, 114) != 0;
        bad_ver += !ed448_verify(want, msg, ml, ctx, cl, pk);
        memcpy(t, want, 114); t[i % 114] ^= 0x10; bad_rej += ed448_verify(t, msg, ml, ctx, cl, pk);
        msg[ml] = 0x5a; bad_rej += ed448_verify(want, msg, ml + 1, ctx, cl, pk);
        ctx[cl] = 0x01; bad_rej += ed448_verify(want, msg, ml, ctx, cl + 1, pk);
        memcpy(pk2, pk, 57); pk2[3] ^= 1; bad_rej += ed448_verify(want, msg, ml, ctx, cl, pk2);
    }
    CHECK(bad_pk == 0, "public keys");
    CHECK(bad_sig == 0, "signatures from the secret key");
    CHECK(bad_kp == 0, "signatures from the key pair");
    CHECK(bad_ver == 0, "verification");
    CHECK(bad_rej == 0, "tampered signature, message, context or key rejected");
    memset(ctx, 0, sizeof ctx);
    CHECK(!ed448_sign(sig, msg, 3, ctx, 256, sk) && !ed448_verify(want, msg, 3, ctx, 256, pk), "context of 256 bytes refused");
}

static void test_verify_edges(void)
{
    uint8_t pk[57], msg[64], sig[114], t[114], sk[57], good[114];
    int bad = 0;
    size_t ml;
    printf("verification: torsion components, encodings\n");
    for (size_t i = 0; i < sizeof ED448_KAT_VERIFY / sizeof ED448_KAT_VERIFY[0]; i++) {
        unhex(pk, ED448_KAT_VERIFY[i].pk); ml = unhex(msg, ED448_KAT_VERIFY[i].msg); unhex(sig, ED448_KAT_VERIFY[i].sig);
        bad += ed448_verify(sig, msg, ml, NULL, 0, pk) != ED448_KAT_VERIFY[i].ok;
    }
    CHECK(bad == 0, "[4]R and [4]A: torsion accepted as by the reference, corrupted S rejected");

    unhex(sk, ED448_KAT_SIG[0].sk); unhex(pk, ED448_KAT_SIG[0].pk);
    ed448_sign(good, msg, 10, NULL, 0, sk);
    CHECK(ed448_verify(good, msg, 10, NULL, 0, pk), "baseline signature");
    {   /* S + l: same value modulo l, not canonical */
        unsigned c = 0;
        static const uint8_t lb[57] = {0xf3, 0x44, 0x58, 0xab, 0x92, 0xc2, 0x78, 0x23, 0x55, 0x8f, 0xc5, 0x8d, 0x72, 0xc2, 0x6c,
                                       0x21, 0x90, 0x36, 0xd6, 0xae, 0x49, 0xdb, 0x4e, 0xc4, 0xe9, 0x23, 0xca, 0x7c, 0xff, 0xff,
                                       0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
                                       0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0x3f, 0x00};
        memcpy(t, good, 114);
        for (int i = 0; i < 57; i++) { c += (unsigned)t[57 + i] + lb[i]; t[57 + i] = (uint8_t)c; c >>= 8; }
        CHECK(!ed448_verify(t, msg, 10, NULL, 0, pk), "S + l rejected");
    }
    memcpy(t, good, 114); t[56] |= 0x01; CHECK(!ed448_verify(t, msg, 10, NULL, 0, pk), "R with a low bit of its last byte set rejected");
    memcpy(t, pk, 57); t[56] |= 0x40; CHECK(!ed448_verify(good, msg, 10, NULL, 0, t), "key with a low bit of its last byte set rejected");
    {   /* identity with the sign bit: x = 0 and sign 1 */
        uint8_t id[57] = {1};
        id[56] = 0x80;
        CHECK(!ed448_verify(good, msg, 10, NULL, 0, id), "x = 0 with the sign bit set rejected");
    }
    {   /* y = p, non-canonical */
        uint8_t np[57];
        memset(np, 0xff, 56); np[28] = 0xfe; np[56] = 0;
        CHECK(!ed448_verify(good, msg, 10, NULL, 0, np), "y = p rejected");
    }
}

static void test_x448(void)
{
    uint8_t k[56], u[56], want[56], out[56], a[56], b[56], pa[56], pb[56];
    int bad = 0;
    printf("X448: OpenSSL, reference, RFC 7748\n");
    for (size_t i = 0; i < sizeof ED448_KAT_X448 / sizeof ED448_KAT_X448[0]; i++) {
        unhex(k, ED448_KAT_X448[i].k); unhex(u, ED448_KAT_X448[i].u); unhex(want, ED448_KAT_X448[i].out);
        int nz = x448(out, k, u);
        int want_nz = 0;
        for (int j = 0; j < 56; j++) want_nz |= want[j];
        bad += memcmp(out, want, 56) != 0 || nz != (want_nz != 0);
    }
    CHECK(bad == 0, "shared secrets, u at and above p, u = 0 and 1 (zero output reported)");
    for (size_t i = 0; i < sizeof ED448_KAT_X448_ITER / sizeof ED448_KAT_X448_ITER[0]; i++) {
        memset(k, 0, 56); k[0] = 5; memcpy(u, k, 56);
        for (int it = 0; it < ED448_KAT_X448_ITER[i].iterations; it++) {
            x448(out, k, u);
            memcpy(u, k, 56); memcpy(k, out, 56);
        }
        unhex(want, ED448_KAT_X448_ITER[i].k);
        CHECK(memcmp(k, want, 56) == 0, "RFC 7748 iterations (1 and 1000)");
    }
    rng_bytes(a, 56); rng_bytes(b, 56);
    x448_pubkey(pa, a); x448_pubkey(pb, b);
    x448(out, a, pb); x448(want, b, pa);
    CHECK(memcmp(out, want, 56) == 0, "Diffie-Hellman agreement");
}

int main(void)
{
    test_field();
    test_base();
    test_signatures();
    test_verify_edges();
    test_x448();
    printf("%d checks, %d failures\n", checks, failures);
    return failures != 0;
}
