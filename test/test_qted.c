/* Self tests of the C implementation: known answers from the Python reference, algebraic
 * consistency of the endomorphisms and of the fixed-base multiplication, rejection cases. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../src/ed.h"
#include "../src/keccak.h"
#include "../src/qted.h"
#include "../src/qted_constants.h"
#include "../src/sc.h"
#include "qted_kat.h"

static int failures = 0, checks = 0;
#define CHECK(cond, what) do { checks++; if (!(cond)) { failures++; printf("  FAIL %s (line %d)\n", what, __LINE__); } } while (0)

static size_t unhex(uint8_t *out, const char *s)
{
    size_t n = strlen(s) / 2;
    for (size_t i = 0; i < n; i++) { unsigned v; sscanf(s + 2 * i, "%2x", &v); out[i] = (uint8_t)v; }
    return n;
}

/* deterministic byte stream for the randomized tests */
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

static void rand_scalar(uint64_t k[SC_LIMBS])
{
    uint8_t b[128];
    rng_bytes(b, sizeof b);
    sc_reduce_bytes(k, b, 128);
}

static int pt_equal(const ed_pt *p, const ed_pt *q)
{
    fp2 x, y;
    ed_to_affine(&x, &y, q);
    return ed_eq_affine(p, &x, &y);
}

/* plain double-and-add on [k]P, P given in extended coordinates */
static void naive_mul(ed_pt *r, const uint64_t k[SC_LIMBS], const ed_pt *p)
{
    ed_cached c;
    ed_pt q;
    ed_to_cached(&c, p);
    ed_identity(&q);
    for (int i = 64 * SC_LIMBS - 1; i >= 0; i--) {
        ed_dbl(&q, &q);
        if ((k[i / 64] >> (i % 64)) & 1) ed_add(&q, &q, &c);
    }
    *r = q;
}

static void test_field(void)
{
    uint8_t b[32], c[32];
    fp x, y, z, one;
    printf("field\n");
    fp_set_u64(&one, 1);
    for (int i = 0; i < 200; i++) {
        rng_bytes(b, 32); b[0] &= 0x7f;
        if (!fp_frombytes(&x, b)) continue;
        fp_inv(&y, &x); fp_mul(&z, &x, &y);
        CHECK(fp_iszero(&x) || fp_eq(&z, &one), "x * x^-1 = 1");
        fp_tobytes(c, &x);
        CHECK(memcmp(b, c, 32) == 0, "encoding round trip");
        fp_sqr(&y, &x);
        CHECK(fp_iszero(&x) || fp_legendre_vartime(&y), "x^2 is a square");
    }
    /* canonical encodings: p - 1 accepted, p, p + 1, 2^255 - 1 and 2^255 rejected */
    memset(b, 0xff, 32); b[0] = 0x7f; b[31] = 0xec;
    CHECK(fp_frombytes(&x, b) == 1, "p - 1 accepted");
    b[31] = 0xed; CHECK(fp_frombytes(&x, b) == 0, "p rejected");
    b[31] = 0xee; CHECK(fp_frombytes(&x, b) == 0, "p + 1 rejected");
    b[31] = 0xff; CHECK(fp_frombytes(&x, b) == 0, "2^255 - 1 rejected");
    memset(b, 0, 32); b[0] = 0x80; CHECK(fp_frombytes(&x, b) == 0, "2^255 rejected");
    /* inversion (divsteps) against a^(p-2): random values, unreduced inputs, small and extreme values */
    {
        int bad = 0;
        fp v;
        for (int i = 0; i < 20000; i++) {
            rng_bytes(b, 32); b[0] &= 0x7f;
            if (!fp_frombytes(&x, b)) continue;
            if (i & 1) { fp_add_nc(&x, &x, &x); fp_add_nc(&x, &x, &x); }      /* loose limbs, value 4x */
            fp_inv(&y, &x); fp_inv_fermat(&z, &x);
            bad += !fp_eq(&y, &z);
            fp_tobytes(b, &y); fp_tobytes(c, &z);
            bad += memcmp(b, c, 32) != 0;
        }
        CHECK(bad == 0, "inversion equals a^(p-2) on random values");
        for (uint64_t k = 0; k < 600; k++) {
            fp_set_u64(&x, k < 300 ? k : (uint64_t)0 - k);                    /* 0..299 and 2^64 - k */
            if (k % 3 == 1) fp_neg(&x, &x);                                   /* p - k */
            if (k % 3 == 2) { fp_set_u64(&v, 1); for (uint64_t j = 0; j < k % 255; j++) fp_add(&v, &v, &v); x = v; }  /* powers of two */
            fp_inv(&y, &x); fp_inv_fermat(&z, &x);
            bad += !fp_eq(&y, &z);
            fp_mul(&z, &x, &y);
            bad += !(fp_iszero(&x) ? fp_iszero(&y) : fp_eq(&z, &one));
        }
        CHECK(bad == 0, "inversion on small values, their opposites and powers of two; inverse of 0 is 0");
    }
    /* 2 is a non-residue, -1 is a residue */
    fp_set_u64(&x, 2); CHECK(!fp_legendre_vartime(&x), "2 is not a square mod p");
    fp_neg(&x, &one); CHECK(fp_legendre_vartime(&x), "-1 is a square mod p");
}

static void test_hash(void)
{
    static uint8_t d[3][700];
    uint8_t a[128], b[128];
    int bad = 0;
    printf("hash\n");
    for (int i = 0; i < 3; i++) rng_bytes(d[i], sizeof d[i]);
    /* every total length around the block boundaries (136 bytes), split over the three segments */
    for (size_t n = 0; n < 700; n++) {
        size_t n1 = n % 3 == 0 ? n : n / 2, n2 = n % 3 == 0 ? 0 : (n - n1) / 2, n3 = n % 3 == 0 ? 0 : n - n1 - n2;
        for (int count = 1; count <= 4; count++) {
            uint8_t tag = (uint8_t)(n * 7 + 253);                       /* includes tags that wrap */
            memset(a, 0xaa, sizeof a); memset(b, 0xaa, sizeof b);
            keccak256_tagged(a, count, tag, d[0], n1, d[1], n2, d[2], n3);
            keccak256_tagged_ref(b, count, tag, d[0], n1, d[1], n2, d[2], n3);
            bad += memcmp(a, b, sizeof a) != 0;
        }
    }
    CHECK(bad == 0, "four-way hashing equals the sequential hashes");
}

static void test_scalars(void)
{
    uint8_t kb[64], eb[24];
    uint64_t k[SC_LIMBS], d[4][SC_MINI_LIMBS], e[3];
    printf("scalars\n");
    for (int i = 0; i < QTED_DEC_KAT_COUNT; i++) {
        const char *exp[4] = {QTED_DEC_KAT[i].k0, QTED_DEC_KAT[i].k1, QTED_DEC_KAT[i].k2, QTED_DEC_KAT[i].k3};
        unhex(kb, QTED_DEC_KAT[i].k);
        sc_frombytes(k, kb);
        sc_decompose(d, k);
        for (int j = 0; j < 4; j++) {
            unhex(eb, exp[j]);
            for (int l = 0; l < 3; l++) { e[l] = 0; for (int m = 0; m < 8; m++) e[l] |= (uint64_t)eb[23 - (8 * l + m)] << (8 * m); }
            CHECK(memcmp(e, d[j], sizeof e) == 0, "decomposition matches the reference");
        }
    }
    /* N reduces to 0, N - 1 is canonical, N is not */
    sc_tobytes(kb, SC_N);
    sc_reduce_bytes(k, kb, 64);
    CHECK((k[0] | k[1] | k[2] | k[3] | k[4] | k[5] | k[6] | k[7]) == 0, "N mod N = 0");
    CHECK(!sc_is_canonical_vartime(SC_N), "N is not canonical");
    memcpy(k, SC_N, sizeof k); k[0] -= 1;
    CHECK(sc_is_canonical_vartime(k), "N - 1 is canonical");
}

static void test_group(void)
{
    uint8_t lb[64], mb[64];
    uint64_t lam[SC_LIMBS], mu[SC_LIMBS], k[SC_LIMBS], kl[SC_LIMBS], zero[SC_LIMBS] = {0}, one[SC_LIMBS] = {1};
    ed_pt G, P, Q, R;
    fp2 x, y;
    printf("group law and endomorphisms\n");
    unhex(lb, QTED_LAMBDA); unhex(mb, QTED_MU);
    sc_frombytes(lam, lb); sc_frombytes(mu, mb);
    ed_from_affine(&G, &ED_G_IMG[0].x, &ED_G_IMG[0].y);
    CHECK(ed_on_curve(&ED_G_IMG[0].x, &ED_G_IMG[0].y), "G is on the curve");
    CHECK(ed_in_subgroup_vartime(&ED_G_IMG[0].x, &ED_G_IMG[0].y), "G has order N (2-descent)");
    naive_mul(&P, SC_N, &G);
    fp2_set_u64(&x, 0); fp2_set_u64(&y, 1);
    CHECK(ed_eq_affine(&P, &x, &y), "[N]G = O");
    ed_base_mul(&P, zero); CHECK(ed_eq_affine(&P, &x, &y), "[0]G = O");
    ed_base_mul(&P, one);  CHECK(pt_equal(&P, &G), "[1]G = G");
    for (int i = 0; i < 12; i++) {
        rand_scalar(k);
        ed_base_mul(&P, k);
        naive_mul(&Q, k, &G);
        CHECK(pt_equal(&P, &Q), "4-GLV fixed-base multiplication = double-and-add");
        ed_to_affine(&x, &y, &P);
        CHECK(ed_on_curve(&x, &y) && ed_in_subgroup_vartime(&x, &y), "[k]G on the curve, in the subgroup");
        /* psi(P) = [lambda k]G, Psi(P) = [mu k]G, psi(Psi(P)) = [lambda mu k]G */
        ed_psi(&Q, &P);
        sc_muladd(kl, k, lam, zero); ed_base_mul(&R, kl);
        CHECK(pt_equal(&Q, &R), "psi = [lambda]");
        ed_Psi_affine(&Q, &x, &y);
        sc_muladd(kl, k, mu, zero); ed_base_mul(&R, kl);
        CHECK(pt_equal(&Q, &R), "Psi = [mu]");
        ed_psi(&Q, &Q);
        sc_muladd(kl, kl, lam, zero); ed_base_mul(&R, kl);
        CHECK(pt_equal(&Q, &R), "psi o Psi = [lambda mu]");
        /* the point shifted by the 2-torsion point (0, -1) is on the curve, outside the subgroup */
        fp2_neg(&x, &x); fp2_neg(&y, &y);
        CHECK(ed_on_curve(&x, &y) && !ed_in_subgroup_vartime(&x, &y), "P + (0,-1) rejected by the subgroup test");
    }
}

static void test_kat(void)
{
    static uint8_t msg[2048];
    uint8_t seed[32], pk[128], sig[192], pk2[128], sig2[192];
    printf("known answers (Python reference)\n");
    for (int i = 0; i < QTED_KAT_COUNT; i++) {
        size_t mlen = unhex(msg, QTED_KAT[i].msg);
        unhex(seed, QTED_KAT[i].seed); unhex(pk, QTED_KAT[i].pk); unhex(sig, QTED_KAT[i].sig);
        qted_keygen(pk2, seed);
        CHECK(memcmp(pk, pk2, 128) == 0, "public key");
        qted_sign(sig2, msg, mlen, seed);
        CHECK(memcmp(sig, sig2, 192) == 0, "signature");
        CHECK(qted_verify(sig, msg, mlen, pk) == 1, "verification");
        CHECK(qted_pk_is_valid(pk) == 1, "public key validation");
        {
            qted_keypair kp;
            qted_keypair_create(&kp, seed);
            qted_sign_keypair(sig2, msg, mlen, &kp);
            CHECK(memcmp(kp.pk, pk, 128) == 0 && memcmp(sig, sig2, 192) == 0, "keypair API gives the same key and signature");
        }
    }
}

/* variable-base multiplication: [k]P against double-and-add, and the Diffie-Hellman identity */
/* internal model E': phihat o phi = [2] on random points of E, and phi is a homomorphism */
static void test_isogeny(void)
{
    uint64_t k[SC_LIMBS];
    ed_pt P, R, P2, S, T2, U, V;
    ed_cached c;
    int bad = 0;
    printf("internal model E' (2-isogenous, a = -1)\n");
    for (int i = 0; i < 16; i++) {
        rand_scalar(k); ed_base_mul(&P, k);
        rand_scalar(k); ed_base_mul(&R, k);
        ed_dbl(&P2, &P);
        ed_phi(&S, &P); ed_phihat(&T2, &S);
        bad += !pt_equal(&T2, &P2);                          /* phihat(phi(P)) = 2P */
        ed_to_cached(&c, &R); ed_add(&U, &P, &c);
        ed_phi(&U, &U); ed_phihat(&U, &U);                   /* phihat(phi(P + R)) = 2P + 2R */
        ed_dbl(&V, &R); ed_to_cached(&c, &V); ed_add(&V, &P2, &c);
        bad += !pt_equal(&U, &V);
    }
    CHECK(bad == 0, "phihat(phi(P)) = 2P and phi(P + R) maps to 2P + 2R");
    {
        ed_pt O, Oi;
        ed_identity(&O); ed_phi(&Oi, &O);
        CHECK(fp2_iszero(&Oi.X) && fp2_eq(&Oi.Y, &Oi.Z), "phi(O) = O");
    }
    {   /* [s]G - [h]A through E', h of 512 bits with both parities; then the key A + (0, -1) */
        uint64_t s[SC_LIMBS], h[SC_LIMBS];
        uint8_t hb[64];
        ed_pt A, W, Z;
        fp2 ax, ay;
        int bad_dm = 0, bad_t = 0;
        for (int i = 0; i < 8; i++) {
            rand_scalar(k); ed_base_mul(&A, k); ed_to_affine(&ax, &ay, &A);
            rand_scalar(s);
            rng_bytes(hb, 64); sc_frombytes(h, hb);
            h[0] = (h[0] & ~(uint64_t)1) | (uint64_t)(i & 1);
            naive_mul(&W, h, &A);
            fp2_neg(&W.X, &W.X); fp2_neg(&W.T, &W.T);
            ed_base_mul(&Z, s); ed_to_cached(&c, &W); ed_add(&W, &Z, &c);    /* W = [s]G - [h]A */
            ed_double_mul_vartime(&Z, s, h, &ax, &ay);
            bad_dm += !pt_equal(&Z, &W);
            fp2_neg(&ax, &ax); fp2_neg(&ay, &ay);                               /* A + (0, -1) */
            ed_double_mul_vartime(&Z, s, h, &ax, &ay);
            bad_t += !pt_equal(&Z, &W);
        }
        CHECK(bad_dm == 0, "[s]G - [h]A = double-and-add, 512-bit h");
        CHECK(bad_t == 0, "key A + T, T of order 2: the double multiplication gives [s]G - [h]A");
    }
}

static void test_point_mul(void)
{
    uint8_t sa[32], sb[32], pa[128], pb[128], ka[64], kb[64], s1[128], s2[128];
    uint64_t k[SC_LIMBS];
    ed_pt P, Q, R;
    fp2 x, y;
    printf("variable-base multiplication (4-GLV)\n");
    for (int i = 0; i < 12; i++) {
        rand_scalar(k); ed_base_mul(&P, k); ed_to_affine(&x, &y, &P);
        rng_bytes(ka, 64);                                   /* any 512-bit scalar */
        sc_frombytes(k, ka);
        ed_mul(&Q, k, &x, &y);
        naive_mul(&R, k, &P);
        CHECK(pt_equal(&Q, &R), "[k]P = double-and-add");
        ed_to_cached(&(ed_cached){0}, &Q);                   /* T of the result is defined */
    }
    memset(ka, 0, 64);
    rand_scalar(k); ed_base_mul(&P, k); ed_to_affine(&x, &y, &P);
    fp2_tobytes(pa, &x); fp2_tobytes(pa + 64, &y);
    CHECK(qted_point_mul(s1, ka, pa) == 1, "[0]P accepted");
    fp2_set_u64(&x, 0); fp2_set_u64(&y, 1); fp2_tobytes(s2, &x); fp2_tobytes(s2 + 64, &y);
    CHECK(memcmp(s1, s2, 128) == 0, "[0]P = O");
    for (int i = 0; i < 6; i++) {
        rng_bytes(sa, 32); rng_bytes(sb, 32); rng_bytes(ka, 64); rng_bytes(kb, 64);
        qted_keygen(pa, sa); qted_keygen(pb, sb);
        /* [ka]([kb]G') = [kb]([ka]G') with G' = pa */
        CHECK(qted_point_mul(s1, ka, pa) && qted_point_mul(s1, kb, s1), "point_mul chain");
        CHECK(qted_point_mul(s2, kb, pa) && qted_point_mul(s2, ka, s2), "point_mul chain");
        CHECK(memcmp(s1, s2, 128) == 0, "[ka][kb]P = [kb][ka]P");
    }
    unhex(pa, QTED_BAD_KEYS[0]);
    CHECK(qted_point_mul(s1, ka, pa) == 0, "point outside the subgroup rejected");
}

static void test_rejections(void)
{
    uint8_t seed[32], pk[128], sig[192], msg[64], t[192], r;
    printf("round trips and rejections\n");
    for (int i = 0; i < 60; i++) {
        size_t mlen;
        rng_bytes(seed, 32); rng_bytes(&r, 1); mlen = r % 65; rng_bytes(msg, mlen);
        qted_keygen(pk, seed);
        qted_sign(sig, msg, mlen, seed);
        CHECK(qted_verify(sig, msg, mlen, pk) == 1, "round trip");
        /* one bit flipped in the signature, the key, the message */
        memcpy(t, sig, 192); rng_bytes(&r, 1); t[r % 192] ^= (uint8_t)(1 << (i % 8));
        CHECK(qted_verify(t, msg, mlen, pk) == 0, "tampered signature rejected");
        memcpy(t, pk, 128); rng_bytes(&r, 1); t[r % 128] ^= (uint8_t)(1 << (i % 8));
        CHECK(qted_verify(sig, msg, mlen, t) == 0, "tampered key rejected");
        msg[0] ^= 1;
        CHECK(qted_verify(sig, msg, mlen ? mlen : 1, pk) == 0, "tampered message rejected");
        msg[0] ^= 1;
        /* s + N: same scalar modulo N, not canonical */
        {
            uint64_t s[SC_LIMBS], carry = 0;
            sc_frombytes(s, sig + 128);
            for (int j = 0; j < SC_LIMBS; j++) { unsigned __int128 u = (unsigned __int128)s[j] + SC_N[j] + carry; s[j] = (uint64_t)u; carry = (uint64_t)(u >> 64); }
            memcpy(t, sig, 128); sc_tobytes(t + 128, s);
            CHECK(carry == 0 && qted_verify(t, msg, mlen, pk) == 0, "s + N rejected");
        }
    }
    /* valid keys shifted by each of the three points of order 2 */
    for (int i = 0; i < QTED_BAD_KEY_COUNT; i++) {
        fp2 x, y;
        unhex(t, QTED_BAD_KEYS[i]);
        CHECK(fp2_frombytes(&x, t) && fp2_frombytes(&y, t + 64) && ed_on_curve(&x, &y), "shifted key is on the curve");
        CHECK(qted_pk_is_valid(t) == 0, "key outside the subgroup rejected by qted_pk_is_valid");
    }
    /* degenerate keys: identity, 2-torsion, point shifted by 2-torsion */
    memset(t, 0, 128); t[127] = 1;
    CHECK(qted_verify(sig, msg, 0, t) == 0 && qted_pk_is_valid(t) == 0, "identity key rejected");
    {
        fp2 x, y;
        fp2_frombytes(&x, pk); fp2_frombytes(&y, pk + 64);
        fp2_neg(&x, &x); fp2_neg(&y, &y);
        fp2_tobytes(t, &x); fp2_tobytes(t + 64, &y);
        CHECK(qted_pk_is_valid(t) == 0, "key with a 2-torsion component rejected by qted_pk_is_valid");
    }
}

static void test_tables(void)
{
    static uint8_t table[QTED_TABLE_BYTES];
    uint8_t pk[128], seed[32], digest[32], want[32];
    keccak256_ctx c;
    printf("precomputed tables\n");
    qted_gtable16(table);
    keccak256_init(&c); keccak256_update(&c, table, sizeof table); keccak256_final(&c, digest);
    unhex(want, QTED_GTABLE16_KECCAK);
    CHECK(memcmp(digest, want, 32) == 0, "G table of the two-table verifier");
    for (int k = 0; k < 2; k++) {
        unhex(seed, QTED_KAT[k].seed);
        qted_keygen(pk, seed);
        for (int kind = 0; kind < 2; kind++) {
            int ok = kind == 0 ? qted_table8(table, pk) : qted_table16(table, pk);
            keccak256_init(&c); keccak256_update(&c, table, sizeof table); keccak256_final(&c, digest);
            unhex(want, QTED_TABLE_KECCAK[k][kind]);
            CHECK(ok == 1 && memcmp(digest, want, 32) == 0, "key table matches the reference");
        }
        /* entry 16 of the joint table and entry 1 of the key table are -A */
        {
            fp2 x, ax;
            qted_table8(table, pk);
            fp2_frombytes(&x, table + 16 * 192); fp2_frombytes(&ax, pk); fp2_neg(&x, &x);
            CHECK(fp2_eq(&x, &ax) && memcmp(table + 16 * 192 + 64, pk + 64, 64) == 0, "entry 16 of table8 is -A");
            qted_table16(table, pk);
            fp2_frombytes(&x, table + 192); fp2_neg(&x, &x);
            CHECK(fp2_eq(&x, &ax) && memcmp(table + 192 + 64, pk + 64, 64) == 0, "entry 1 of table16 is -A");
        }
    }
    /* no table for an invalid key */
    unhex(pk, QTED_BAD_KEYS[0]);
    CHECK(qted_table8(table, pk) == 0 && qted_table16(table, pk) == 0, "no table for a key outside the subgroup");
}

int main(void)
{
    memset(rng_state, 0x42, sizeof rng_state);
    test_field();
    test_hash();
    test_scalars();
    test_group();
    test_kat();
    test_isogeny();
    test_rejections();
    test_tables();
    test_point_mul();
    printf("%d checks, %d failures\n", checks, failures);
    return failures != 0;
}
