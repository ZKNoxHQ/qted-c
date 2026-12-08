/* QtEd, P-521 (this project), wolfSSL P-521 and libsecp256k1: same compiler, same flags, same core,
 * same timing loop.
 *
 * Every operation goes from serialized inputs to serialized outputs unless the line says "parsed".
 * Each measure is the median (and the minimum) over BATCHES batches; inputs cycle through SETS distinct
 * keys, messages and signatures so that variable-time code does not see a single input.
 * Build and run with "make compare" in c/. */
#define _GNU_SOURCE
#include "../src/qted.h"
#include "../p521/p521.h"
#include <secp256k1.h>
#include <secp256k1_ecdh.h>
#include <secp256k1_extrakeys.h>
#include <secp256k1_schnorrsig.h>
#include <wolfssl/wolfcrypt/settings.h>
#include <wolfssl/wolfcrypt/ecc.h>
#include <wolfssl/wolfcrypt/random.h>
#include <wolfssl/version.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <x86intrin.h>

#define SETS 64
#define BATCHES 41
#define BATCH_NS 4e6
#define MSG_BYTES 32

#ifndef BENCH_FLAGS
#define BENCH_FLAGS "?"
#endif

/* ------------------------------------------------------------------ inputs */
static uint8_t msgs[SETS][MSG_BYTES], digests[SETS][64];

static uint8_t q_seed[SETS][QTED_SEED_BYTES], q_pk[SETS][QTED_PK_BYTES], q_sig[SETS][QTED_SIG_BYTES], q_scalar[SETS][64];
static qted_keypair q_kp[SETS];

static uint8_t p_sk[SETS][66], p_pk[SETS][132], p_ecdsa[SETS][132], p_schnorr[SETS][198];
static p521_keypair p_kp[SETS];

static WC_RNG w_rng;
static ecc_key w_key[SETS];                      /* private keys, imported once (as a key pair) */
static uint8_t w_sig[SETS][132];

static secp256k1_context *ctx;
static uint8_t s_sk[SETS][32], s_pub65[SETS][65], s_xonly32[SETS][32], s_ecdsa64[SETS][64], s_schnorr64[SETS][64];
static secp256k1_pubkey s_pub[SETS];
static secp256k1_xonly_pubkey s_xonly[SETS];
static secp256k1_keypair s_kp[SETS];
static secp256k1_ecdsa_signature s_ecdsa[SETS];

static uint8_t out[256];
static int ok = 1;

static uint64_t prng_state = UINT64_C(0x243f6a8885a308d3);
static uint64_t splitmix(void)
{
    uint64_t z = (prng_state += UINT64_C(0x9e3779b97f4a7c15));
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    return z ^ (z >> 31);
}
static void fill(uint8_t *p, size_t n) { for (size_t i = 0; i < n; i++) p[i] = (uint8_t)splitmix(); }

/* ------------------------------------------------------------------ wolfSSL helpers, bytes to bytes */
static int w_pubkey(uint8_t pk[132], const uint8_t sk[66])
{
    ecc_key k;
    word32 lx = 66, ly = 66;
    int r = wc_ecc_init(&k) == 0 && wc_ecc_import_private_key_ex(sk, 66, NULL, 0, &k, ECC_SECP521R1) == 0
            && wc_ecc_make_pub_ex(&k, NULL, &w_rng) == 0 && wc_ecc_export_public_raw(&k, pk, &lx, pk + 66, &ly) == 0;
    wc_ecc_free(&k);
    return r;
}
static int w_sign(uint8_t sig[132], const uint8_t digest[64], ecc_key *key)
{
    mp_int r, s;
    int res = mp_init(&r) == 0 && mp_init(&s) == 0 && wc_ecc_sign_hash_ex(digest, 64, &w_rng, key, &r, &s) == 0
              && mp_to_unsigned_bin_len(&r, sig, 66) == 0 && mp_to_unsigned_bin_len(&s, sig + 66, 66) == 0;
    mp_clear(&r); mp_clear(&s);
    return res;
}
static int w_verify(const uint8_t sig[132], const uint8_t digest[64], const uint8_t pk[132])
{
    ecc_key k;
    mp_int r, s;
    int valid = 0;
    int res = wc_ecc_init(&k) == 0 && wc_ecc_import_unsigned(&k, pk, pk + 66, NULL, ECC_SECP521R1) == 0
              && mp_init(&r) == 0 && mp_init(&s) == 0 && mp_read_unsigned_bin(&r, sig, 66) == 0
              && mp_read_unsigned_bin(&s, sig + 66, 66) == 0 && wc_ecc_verify_hash_ex(&r, &s, digest, 64, &valid, &k) == 0;
    mp_clear(&r); mp_clear(&s);
    wc_ecc_free(&k);
    return res && valid;
}
static int w_ecdh(uint8_t secret[66], ecc_key *priv, const uint8_t pk[132])
{
    ecc_key k;
    word32 len = 66;
    int res = wc_ecc_init(&k) == 0 && wc_ecc_import_unsigned(&k, pk, pk + 66, NULL, ECC_SECP521R1) == 0
              && wc_ecc_shared_secret(priv, &k, secret, &len) == 0 && len == 66;
    wc_ecc_free(&k);
    return res;
}

static void setup(void)
{
    ctx = secp256k1_context_create(SECP256K1_CONTEXT_NONE);
    ok &= wc_InitRng(&w_rng) == 0;
    for (unsigned i = 0; i < SETS; i++) {
        size_t len = 65;
        uint8_t s1[132];
        fill(msgs[i], MSG_BYTES);
        fill(digests[i], 64);
        fill(q_seed[i], sizeof q_seed[i]);
        fill(q_scalar[i], sizeof q_scalar[i]);
        qted_keypair_create(&q_kp[i], q_seed[i]);
        memcpy(q_pk[i], q_kp[i].pk, QTED_PK_BYTES);
        qted_sign_keypair(q_sig[i], msgs[i], MSG_BYTES, &q_kp[i]);

        do { fill(p_sk[i], 66); p_sk[i][0] &= 1; } while (!p521_pubkey_create(p_pk[i], p_sk[i]));
        ok &= p521_ecdsa_sign(p_ecdsa[i], digests[i], p_sk[i]);
        p521_schnorr_keypair_create(&p_kp[i], q_seed[i]);
        p521_schnorr_sign(p_schnorr[i], msgs[i], MSG_BYTES, &p_kp[i]);

        ok &= wc_ecc_init(&w_key[i]) == 0;
        ok &= wc_ecc_import_private_key_ex(p_sk[i], 66, NULL, 0, &w_key[i], ECC_SECP521R1) == 0;
        ok &= wc_ecc_make_pub_ex(&w_key[i], NULL, &w_rng) == 0;
        ok &= wc_ecc_set_rng(&w_key[i], &w_rng) == 0;
        ok &= w_sign(w_sig[i], digests[i], &w_key[i]);
        /* the two P-521 implementations agree: keys, signatures of each other, shared secrets */
        ok &= w_pubkey(s1, p_sk[i]) && !memcmp(s1, p_pk[i], 132);
        ok &= p521_ecdsa_verify(w_sig[i], digests[i], p_pk[i]) && w_verify(p_ecdsa[i], digests[i], p_pk[i]);

        do fill(s_sk[i], 32); while (!secp256k1_ec_seckey_verify(ctx, s_sk[i]));
        ok &= secp256k1_ec_pubkey_create(ctx, &s_pub[i], s_sk[i]);
        ok &= secp256k1_ec_pubkey_serialize(ctx, s_pub65[i], &len, &s_pub[i], SECP256K1_EC_UNCOMPRESSED);
        ok &= secp256k1_keypair_create(ctx, &s_kp[i], s_sk[i]);
        ok &= secp256k1_keypair_xonly_pub(ctx, &s_xonly[i], NULL, &s_kp[i]);
        ok &= secp256k1_xonly_pubkey_serialize(ctx, s_xonly32[i], &s_xonly[i]);
        ok &= secp256k1_ecdsa_sign(ctx, &s_ecdsa[i], msgs[i], s_sk[i], NULL, NULL);
        ok &= secp256k1_ecdsa_signature_serialize_compact(ctx, s_ecdsa64[i], &s_ecdsa[i]);
        ok &= secp256k1_schnorrsig_sign32(ctx, s_schnorr64[i], msgs[i], &s_kp[i], NULL);
    }
    for (unsigned i = 0; i < SETS; i++) {                   /* shared secrets of both P-521 implementations */
        uint8_t a[66], b[66];
        ok &= p521_ecdh(a, p_sk[i], p_pk[(i + 1) % SETS]) && w_ecdh(b, &w_key[i], p_pk[(i + 1) % SETS]) && !memcmp(a, b, 66);
    }
    if (!ok) printf("ERROR: setup or cross-check failed\n");
}

/* ------------------------------------------------------------------ operations */
static void q_keygen(unsigned i) { qted_keygen(out, q_seed[i]); }
static void q_sign_kp(unsigned i) { qted_sign_keypair(out, msgs[i], MSG_BYTES, &q_kp[i]); }
static void q_verify(unsigned i) { ok &= qted_verify(q_sig[i], msgs[i], MSG_BYTES, q_pk[i]); }
static void q_mul(unsigned i) { ok &= qted_point_mul(out, q_scalar[i], q_pk[(i + 1) % SETS]); }

static void p_keygen(unsigned i) { ok &= p521_pubkey_create(out, p_sk[i]); }
static void p_ecdsa_sign(unsigned i) { ok &= p521_ecdsa_sign(out, digests[i], p_sk[i]); }
static void p_ecdsa_verify(unsigned i) { ok &= p521_ecdsa_verify(p_ecdsa[i], digests[i], p_pk[i]); }
static void p_schnorr_sign(unsigned i) { p521_schnorr_sign(out, msgs[i], MSG_BYTES, &p_kp[i]); }
static void p_schnorr_verify(unsigned i) { ok &= p521_schnorr_verify(p_schnorr[i], msgs[i], MSG_BYTES, p_kp[i].pk); }
static void p_ecdh(unsigned i) { ok &= p521_ecdh(out, p_sk[i], p_pk[(i + 1) % SETS]); }

static void w_keygen_op(unsigned i) { ok &= w_pubkey(out, p_sk[i]); }
static void w_sign_op(unsigned i) { ok &= w_sign(out, digests[i], &w_key[i]); }
static void w_verify_op(unsigned i) { ok &= w_verify(w_sig[i], digests[i], p_pk[i]); }
static void w_ecdh_op(unsigned i) { ok &= w_ecdh(out, &w_key[i], p_pk[(i + 1) % SETS]); }

static void s_keygen(unsigned i)
{
    secp256k1_pubkey pk;
    size_t len = 65;
    ok &= secp256k1_ec_pubkey_create(ctx, &pk, s_sk[i]);
    ok &= secp256k1_ec_pubkey_serialize(ctx, out, &len, &pk, SECP256K1_EC_UNCOMPRESSED);
}
static void s_ecdsa_sign(unsigned i)
{
    secp256k1_ecdsa_signature sig;
    ok &= secp256k1_ecdsa_sign(ctx, &sig, msgs[i], s_sk[i], NULL, NULL);
    ok &= secp256k1_ecdsa_signature_serialize_compact(ctx, out, &sig);
}
static void s_ecdsa_verify(unsigned i)
{
    secp256k1_pubkey pk;
    secp256k1_ecdsa_signature sig;
    ok &= secp256k1_ec_pubkey_parse(ctx, &pk, s_pub65[i], 65);
    ok &= secp256k1_ecdsa_signature_parse_compact(ctx, &sig, s_ecdsa64[i]);
    ok &= secp256k1_ecdsa_verify(ctx, &sig, msgs[i], &pk);
}
static void s_schnorr_sign(unsigned i) { ok &= secp256k1_schnorrsig_sign32(ctx, out, msgs[i], &s_kp[i], NULL); }
static void s_schnorr_verify(unsigned i)
{
    secp256k1_xonly_pubkey pk;
    ok &= secp256k1_xonly_pubkey_parse(ctx, &pk, s_xonly32[i]);
    ok &= secp256k1_schnorrsig_verify(ctx, s_schnorr64[i], msgs[i], MSG_BYTES, &pk);
}
static void s_ecdh(unsigned i)
{
    secp256k1_pubkey pk;
    ok &= secp256k1_ec_pubkey_parse(ctx, &pk, s_pub65[(i + 1) % SETS], 65);
    ok &= secp256k1_ecdh(ctx, out, &pk, s_sk[i], NULL, NULL);
}

/* ------------------------------------------------------------------ timing */
static double now_ns(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return 1e9 * (double)t.tv_sec + (double)t.tv_nsec;
}

static int cmp_double(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

typedef struct { double med_ns, min_ns, med_cycles; } result;

static result measure(const char *lib, const char *name, void (*f)(unsigned))
{
    double ns[BATCHES], cyc[BATCHES], t0, t1;
    unsigned iters = SETS, k = 0;
    result r;

    for (unsigned i = 0; i < SETS; i++) f(i);                       /* warm-up, also of the tables */
    t0 = now_ns();
    for (unsigned i = 0; i < SETS; i++) f(i);
    t1 = now_ns();
    while ((t1 - t0) / SETS * iters < BATCH_NS) iters += SETS;      /* whole cycles through the inputs */
    for (int b = 0; b < BATCHES; b++) {
        uint64_t c0, c1;
        t0 = now_ns();
        c0 = __rdtsc();
        for (unsigned i = 0; i < iters; i++) { f(k); k = k + 1 == SETS ? 0 : k + 1; }
        c1 = __rdtsc();
        t1 = now_ns();
        ns[b] = (t1 - t0) / iters;
        cyc[b] = (double)(c1 - c0) / iters;
    }
    qsort(ns, BATCHES, sizeof ns[0], cmp_double);
    qsort(cyc, BATCHES, sizeof cyc[0], cmp_double);
    r.med_ns = ns[BATCHES / 2]; r.min_ns = ns[0]; r.med_cycles = cyc[BATCHES / 2];
    printf("%-11s %-40s %9.2f %9.2f %10.0f %9.0f\n", lib, name, r.med_ns / 1e3, r.min_ns / 1e3, r.med_cycles, 1e9 / r.med_ns);
    fflush(stdout);
    return r;
}

static void ratio(const char *what, result a, result b)
{
    printf("  %-62s %6.2f %6.2f\n", what, a.min_ns / b.min_ns, a.med_ns / b.med_ns);
}

int main(void)
{
    result qk, qs, qv, qm, pk, pes, pev, pss, psv, pdh, wk, ws, wv, wdh, sk, ses, sev, sss, ssv, sdh;
    char model[128] = "unknown";
    FILE *f = fopen("/proc/cpuinfo", "r");
    if (f) {
        char line[256];
        while (fgets(line, sizeof line, f))
            if (!strncmp(line, "model name", 10)) {
                char *p = strchr(line, ':');
                if (p) { snprintf(model, sizeof model, "%s", p + 2); model[strcspn(model, "\n")] = 0; }
                break;
            }
        fclose(f);
    }
    setup();
    printf("cpu      : %s\n", model);
    printf("compiler : %s, flags %s (all four libraries)\n", __VERSION__, BENCH_FLAGS);
    printf("libraries: QtEd and P-521 of this project, wolfSSL %s (SP x86-64 assembly), libsecp256k1\n", LIBWOLFSSL_VERSION_STRING);
    printf("messages : %d bytes (QtEd, Schnorr), 64-byte digests (P-521 ECDSA), 32-byte digests (secp256k1 ECDSA)\n", MSG_BYTES);
    printf("timing   : median and minimum over %d batches of at least %.0f ms\n\n", BATCHES, BATCH_NS / 1e6);
    printf("%-11s %-40s %9s %9s %10s %9s\n", "library", "operation", "med us", "min us", "med cycles", "op/s");

    qk = measure("QtEd", "keygen (seed -> public key)", q_keygen);
    qs = measure("QtEd", "sign (key pair)", q_sign_kp);
    qv = measure("QtEd", "verify", q_verify);
    qm = measure("QtEd", "variable-base mult (validates point)", q_mul);
    pk = measure("P-521", "keygen (secret -> public key)", p_keygen);
    pes = measure("P-521", "ECDSA sign", p_ecdsa_sign);
    pev = measure("P-521", "ECDSA verify", p_ecdsa_verify);
    pss = measure("P-521", "Schnorr sign (key pair), as QtEd", p_schnorr_sign);
    psv = measure("P-521", "Schnorr verify, as QtEd", p_schnorr_verify);
    pdh = measure("P-521", "ECDH (validates point)", p_ecdh);
    wk = measure("wolfSSL", "P-521 keygen (secret -> public key)", w_keygen_op);
    ws = measure("wolfSSL", "P-521 ECDSA sign (key pair)", w_sign_op);
    wv = measure("wolfSSL", "P-521 ECDSA verify", w_verify_op);
    wdh = measure("wolfSSL", "P-521 ECDH", w_ecdh_op);
    sk = measure("secp256k1", "keygen (secret -> public key)", s_keygen);
    ses = measure("secp256k1", "ECDSA sign", s_ecdsa_sign);
    sss = measure("secp256k1", "Schnorr BIP340 sign (key pair)", s_schnorr_sign);
    sev = measure("secp256k1", "ECDSA verify", s_ecdsa_verify);
    ssv = measure("secp256k1", "Schnorr BIP340 verify", s_schnorr_verify);
    sdh = measure("secp256k1", "ECDH", s_ecdh);

    printf("\nTime ratios %58s %6s\n", "minimum", "median");
    printf("P-521 of this project against wolfSSL (wolfSSL / this project)\n");
    ratio("keygen", wk, pk);
    ratio("ECDSA sign", ws, pes);
    ratio("ECDSA verify", wv, pev);
    ratio("ECDH", wdh, pdh);
    printf("QtEd against P-521 of this project (P-521 / QtEd), same Schnorr construction\n");
    ratio("keygen", pk, qk);
    ratio("sign", pss, qs);
    ratio("verify", psv, qv);
    ratio("variable-base mult / ECDH", pdh, qm);
    printf("QtEd against secp256k1 (QtEd / secp256k1)\n");
    ratio("keygen", qk, sk);
    ratio("sign / Schnorr sign", qs, sss);
    ratio("sign / ECDSA sign", qs, ses);
    ratio("verify / Schnorr verify", qv, ssv);
    ratio("verify / ECDSA verify", qv, sev);
    ratio("variable-base mult / ECDH", qm, sdh);
    if (!ok) { printf("\nERROR: an operation failed\n"); return 1; }
    return 0;
}
