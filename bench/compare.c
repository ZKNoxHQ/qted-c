/* QtEd, P-521 and Ed448 (this project), wolfSSL P-521 and Ed448, libdecaf Ed448 and libsecp256k1: same
 * compiler, same flags, same core, same timing loop.
 *
 * Every operation goes from serialized inputs to serialized outputs unless the line says "parsed".
 * Each measure is the median (and the minimum) over BATCHES batches; inputs cycle through SETS distinct
 * keys, messages and signatures so that variable-time code does not see a single input.
 * Build and run with "make compare" in c/. */
#define _GNU_SOURCE
#include "../src/qted.h"
#include "../p521/p521.h"
#include "../ed448/ed448.h"
#include <goldilocks/ed448.h>
#include <goldilocks/point_448.h>
#include <secp256k1.h>
#include <secp256k1_ecdh.h>
#include <secp256k1_extrakeys.h>
#include <secp256k1_schnorrsig.h>
#include <wolfssl/wolfcrypt/settings.h>
#include <wolfssl/wolfcrypt/ecc.h>
#include <wolfssl/wolfcrypt/ed448.h>
#include <wolfssl/wolfcrypt/curve448.h>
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

static uint8_t e_sk[SETS][57], e_pk[SETS][57], e_sig[SETS][114], x_k[SETS][56], x_pub[SETS][56];
static ed448_keypair e_kp[SETS];
static ed448_key we_key[SETS];
static curve448_key wx_key[SETS];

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

/* wolfSSL Ed448 and X448, bytes to bytes */
static int we_pubkey(uint8_t pk[57], const uint8_t sk[57])
{
    ed448_key k;
    int r = wc_ed448_init(&k) == 0 && wc_ed448_import_private_only(sk, 57, &k) == 0 && wc_ed448_make_public(&k, pk, 57) == 0;
    wc_ed448_free(&k);
    return r;
}
static int we_verify(const uint8_t sig[114], const uint8_t *msg, size_t mlen, const uint8_t pk[57])
{
    ed448_key k;
    int res = 0, r = wc_ed448_init(&k) == 0 && wc_ed448_import_public(pk, 57, &k) == 0
                     && wc_ed448_verify_msg(sig, 114, msg, (word32)mlen, &res, &k, NULL, 0) == 0;
    wc_ed448_free(&k);
    return r && res == 1;
}
static int wx_shared(uint8_t out[56], curve448_key *priv, const uint8_t pk[56])
{
    curve448_key k;
    word32 len = 56;
    int r = wc_curve448_init(&k) == 0 && wc_curve448_import_public_ex(pk, 56, &k, EC448_LITTLE_ENDIAN) == 0
            && wc_curve448_shared_secret_ex(priv, &k, out, &len, EC448_LITTLE_ENDIAN) == 0 && len == 56;
    wc_curve448_free(&k);
    return r;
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
    for (unsigned i = 0; i < SETS; i++) {                   /* Ed448 and X448: the three implementations agree */
        uint8_t s1[114], s2[114], s3[114];
        word32 l = 114;
        fill(e_sk[i], 57);
        fill(x_k[i], 56);
        ed448_keypair_create(&e_kp[i], e_sk[i]);
        memcpy(e_pk[i], e_kp[i].pk, 57);
        ok &= ed448_sign_keypair(e_sig[i], msgs[i], MSG_BYTES, NULL, 0, &e_kp[i]);
        goldilocks_ed448_derive_public_key(s1, e_sk[i]);
        ok &= we_pubkey(s2, e_sk[i]) && !memcmp(s1, e_pk[i], 57) && !memcmp(s2, e_pk[i], 57);
        goldilocks_ed448_sign(s1, e_sk[i], e_pk[i], msgs[i], MSG_BYTES, 0, NULL, 0);
        ok &= wc_ed448_init(&we_key[i]) == 0 && wc_ed448_import_private_key(e_sk[i], 57, e_pk[i], 57, &we_key[i]) == 0;
        ok &= wc_ed448_sign_msg(msgs[i], MSG_BYTES, s2, &l, &we_key[i], NULL, 0) == 0;
        ok &= !memcmp(s1, e_sig[i], 114) && !memcmp(s2, e_sig[i], 114);
        memcpy(s3, e_sig[i], 114); s3[60] ^= 1;
        ok &= goldilocks_ed448_verify(e_sig[i], e_pk[i], msgs[i], MSG_BYTES, 0, NULL, 0) == GOLDILOCKS_SUCCESS
              && we_verify(e_sig[i], msgs[i], MSG_BYTES, e_pk[i]) && ed448_verify(e_sig[i], msgs[i], MSG_BYTES, NULL, 0, e_pk[i])
              && !ed448_verify(s3, msgs[i], MSG_BYTES, NULL, 0, e_pk[i]);
        x448_pubkey(x_pub[i], x_k[i]);
        ok &= wc_curve448_init(&wx_key[i]) == 0 && wc_curve448_import_private_ex(x_k[i], 56, &wx_key[i], EC448_LITTLE_ENDIAN) == 0;
    }
    for (unsigned i = 0; i < SETS; i++) {
        uint8_t a[56], b[56], c[56];
        ok &= x448(a, x_k[i], x_pub[(i + 1) % SETS]) && goldilocks_x448(b, x_pub[(i + 1) % SETS], x_k[i]) == GOLDILOCKS_SUCCESS
              && wx_shared(c, &wx_key[i], x_pub[(i + 1) % SETS]) && !memcmp(a, b, 56) && !memcmp(a, c, 56);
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

static void e_keygen(unsigned i) { ed448_pubkey(out, e_sk[i]); }
static void e_sign_kp(unsigned i) { ok &= ed448_sign_keypair(out, msgs[i], MSG_BYTES, NULL, 0, &e_kp[i]); }
static void e_verify(unsigned i) { ok &= ed448_verify(e_sig[i], msgs[i], MSG_BYTES, NULL, 0, e_pk[i]); }
static void e_x448(unsigned i) { ok &= x448(out, x_k[i], x_pub[(i + 1) % SETS]); }

static void d_keygen(unsigned i) { goldilocks_ed448_derive_public_key(out, e_sk[i]); }
static void d_sign(unsigned i) { goldilocks_ed448_sign(out, e_sk[i], e_pk[i], msgs[i], MSG_BYTES, 0, NULL, 0); }
static void d_verify(unsigned i) { ok &= goldilocks_ed448_verify(e_sig[i], e_pk[i], msgs[i], MSG_BYTES, 0, NULL, 0) == GOLDILOCKS_SUCCESS; }
static void d_x448(unsigned i) { ok &= goldilocks_x448(out, x_pub[(i + 1) % SETS], x_k[i]) == GOLDILOCKS_SUCCESS; }

static void we_keygen(unsigned i) { ok &= we_pubkey(out, e_sk[i]); }
static void we_sign(unsigned i) { word32 l = 114; ok &= wc_ed448_sign_msg(msgs[i], MSG_BYTES, out, &l, &we_key[i], NULL, 0) == 0; }
static void we_verify_op(unsigned i) { ok &= we_verify(e_sig[i], msgs[i], MSG_BYTES, e_pk[i]); }
static void wx_op(unsigned i) { ok &= wx_shared(out, &wx_key[i], x_pub[(i + 1) % SETS]); }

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

/* The operations are timed in interleaved rounds: round b times one batch of every operation in turn,
 * so that a change of the machine's speed during the run (shared virtual machine, frequency) affects all
 * of them alike.  A ratio is the median over the rounds of the per-round ratio. */
enum {
    Q_KEYGEN, Q_SIGN, Q_VERIFY, Q_MUL,
    P_KEYGEN, P_ECDSA_SIGN, P_ECDSA_VERIFY, P_SCHNORR_SIGN, P_SCHNORR_VERIFY, P_ECDH,
    W_KEYGEN, W_SIGN, W_VERIFY, W_ECDH,
    E_KEYGEN, E_SIGN, E_VERIFY, E_X448,
    D_KEYGEN, D_SIGN, D_VERIFY, D_X448,
    WE_KEYGEN, WE_SIGN, WE_VERIFY, WE_X448,
    S_KEYGEN, S_ECDSA_SIGN, S_SCHNORR_SIGN, S_ECDSA_VERIFY, S_SCHNORR_VERIFY, S_ECDH,
    NOPS
};
typedef struct {
    const char *lib, *name;
    void (*f)(unsigned);
    unsigned iters, k;
    double ns[BATCHES], cyc[BATCHES];
} op;
static op ops[NOPS] = {
    [Q_KEYGEN] = {"QtEd", "keygen (seed -> public key)", q_keygen, 0, 0, {0}, {0}},
    [Q_SIGN] = {"QtEd", "sign (key pair)", q_sign_kp, 0, 0, {0}, {0}},
    [Q_VERIFY] = {"QtEd", "verify", q_verify, 0, 0, {0}, {0}},
    [Q_MUL] = {"QtEd", "variable-base mult (validates point)", q_mul, 0, 0, {0}, {0}},
    [P_KEYGEN] = {"P-521", "keygen (secret -> public key)", p_keygen, 0, 0, {0}, {0}},
    [P_ECDSA_SIGN] = {"P-521", "ECDSA sign", p_ecdsa_sign, 0, 0, {0}, {0}},
    [P_ECDSA_VERIFY] = {"P-521", "ECDSA verify", p_ecdsa_verify, 0, 0, {0}, {0}},
    [P_SCHNORR_SIGN] = {"P-521", "Schnorr sign (key pair), as QtEd", p_schnorr_sign, 0, 0, {0}, {0}},
    [P_SCHNORR_VERIFY] = {"P-521", "Schnorr verify, as QtEd", p_schnorr_verify, 0, 0, {0}, {0}},
    [P_ECDH] = {"P-521", "ECDH (validates point)", p_ecdh, 0, 0, {0}, {0}},
    [W_KEYGEN] = {"wolfSSL", "P-521 keygen (secret -> public key)", w_keygen_op, 0, 0, {0}, {0}},
    [W_SIGN] = {"wolfSSL", "P-521 ECDSA sign (key pair)", w_sign_op, 0, 0, {0}, {0}},
    [W_VERIFY] = {"wolfSSL", "P-521 ECDSA verify", w_verify_op, 0, 0, {0}, {0}},
    [W_ECDH] = {"wolfSSL", "P-521 ECDH", w_ecdh_op, 0, 0, {0}, {0}},
    [E_KEYGEN] = {"Ed448", "keygen (secret key -> public key)", e_keygen, 0, 0, {0}, {0}},
    [E_SIGN] = {"Ed448", "sign (key pair)", e_sign_kp, 0, 0, {0}, {0}},
    [E_VERIFY] = {"Ed448", "verify", e_verify, 0, 0, {0}, {0}},
    [E_X448] = {"Ed448", "X448", e_x448, 0, 0, {0}, {0}},
    [D_KEYGEN] = {"libdecaf", "Ed448 keygen", d_keygen, 0, 0, {0}, {0}},
    [D_SIGN] = {"libdecaf", "Ed448 sign (secret and public key)", d_sign, 0, 0, {0}, {0}},
    [D_VERIFY] = {"libdecaf", "Ed448 verify", d_verify, 0, 0, {0}, {0}},
    [D_X448] = {"libdecaf", "X448", d_x448, 0, 0, {0}, {0}},
    [WE_KEYGEN] = {"wolfSSL", "Ed448 keygen", we_keygen, 0, 0, {0}, {0}},
    [WE_SIGN] = {"wolfSSL", "Ed448 sign (key pair)", we_sign, 0, 0, {0}, {0}},
    [WE_VERIFY] = {"wolfSSL", "Ed448 verify", we_verify_op, 0, 0, {0}, {0}},
    [WE_X448] = {"wolfSSL", "X448", wx_op, 0, 0, {0}, {0}},
    [S_KEYGEN] = {"secp256k1", "keygen (secret -> public key)", s_keygen, 0, 0, {0}, {0}},
    [S_ECDSA_SIGN] = {"secp256k1", "ECDSA sign", s_ecdsa_sign, 0, 0, {0}, {0}},
    [S_SCHNORR_SIGN] = {"secp256k1", "Schnorr BIP340 sign (key pair)", s_schnorr_sign, 0, 0, {0}, {0}},
    [S_ECDSA_VERIFY] = {"secp256k1", "ECDSA verify", s_ecdsa_verify, 0, 0, {0}, {0}},
    [S_SCHNORR_VERIFY] = {"secp256k1", "Schnorr BIP340 verify", s_schnorr_verify, 0, 0, {0}, {0}},
    [S_ECDH] = {"secp256k1", "ECDH", s_ecdh, 0, 0, {0}, {0}},
};

static double median(const double *v, int n)
{
    double s[BATCHES];
    memcpy(s, v, (size_t)n * sizeof s[0]);
    qsort(s, (size_t)n, sizeof s[0], cmp_double);
    return s[n / 2];
}
static double minimum(const double *v, int n)
{
    double m = v[0];
    for (int i = 1; i < n; i++) if (v[i] < m) m = v[i];
    return m;
}

static void calibrate(op *o)
{
    double t0, t1;
    o->iters = SETS; o->k = 0;
    for (unsigned i = 0; i < SETS; i++) o->f(i);                     /* warm-up, also of the tables */
    t0 = now_ns();
    for (unsigned i = 0; i < SETS; i++) o->f(i);
    t1 = now_ns();
    while ((t1 - t0) / SETS * o->iters < BATCH_NS) o->iters += SETS; /* whole cycles through the inputs */
}

static void batch(op *o, int b)
{
    double t0, t1;
    uint64_t c0, c1;
    unsigned k = o->k;
    t0 = now_ns();
    c0 = __rdtsc();
    for (unsigned i = 0; i < o->iters; i++) { o->f(k); k = k + 1 == SETS ? 0 : k + 1; }
    c1 = __rdtsc();
    t1 = now_ns();
    o->k = k;
    o->ns[b] = (t1 - t0) / o->iters;
    o->cyc[b] = (double)(c1 - c0) / o->iters;
}

static void report(const op *o)
{
    double med = median(o->ns, BATCHES);
    printf("%-11s %-40s %9.2f %9.2f %10.0f %9.0f\n", o->lib, o->name, med / 1e3, minimum(o->ns, BATCHES) / 1e3,
           median(o->cyc, BATCHES), 1e9 / med);
}

/* time of a / time of b: ratio of the minima, median of the per-round ratios */
static void ratio(const char *what, int a, int b)
{
    double r[BATCHES];
    for (int i = 0; i < BATCHES; i++) r[i] = ops[a].ns[i] / ops[b].ns[i];
    printf("  %-62s %6.2f %6.2f\n", what, minimum(ops[a].ns, BATCHES) / minimum(ops[b].ns, BATCHES), median(r, BATCHES));
}

int main(void)
{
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
    printf("compiler : %s, flags %s (all libraries)\n", __VERSION__, BENCH_FLAGS);
    printf("libraries: QtEd, P-521 and Ed448 of this project, wolfSSL %s (P-521 with the SP x86-64 assembly, Ed448),\n"
           "           libdecaf (libgoldilocks, portable 64-bit field), libsecp256k1\n", LIBWOLFSSL_VERSION_STRING);
    printf("messages : %d bytes (QtEd, Schnorr, Ed448), 64-byte digests (P-521 ECDSA), 32-byte digests (secp256k1 ECDSA)\n", MSG_BYTES);
    printf("timing   : median and minimum over %d interleaved rounds, one batch of at least %.0f ms per operation and round\n\n", BATCHES, BATCH_NS / 1e6);
    printf("%-11s %-40s %9s %9s %10s %9s\n", "library", "operation", "med us", "min us", "med cycles", "op/s");

    for (int i = 0; i < NOPS; i++) calibrate(&ops[i]);
    for (int b = 0; b < BATCHES; b++)
        for (int i = 0; i < NOPS; i++) batch(&ops[i], b);
    for (int i = 0; i < NOPS; i++) report(&ops[i]);

    printf("\nTime ratios: ratio of the minima, median of the per-round ratios %6s %6s\n", "min", "median");
    printf("P-521 of this project against wolfSSL (wolfSSL / this project)\n");
    ratio("keygen", W_KEYGEN, P_KEYGEN);
    ratio("ECDSA sign", W_SIGN, P_ECDSA_SIGN);
    ratio("ECDSA verify", W_VERIFY, P_ECDSA_VERIFY);
    ratio("ECDH", W_ECDH, P_ECDH);
    printf("QtEd against P-521 of this project (P-521 / QtEd), same Schnorr construction\n");
    ratio("keygen", P_KEYGEN, Q_KEYGEN);
    ratio("sign", P_SCHNORR_SIGN, Q_SIGN);
    ratio("verify", P_SCHNORR_VERIFY, Q_VERIFY);
    ratio("variable-base mult / ECDH", P_ECDH, Q_MUL);
    printf("Ed448 of this project against libdecaf and wolfSSL (library / this project)\n");
    ratio("libdecaf keygen", D_KEYGEN, E_KEYGEN);
    ratio("libdecaf sign", D_SIGN, E_SIGN);
    ratio("libdecaf verify", D_VERIFY, E_VERIFY);
    ratio("libdecaf X448", D_X448, E_X448);
    ratio("wolfSSL keygen", WE_KEYGEN, E_KEYGEN);
    ratio("wolfSSL sign", WE_SIGN, E_SIGN);
    ratio("wolfSSL verify", WE_VERIFY, E_VERIFY);
    ratio("wolfSSL X448", WE_X448, E_X448);
    printf("QtEd against Ed448 of this project (Ed448 / QtEd)\n");
    ratio("keygen", E_KEYGEN, Q_KEYGEN);
    ratio("sign", E_SIGN, Q_SIGN);
    ratio("verify", E_VERIFY, Q_VERIFY);
    ratio("X448 / variable-base mult", E_X448, Q_MUL);
    printf("QtEd against secp256k1 (QtEd / secp256k1)\n");
    ratio("keygen", Q_KEYGEN, S_KEYGEN);
    ratio("sign / Schnorr sign", Q_SIGN, S_SCHNORR_SIGN);
    ratio("sign / ECDSA sign", Q_SIGN, S_ECDSA_SIGN);
    ratio("verify / Schnorr verify", Q_VERIFY, S_SCHNORR_VERIFY);
    ratio("verify / ECDSA verify", Q_VERIFY, S_ECDSA_VERIFY);
    ratio("variable-base mult / ECDH", Q_MUL, S_ECDH);
    printf("Ed448 of this project against secp256k1 (Ed448 / secp256k1)\n");
    ratio("keygen", E_KEYGEN, S_KEYGEN);
    ratio("sign / Schnorr sign", E_SIGN, S_SCHNORR_SIGN);
    ratio("verify / Schnorr verify", E_VERIFY, S_SCHNORR_VERIFY);
    ratio("X448 / ECDH", E_X448, S_ECDH);
    if (!ok) { printf("\nERROR: an operation failed\n"); return 1; }
    return 0;
}
