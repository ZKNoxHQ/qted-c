#include "qted.h"
#include "ed.h"
#include "keccak.h"
#include "sc.h"
#include <string.h>

/* Constant-time test build (make ct): public values derived from secrets are declared public to valgrind. */
#if defined(QTED_CT_TEST)
#include <valgrind/memcheck.h>
#define DECLASSIFY(p, n) VALGRIND_MAKE_MEM_DEFINED(p, n)
#else
#define DECLASSIFY(p, n) ((void)0)
#endif

static void wipe(void *p, size_t n)
{
    volatile uint8_t *v = (volatile uint8_t *)p;
    while (n--) *v++ = 0;
}

/* out = keccak256(tag || d1 || d2 || d3) || keccak256(tag+1 || ...) || ...  (blocks x 32 bytes) */
#define hash_blocks keccak256_tagged

static void encode_point(uint8_t out[128], const ed_pt *p)
{
    fp2 x, y;
    ed_to_affine(&x, &y, p);
    fp2_tobytes(out, &x);
    fp2_tobytes(out + 64, &y);
}

static void secret_scalar(uint64_t a[SC_LIMBS], const uint8_t seed[QTED_SEED_BYTES])
{
    uint8_t wide[128];
    hash_blocks(wide, 4, 0x10, seed, QTED_SEED_BYTES, NULL, 0, NULL, 0);
    sc_reduce_bytes(a, wide, 128);
    wipe(wide, sizeof wide);
}

void qted_keypair_create(qted_keypair *kp, const uint8_t seed[QTED_SEED_BYTES])
{
    ed_pt A;
    secret_scalar(kp->a, seed);
    hash_blocks(kp->prefix, 2, 0x20, seed, QTED_SEED_BYTES, NULL, 0, NULL, 0);
    ed_base_mul(&A, kp->a);
    encode_point(kp->pk, &A);
    DECLASSIFY(kp->pk, QTED_PK_BYTES);
}

void qted_keygen(uint8_t pk[QTED_PK_BYTES], const uint8_t seed[QTED_SEED_BYTES])
{
    uint64_t a[SC_LIMBS];
    ed_pt A;
    secret_scalar(a, seed);
    ed_base_mul(&A, a);
    encode_point(pk, &A);
    DECLASSIFY(pk, QTED_PK_BYTES);
    wipe(a, sizeof a);
}

void qted_sign_keypair(uint8_t sig[QTED_SIG_BYTES], const uint8_t *msg, size_t mlen, const qted_keypair *kp)
{
    uint64_t r[SC_LIMBS], h[SC_LIMBS], s[SC_LIMBS];
    uint8_t wide[128], hb[64];
    ed_pt R;

    hash_blocks(wide, 4, 0x30, kp->prefix, sizeof kp->prefix, msg, mlen, NULL, 0);
    sc_reduce_bytes(r, wide, 128);
    ed_base_mul(&R, r);
    encode_point(sig, &R);
    DECLASSIFY(sig, 128);

    hash_blocks(hb, 2, 0x00, sig, 128, kp->pk, QTED_PK_BYTES, msg, mlen);
    sc_reduce_bytes(h, hb, 64);
    sc_muladd(s, h, kp->a, r);
    sc_tobytes(sig + 128, s);
    DECLASSIFY(sig + 128, 64);

    wipe(r, sizeof r); wipe(wide, sizeof wide); wipe(&R, sizeof R);
}

void qted_sign(uint8_t sig[QTED_SIG_BYTES], const uint8_t *msg, size_t mlen, const uint8_t seed[QTED_SEED_BYTES])
{
    qted_keypair kp;
    qted_keypair_create(&kp, seed);
    qted_sign_keypair(sig, msg, mlen, &kp);
    wipe(&kp, sizeof kp);
}

int qted_verify(const uint8_t sig[QTED_SIG_BYTES], const uint8_t *msg, size_t mlen, const uint8_t pk[QTED_PK_BYTES])
{
    fp2 ax, ay, rx, ry;
    uint64_t s[SC_LIMBS], h[SC_LIMBS];
    uint8_t hb[64];
    ed_pt Q;

    if (!fp2_frombytes(&ax, pk) || !fp2_frombytes(&ay, pk + 64)) return 0;
    if (!fp2_frombytes(&rx, sig) || !fp2_frombytes(&ry, sig + 64)) return 0;
    sc_frombytes(s, sig + 128);
    if (!sc_is_canonical_vartime(s)) return 0;
    if (fp2_iszero(&ax) || fp2_iszero(&ay) || !ed_on_curve(&ax, &ay)) return 0;

    hash_blocks(hb, 2, 0x00, sig, 128, pk, QTED_PK_BYTES, msg, mlen);
    sc_frombytes(h, hb);                                  /* 512-bit challenge, not reduced */
    ed_double_mul_vartime(&Q, s, h, &ax, &ay);
    return ed_eq_affine(&Q, &rx, &ry);
}

int qted_pk_is_valid(const uint8_t pk[QTED_PK_BYTES])
{
    fp2 ax, ay;
    if (!fp2_frombytes(&ax, pk) || !fp2_frombytes(&ay, pk + 64)) return 0;
    return ed_in_subgroup_vartime(&ax, &ay);
}

static int key_table(uint8_t table[QTED_TABLE_BYTES], const uint8_t pk[QTED_PK_BYTES], int kind)
{
    fp2 ax, ay;
    if (!fp2_frombytes(&ax, pk) || !fp2_frombytes(&ay, pk + 64) || !ed_in_subgroup_vartime(&ax, &ay)) return 0;
    ed_build_table(table, kind, &ax, &ay);
    return 1;
}

int qted_table8(uint8_t table[QTED_TABLE_BYTES], const uint8_t pk[QTED_PK_BYTES]) { return key_table(table, pk, ED_TABLE_JOINT); }
int qted_table16(uint8_t table[QTED_TABLE_BYTES], const uint8_t pk[QTED_PK_BYTES]) { return key_table(table, pk, ED_TABLE_KEY_SPLIT); }
void qted_gtable16(uint8_t table[QTED_TABLE_BYTES]) { ed_build_table(table, ED_TABLE_G_SPLIT, NULL, NULL); }

int qted_point_mul(uint8_t out[QTED_PK_BYTES], const uint8_t k[64], const uint8_t point[QTED_PK_BYTES])
{
    fp2 x, y;
    uint64_t s[SC_LIMBS];
    ed_pt R;
    if (!fp2_frombytes(&x, point) || !fp2_frombytes(&y, point + 64) || !ed_in_subgroup_vartime(&x, &y)) return 0;
    sc_frombytes(s, k);
    ed_mul(&R, s, &x, &y);
    encode_point(out, &R);
    wipe(s, sizeof s); wipe(&R, sizeof R);
    return 1;
}
