/* Constant-time check of the P-521 code with valgrind (see ct_qted.c): key generation, ECDSA signature,
 * ECDH and Schnorr signature with the secret marked undefined.  Run by "make ct". */
#include "../p521/p521.h"
#include <stdio.h>
#include <string.h>
#include <valgrind/memcheck.h>

int main(void)
{
    uint8_t sk[66], other[66], pk[132], peer[132], digest[64], sig[198], out[66], seed[32], msg[80];
    p521_keypair kp;
    int ok = 1;

    if (!RUNNING_ON_VALGRIND) { fprintf(stderr, "ct_p521: run under valgrind (make ct)\n"); return 2; }
    for (unsigned round = 0; round < 6; round++) {
        for (size_t i = 0; i < sizeof sk; i++) sk[i] = (uint8_t)(29 * i + 3 * round + 1);
        sk[0] &= 1;
        for (size_t i = 0; i < sizeof seed; i++) seed[i] = (uint8_t)(41 * i + round);
        for (size_t i = 0; i < sizeof digest; i++) digest[i] = (uint8_t)(i ^ (17 * round));
        for (size_t i = 0; i < sizeof msg; i++) msg[i] = (uint8_t)(i + round);
        for (size_t i = 0; i < sizeof other; i++) other[i] = (uint8_t)(53 * i + round + 7);
        other[0] = 0;
        ok &= p521_pubkey_create(peer, other);                          /* a public point, from public data */

        VALGRIND_MAKE_MEM_UNDEFINED(sk, sizeof sk);
        VALGRIND_MAKE_MEM_UNDEFINED(seed, sizeof seed);
        ok &= p521_pubkey_create(pk, sk);
        ok &= p521_ecdsa_sign(sig, digest, sk);
        ok &= p521_ecdsa_verify(sig, digest, pk);
        ok &= p521_ecdh(out, sk, peer);
        p521_schnorr_keypair_create(&kp, seed);
        p521_schnorr_sign(sig, msg, 13 * round, &kp);
        ok &= p521_schnorr_verify(sig, msg, 13 * round, kp.pk);
        VALGRIND_MAKE_MEM_DEFINED(sk, sizeof sk);
        VALGRIND_MAKE_MEM_DEFINED(seed, sizeof seed);
        VALGRIND_MAKE_MEM_DEFINED(out, sizeof out);
        VALGRIND_MAKE_MEM_DEFINED(&kp, sizeof kp);
    }
    printf("ct_p521: %s\n", ok ? "signatures verify, no secret-dependent branch or index reported" : "FAILURE");
    return ok ? 0 : 1;
}
