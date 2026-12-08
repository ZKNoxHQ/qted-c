/* Constant-time check of the secret-dependent paths with valgrind (method of ctgrind): secrets are
 * marked undefined, memcheck then reports every branch or memory index that depends on them.
 * Build with -DQTED_CT_TEST and run under valgrind, see "make ct". */
#include "../src/qted.h"
#include <stdio.h>
#include <string.h>
#include <valgrind/memcheck.h>

int main(void)
{
    uint8_t seed[32], pk[QTED_PK_BYTES], sig[QTED_SIG_BYTES], k[64], shared[QTED_PK_BYTES], msg[100];
    qted_keypair kp;
    int ok = 1;

    if (!RUNNING_ON_VALGRIND) { fprintf(stderr, "ct_qted: run under valgrind (make ct)\n"); return 2; }
    for (unsigned round = 0; round < 8; round++) {
        size_t mlen = 13 * round;
        for (size_t i = 0; i < sizeof seed; i++) seed[i] = (uint8_t)(31 * i + 7 * round + 1);
        for (size_t i = 0; i < sizeof k; i++) k[i] = (uint8_t)(17 * i + 5 * round + 3);
        for (size_t i = 0; i < sizeof msg; i++) msg[i] = (uint8_t)(i ^ round);

        qted_keygen(pk, seed);                         /* public point for the variable-base test */

        VALGRIND_MAKE_MEM_UNDEFINED(seed, sizeof seed);
        qted_keygen(pk, seed);
        qted_keypair_create(&kp, seed);
        qted_sign_keypair(sig, msg, mlen, &kp);
        ok &= qted_verify(sig, msg, mlen, pk);
        qted_sign(sig, msg, mlen, seed);
        ok &= qted_verify(sig, msg, mlen, pk);

        VALGRIND_MAKE_MEM_UNDEFINED(k, sizeof k);
        ok &= qted_point_mul(shared, k, pk);
        VALGRIND_MAKE_MEM_DEFINED(shared, sizeof shared);
        VALGRIND_MAKE_MEM_DEFINED(seed, sizeof seed);
        VALGRIND_MAKE_MEM_DEFINED(&kp, sizeof kp);
    }
    printf("ct_qted: %s\n", ok ? "signatures verify, no secret-dependent branch or index reported" : "FAILURE");
    return ok ? 0 : 1;
}
