/* Constant-time check of the Ed448 code with valgrind (see ct_qted.c): key generation, signatures from
 * the secret key and from the key pair, X448, with the secrets marked undefined.  Run by "make ct". */
#include "../ed448/ed448.h"
#include <stdio.h>
#include <string.h>
#include <valgrind/memcheck.h>

int main(void)
{
    uint8_t sk[57], pk[57], sig[114], msg[80], ctx[7] = "context", k[56], u[56], out[56];
    ed448_keypair kp;
    int ok = 1;

    if (!RUNNING_ON_VALGRIND) { fprintf(stderr, "ct_ed448: run under valgrind (make ct)\n"); return 2; }
    for (unsigned round = 0; round < 6; round++) {
        for (size_t i = 0; i < sizeof sk; i++) sk[i] = (uint8_t)(29 * i + 3 * round + 1);
        for (size_t i = 0; i < sizeof msg; i++) msg[i] = (uint8_t)(i + round);
        for (size_t i = 0; i < sizeof k; i++) k[i] = (uint8_t)(53 * i + round + 7);
        for (size_t i = 0; i < sizeof u; i++) u[i] = (uint8_t)(31 * i + round);

        VALGRIND_MAKE_MEM_UNDEFINED(sk, sizeof sk);
        VALGRIND_MAKE_MEM_UNDEFINED(k, sizeof k);
        ed448_pubkey(pk, sk);
        ok &= ed448_sign(sig, msg, 13 * round, ctx, round & 1 ? 7 : 0, sk);
        ok &= ed448_verify(sig, msg, 13 * round, ctx, round & 1 ? 7 : 0, pk);
        ed448_keypair_create(&kp, sk);
        ok &= ed448_sign_keypair(sig, msg, 11 * round, NULL, 0, &kp);
        ok &= ed448_verify(sig, msg, 11 * round, NULL, 0, kp.pk);
        {   /* the result flag says whether the shared secret is zero: public by design */
            int nz = x448(out, k, u);
            VALGRIND_MAKE_MEM_DEFINED(&nz, sizeof nz);
            ok &= nz;
        }
        VALGRIND_MAKE_MEM_DEFINED(sk, sizeof sk);
        VALGRIND_MAKE_MEM_DEFINED(k, sizeof k);
        VALGRIND_MAKE_MEM_DEFINED(out, sizeof out);
        VALGRIND_MAKE_MEM_DEFINED(&kp, sizeof kp);
    }
    printf("ct_ed448: %s\n", ok ? "signatures verify, no secret-dependent branch or index reported" : "FAILURE");
    return ok ? 0 : 1;
}
