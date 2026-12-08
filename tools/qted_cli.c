/* Command line front end, used for the cross tests with the Solidity verifier.
 *   qted_cli keygen <seed hex>
 *   qted_cli sign   <seed hex> <msg hex>
 *   qted_cli verify <pk hex> <msg hex> <sig hex>
 *   qted_cli ffi    <seed hex> <msg hex>        prints 0x || pk || sig (for forge --ffi)
 *   qted_cli ffit   <seed hex> <msg hex>        prints 0x || pk || sig || table8 || table16
 *   qted_cli table8 <pk hex>                    joint table of QtEdVerifierT8, 49152 bytes
 *   qted_cli table16 <pk hex>                   key table of QtEdVerifierT16
 *   qted_cli gtable16                           constant G table of QtEdVerifierT16
 *   qted_cli bench
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "../src/qted.h"

static size_t unhex(uint8_t *out, size_t cap, const char *s)
{
    size_t n;
    if (s[0] == '0' && (s[1] == 'x' || s[1] == 'X')) s += 2;
    n = strlen(s) / 2;
    if (n > cap) { fprintf(stderr, "input too long\n"); exit(2); }
    for (size_t i = 0; i < n; i++) {
        unsigned v;
        if (sscanf(s + 2 * i, "%2x", &v) != 1) { fprintf(stderr, "bad hex\n"); exit(2); }
        out[i] = (uint8_t)v;
    }
    return n;
}
static void puthex(const uint8_t *b, size_t n) { for (size_t i = 0; i < n; i++) printf("%02x", b[i]); }
static void need(size_t got, size_t want, const char *what) { if (got != want) { fprintf(stderr, "%s: expected %zu bytes\n", what, want); exit(2); } }

int main(int argc, char **argv)
{
    static uint8_t msg[1 << 16], table[QTED_TABLE_BYTES];
    uint8_t seed[32], pk[QTED_PK_BYTES], sig[QTED_SIG_BYTES];
    size_t mlen;
    if (argc == 3 && !strcmp(argv[1], "keygen")) {
        need(unhex(seed, 32, argv[2]), 32, "seed");
        qted_keygen(pk, seed); puthex(pk, sizeof pk); printf("\n");
        return 0;
    }
    if (argc == 4 && (!strcmp(argv[1], "sign") || !strcmp(argv[1], "ffi") || !strcmp(argv[1], "ffit"))) {
        need(unhex(seed, 32, argv[2]), 32, "seed");
        mlen = unhex(msg, sizeof msg, argv[3]);
        qted_sign(sig, msg, mlen, seed);
        if (strcmp(argv[1], "sign")) { qted_keygen(pk, seed); printf("0x"); puthex(pk, sizeof pk); }
        puthex(sig, sizeof sig);
        if (!strcmp(argv[1], "ffit")) {
            qted_table8(table, pk); puthex(table, sizeof table);
            qted_table16(table, pk); puthex(table, sizeof table);
        }
        printf("\n");
        return 0;
    }
    if (argc == 3 && (!strcmp(argv[1], "table8") || !strcmp(argv[1], "table16"))) {
        need(unhex(pk, sizeof pk, argv[2]), QTED_PK_BYTES, "pk");
        if (!(strcmp(argv[1], "table8") ? qted_table16(table, pk) : qted_table8(table, pk))) { fprintf(stderr, "invalid public key\n"); return 1; }
        puthex(table, sizeof table); printf("\n");
        return 0;
    }
    if (argc == 2 && !strcmp(argv[1], "gtable16")) {
        qted_gtable16(table); puthex(table, sizeof table); printf("\n");
        return 0;
    }
    if (argc == 5 && !strcmp(argv[1], "verify")) {
        int ok;
        need(unhex(pk, sizeof pk, argv[2]), QTED_PK_BYTES, "pk");
        mlen = unhex(msg, sizeof msg, argv[3]);
        need(unhex(sig, sizeof sig, argv[4]), QTED_SIG_BYTES, "sig");
        ok = qted_verify(sig, msg, mlen, pk);
        printf("%d\n", ok);
        return ok ? 0 : 1;
    }
    if (argc == 2 && !strcmp(argv[1], "bench")) {
        int n = 4000, ok = 1;
        qted_keypair kp;
        uint8_t k[64], shared[QTED_PK_BYTES];
        clock_t t0;
        memset(seed, 7, sizeof seed); memset(msg, 9, 32); memset(k, 5, sizeof k);
        t0 = clock(); for (int i = 0; i < n; i++) { seed[0] = (uint8_t)i; qted_keygen(pk, seed); }
        printf("keygen            %8.1f us\n", 1e6 * (double)(clock() - t0) / CLOCKS_PER_SEC / n);
        qted_keypair_create(&kp, seed);
        t0 = clock(); for (int i = 0; i < n; i++) { msg[0] = (uint8_t)i; qted_sign_keypair(sig, msg, 32, &kp); }
        printf("sign (key pair)   %8.1f us\n", 1e6 * (double)(clock() - t0) / CLOCKS_PER_SEC / n);
        t0 = clock(); for (int i = 0; i < n; i++) { msg[0] = (uint8_t)i; qted_sign(sig, msg, 32, seed); }
        printf("sign (seed)       %8.1f us  (includes the public key recomputation)\n", 1e6 * (double)(clock() - t0) / CLOCKS_PER_SEC / n);
        t0 = clock(); for (int i = 0; i < n; i++) ok &= qted_verify(sig, msg, 32, pk);
        printf("verify            %8.1f us\n", 1e6 * (double)(clock() - t0) / CLOCKS_PER_SEC / n);
        t0 = clock(); for (int i = 0; i < n; i++) { k[0] = (uint8_t)i; ok &= qted_point_mul(shared, k, pk); }
        printf("point mult        %8.1f us  (constant time, includes the subgroup check of the point)\n", 1e6 * (double)(clock() - t0) / CLOCKS_PER_SEC / n);
        printf("%s; \"make compare\" runs the comparison with libsecp256k1\n", ok ? "ok" : "FAILED");
        return !ok;
    }
    fprintf(stderr, "usage: %s keygen <seed> | sign <seed> <msg> | verify <pk> <msg> <sig> | table8 <pk> | table16 <pk> | gtable16 | bench\n", argv[0]);
    return 2;
}
