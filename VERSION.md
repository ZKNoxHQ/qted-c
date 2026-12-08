# Changelog

## 0.6.0 (2026-12-08)

Ed448 and X448 added to the comparison: libdecaf, the fastest Ed448 library measured, optimized with the
techniques of the QtEd code (ADR-031). QtEd and P-521 are unchanged.

- `ed448/` (new): `ed448.h`, `ed448.c`, `f448.h`, `ed448_constants.h` (generated), `LICENSE-libdecaf.txt`.
  Field on independent 128-bit columns, divsteps inversion, signed comb of 90 KiB on the 4-isogenous
  twisted curve, wNAF window 12 for the verification, check of R without decoding, X448 ladder.
- `test/test_ed448.c` (26 checks: RFC 8032 and RFC 7748 vectors, OpenSSL 4.0.2 keys, signatures and
  shared secrets, torsion cases), `test/ed448_kat.h` (generated), `test/ct_ed448.c` (valgrind).
- `src/keccak.h`, `src/keccak.c`: SHAKE256, one output block.
- `bench/compare.c`: Ed448 of this repository, libdecaf (libgoldilocks d07cb5b, portable 64-bit field) and
  wolfSSL Ed448 and X448, with a start-up check that the three agree; the operations are timed in
  interleaved rounds and the ratios are medians of per-round ratios (ADR-032).
- `bench/wolfssl/user_settings.h`: Ed448, X448, SHA-3.
- `Makefile`: Ed448 in `test`, `test-variants` and `ct`; `compare` fetches and builds libgoldilocks.
- `README.md`: six-library table; Ed448 / QtEd: keygen 0.76, sign 0.77, verify 1.16, X448 / variable-base
  mult 1.11; libdecaf / this Ed448: 1.61, 1.60, 1.17, 1.24.

## 0.5.0 (2026-12-08)

The scalar multiplications run on the 2-isogenous curve E' : -x^2 + y^2 = 1 + D x^2 y^2 (a = -1) and their
result is mapped back to E (ADR-030). Keys, signatures and known answers are unchanged.

- `src/ed.h`, `src/ed.c`: group law of E' (dbl-2008-hwcd, add-2008-hwcd-3), phi and phihat; comb,
  constant-time [k]P and verification on E'.
- `src/sc.h`, `src/sc.c`: `sc_half`, halving modulo N in constant time.
- `src/qted_constants.h`: regenerated; constants rho, kappa, c, D and tables of E'.
- `test/test_qted.c`: isogeny, double multiplication against double-and-add, key with a component of
  order 2 (1175 checks).
- `README.md`: internal model and its costs; new figures (keygen 36.3 us, sign 41.2 us, verify 112.4 us,
  [k]P 109.5 us; P-521 / QtEd 1.22, 1.19, 1.85, 1.82).
- For a key outside the subgroup, A = A0 + T with T of order 2, the verification now computes
  [s]G - [h]A0. Keys that pass `qted_pk_is_valid` are not affected.

## 0.4.0 (2026-12-08)

First version of this repository: the C code of QtEd 0.4.0 (signer, verifier, constant-time
variable-base multiplication), the P-521 baseline written with the same techniques, and the benchmark
against wolfSSL and libsecp256k1. Same sources and same test results as in the main QtEd repository.
