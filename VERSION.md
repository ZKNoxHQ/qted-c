# Changelog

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
