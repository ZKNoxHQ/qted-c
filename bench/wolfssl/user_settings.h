/* wolfSSL configuration for "make compare": wolfCrypt only, ECC on P-521 with the single-precision
 * x86-64 assembly (the options that "./configure --enable-sp=yes,p521,asm --enable-sp-asm
 * --enable-intelasm" sets), SHA-512 and the hash DRBG.  Built without autotools from the sources. */
#ifndef QTED_WOLFSSL_USER_SETTINGS_H
#define QTED_WOLFSSL_USER_SETTINGS_H

#define WOLFCRYPT_ONLY
#define WOLFSSL_X86_64_BUILD
#define HAVE___UINT128_T 1
#define USE_INTEL_SPEEDUP
#define TFM_TIMING_RESISTANT
#define ECC_TIMING_RESISTANT

#define HAVE_ECC
#define ECC_SHAMIR
#define HAVE_ECC521
#define ECC_MIN_KEY_SZ 224
#define WOLFSSL_HAVE_SP_ECC
#define WOLFSSL_SP_521
#define WOLFSSL_SP_MATH_ALL
#define WOLFSSL_SP_X86_64
#define WOLFSSL_SP_ASM
#define WOLFSSL_SP_X86_64_ASM
#define WOLFSSL_SP_LARGE_CODE

#define WOLFSSL_SHA512
#define HAVE_HASHDRBG

#define NO_RSA
#define NO_DH
#define NO_DSA
#define NO_MD4
#define NO_MD5
#define NO_DES3
#define NO_RC4
#define NO_PSK
#define NO_OLD_TLS
#define NO_AES
#define NO_HMAC
#define NO_PWDBASED
#define NO_ASN_TIME
#define WOLFSSL_NO_PEM
#define NO_ERROR_STRINGS
#endif
