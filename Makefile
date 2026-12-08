CC      ?= cc
CFLAGS  ?= -O2 -std=gnu11 -Wall -Wextra -Wshadow -Wconversion -Wno-sign-conversion
SRC     = src/fp.c src/fp2.c src/sc.c src/ed.c src/keccak.c src/qted.c
HDR     = $(wildcard src/*.h) test/qted_kat.h
# P-521, same techniques (p521/); it uses the Keccak of src/
P521_SRC = p521/p521.c
P521_HDR = $(wildcard p521/*.h) test/p521_kat.h

all: build/test_qted build/qted_cli build/test_p521

build/test_qted: test/test_qted.c $(SRC) $(HDR)
	@mkdir -p build
	$(CC) $(CFLAGS) -o $@ test/test_qted.c $(SRC)

build/qted_cli: tools/qted_cli.c $(SRC) $(HDR)
	@mkdir -p build
	$(CC) $(CFLAGS) -o $@ tools/qted_cli.c $(SRC)

build/test_p521: test/test_p521.c $(P521_SRC) src/keccak.c $(P521_HDR) src/keccak.h
	@mkdir -p build
	$(CC) $(CFLAGS) -o $@ test/test_p521.c $(P521_SRC) src/keccak.c

test: build/test_qted build/test_p521
	./build/test_qted
	./build/test_p521

# same tests with the other table lookups, with the native instruction set and under the sanitizers
test-variants: $(SRC) $(HDR) test/test_qted.c $(P521_SRC) $(P521_HDR) test/test_p521.c
	@mkdir -p build
	@set -e; i=0; for flags in "-DQTED_LOOKUP_SSE2 -DQTED_KECCAK_PORTABLE" "-DQTED_LOOKUP_PORTABLE" "-march=native" \
	    "-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all"; do \
	    i=$$((i + 1)); echo "== $(CC) $(CFLAGS) $$flags"; \
	    $(CC) $(CFLAGS) $$flags -o build/test_qted_v$$i test/test_qted.c $(SRC); \
	    ./build/test_qted_v$$i | tail -1; \
	done
	@set -e; i=0; for flags in "-DP521_LOOKUP_SSE2 -DQTED_KECCAK_PORTABLE" "-DP521_LOOKUP_PORTABLE -DP521_MUL_SCHOOLBOOK" \
	    "-march=native" "-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all"; do \
	    i=$$((i + 1)); echo "== P-521 $(CC) $(CFLAGS) $$flags"; \
	    $(CC) $(CFLAGS) $$flags -o build/test_p521_v$$i test/test_p521.c $(P521_SRC) src/keccak.c; \
	    ./build/test_p521_v$$i | tail -1; \
	done

# constant-time check of key generation, signature and variable-base multiplication (needs valgrind)
build/ct_qted: test/ct_qted.c $(SRC) $(HDR)
	@mkdir -p build
	$(CC) $(CFLAGS) -g -DQTED_CT_TEST -o $@ test/ct_qted.c $(SRC)

build/ct_p521: test/ct_p521.c $(P521_SRC) src/keccak.c $(P521_HDR)
	@mkdir -p build
	$(CC) $(CFLAGS) -g -DQTED_CT_TEST -o $@ test/ct_p521.c $(P521_SRC) src/keccak.c

ct: build/ct_qted build/ct_p521
	valgrind -q --error-exitcode=1 ./build/ct_qted
	valgrind -q --error-exitcode=1 ./build/ct_p521

bench: build/qted_cli
	./build/qted_cli bench

# QtEd and P-521 against libsecp256k1 and wolfSSL: same compiler, same flags (-O2, then -O2 -march=native),
# same core.  Needs git and cmake.  BENCH_CORE selects the core; SECP_DIR, WOLF_DIR existing checkouts.
SECP_DIR   ?= bench/third_party/secp256k1
SECP_TAG   ?= v0.8.0
WOLF_DIR   ?= bench/third_party/wolfssl
WOLF_TAG   ?= v5.9.4-stable
BENCH_CORE ?= 2
# wolfCrypt sources for ECC on P-521 with the single-precision x86-64 assembly (bench/wolfssl/user_settings.h);
# SHA-1 and the SHA-2 assembly are only there because hash.c and the Intel speed-ups refer to them
WOLF_SRC   = ecc sp_x86_64 sp_int wolfmath random sha sha256 sha512 hash memory wc_port error logging asn coding cpuid
WOLF_ASM   = sp_x86_64_asm sha256_asm sha512_asm

$(SECP_DIR)/CMakeLists.txt:
	git clone --depth 1 --branch $(SECP_TAG) https://github.com/bitcoin-core/secp256k1 $(SECP_DIR)

$(WOLF_DIR)/wolfcrypt/src/ecc.c:
	git -c advice.detachedHead=false clone --depth 1 --branch $(WOLF_TAG) https://github.com/wolfSSL/wolfssl $(WOLF_DIR)

compare: $(SECP_DIR)/CMakeLists.txt $(WOLF_DIR)/wolfcrypt/src/ecc.c bench/compare.c bench/wolfssl/user_settings.h $(SRC) $(P521_SRC) $(HDR) $(P521_HDR)
	@mkdir -p build
	@set -e; for cfg in "base:" "native:-march=native"; do \
	    name=$${cfg%%:*}; flags=$${cfg#*:}; \
	    cmake --log-level=ERROR -S $(SECP_DIR) -B build/secp-$$name -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=$(CC) \
	        -DCMAKE_C_FLAGS="$$flags" -DBUILD_SHARED_LIBS=OFF -DSECP256K1_BUILD_TESTS=OFF \
	        -DSECP256K1_BUILD_EXHAUSTIVE_TESTS=OFF -DSECP256K1_BUILD_BENCHMARK=OFF -DSECP256K1_BUILD_EXAMPLES=OFF > /dev/null; \
	    cmake --build build/secp-$$name -j > /dev/null; \
	    mkdir -p build/wolf-$$name; \
	    for f in $(WOLF_SRC); do \
	        $(CC) -O2 $$flags -std=gnu11 -DWOLFSSL_USER_SETTINGS -Ibench/wolfssl -I$(WOLF_DIR) \
	            -c $(WOLF_DIR)/wolfcrypt/src/$$f.c -o build/wolf-$$name/$$f.o; \
	    done; \
	    for f in $(WOLF_ASM); do \
	        $(CC) -O2 $$flags -DWOLFSSL_USER_SETTINGS -Ibench/wolfssl -I$(WOLF_DIR) \
	            -c $(WOLF_DIR)/wolfcrypt/src/$$f.S -o build/wolf-$$name/$$f.o; \
	    done; \
	    rm -f build/wolf-$$name/libwolfcrypt.a; ar rcs build/wolf-$$name/libwolfcrypt.a build/wolf-$$name/*.o; \
	    $(CC) -O2 $$flags -std=gnu11 -I$(SECP_DIR)/include -DWOLFSSL_USER_SETTINGS -Ibench/wolfssl -I$(WOLF_DIR) \
	        -DBENCH_FLAGS="\"-O2 $$flags\"" -o build/compare-$$name bench/compare.c $(SRC) $(P521_SRC) \
	        build/secp-$$name/lib/libsecp256k1.a build/wolf-$$name/libwolfcrypt.a; \
	    echo "==================== $$name"; \
	    taskset -c $(BENCH_CORE) ./build/compare-$$name; \
	done

clean:
	rm -rf build

.PHONY: all test test-variants ct bench compare clean
