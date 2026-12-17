# Makefile du projet Green Computing
#   make                 -> détecte zfp et SZ3 automatiquement
#   make ZFP=0 SZ3=0     -> version sans compresseur
#   make ZFP_PREFIX=/opt/zfp SZ3_PREFIX=/opt/sz3   -> installations ailleurs
#   make test            -> tests de justesse (n = 64 à 512)

CC      ?= gcc
# -O2 sans -march=native : mêmes binaires d'un run à l'autre (comparabilité des mesures).
CFLAGS  ?= -O2 -g -std=c11 -Wall -Wextra
LDLIBS  := -lm

ZFP_PREFIX ?= /usr
SZ3_PREFIX ?= /usr/local

ZFP_HDR := $(firstword $(wildcard $(ZFP_PREFIX)/include/zfp.h))
SZ3_HDR := $(firstword $(wildcard $(SZ3_PREFIX)/include/SZ3c/sz3c.h $(SZ3_PREFIX)/include/sz3c.h))

ifeq ($(ZFP),)
  ZFP := $(if $(ZFP_HDR),1,0)
endif
ifeq ($(SZ3),)
  SZ3 := $(if $(SZ3_HDR),1,0)
endif

ifeq ($(ZFP),1)
  CPPFLAGS += -DHAVE_ZFP -I$(ZFP_PREFIX)/include
  LDLIBS   += -L$(ZFP_PREFIX)/lib -Wl,-rpath,$(ZFP_PREFIX)/lib -lzfp
endif
ifeq ($(SZ3),1)
  CPPFLAGS += -DHAVE_SZ3 -I$(dir $(SZ3_HDR))
  # free_buf() n'existe que dans les versions récentes de sz3c.h
  CPPFLAGS += $(if $(shell grep -l free_buf $(SZ3_HDR) 2>/dev/null),-DSZ3_HAVE_FREE_BUF,)
  LDLIBS   += -L$(SZ3_PREFIX)/lib -Wl,-rpath,$(SZ3_PREFIX)/lib -lSZ3c
endif

SRC_COMMON := src/matrix.c src/algos.c src/compress.c
OBJ_COMMON := $(SRC_COMMON:src/%.c=build/%.o)

all: bin/gc_bench bin/test_correctness
	@echo "zfp=$(ZFP) sz3=$(SZ3)"

# Recompile tout si les options (ZFP, SZ3, chemins, CFLAGS) changent
FLAGS_STAMP := build/.flags
$(shell mkdir -p build; echo '$(CPPFLAGS) $(CFLAGS) $(LDLIBS)' | cmp -s - $(FLAGS_STAMP) || echo '$(CPPFLAGS) $(CFLAGS) $(LDLIBS)' > $(FLAGS_STAMP))

build/%.o: src/%.c src/*.h $(FLAGS_STAMP) | build
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

build/test_correctness.o: tests/test_correctness.c src/*.h $(FLAGS_STAMP) | build
	$(CC) $(CPPFLAGS) $(CFLAGS) -Isrc -c $< -o $@

bin/gc_bench: build/bench.o $(OBJ_COMMON) | bin
	$(CC) $(CFLAGS) $(filter %.o,$^) $(LDLIBS) -o $@

bin/test_correctness: build/test_correctness.o $(OBJ_COMMON) | bin
	$(CC) $(CFLAGS) $(filter %.o,$^) $(LDLIBS) -o $@

test: bin/test_correctness bin/gc_bench
	./bin/test_correctness
	./scripts/smoke_test.sh

build bin:
	mkdir -p $@

clean:
	rm -rf build bin

.PHONY: all test clean
