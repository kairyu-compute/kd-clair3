OS := $(shell uname -s)
ARCH := $(shell uname -m)

PYTHON ?= python3
JOBS ?= 4
SAMVER ?= 1.24

ifeq ($(OS),Darwin)
    LPVER := 1.5
    CC ?= clang
    CXX ?= clang++
    SHARED_FLAGS := -shared -fPIC
else
    LPVER := 1.7.3
    CC ?= gcc
    CXX ?= g++
    SHARED_FLAGS := -shared -fPIC
endif

PORTABLE_CFLAGS := -fPIC -std=c99 -O3
PORTABLE_CXXFLAGS := -fPIC -O3
ifeq ($(ARCH),arm64)
    PORTABLE_CFLAGS += -march=armv8-a+simd
    PORTABLE_CXXFLAGS += -march=armv8-a+simd
else ifeq ($(ARCH),aarch64)
    PORTABLE_CFLAGS += -march=armv8-a+simd
    PORTABLE_CXXFLAGS += -march=armv8-a+simd
endif

BOOST_INCLUDE := $(shell \
    for d in "$${BOOST_ROOT}/include" "$${CONDA_PREFIX}/include" /opt/homebrew/include /opt/homebrew/opt/boost/include /usr/local/include /usr/include; do \
        if [ -f "$$d/boost/graph/adjacency_list.hpp" ]; then echo "$$d"; break; fi; \
    done)

.PHONY: all helpers libclair3 realigner debruijn_graph clean clean_htslib clean_longphase clean_libclair3 clean_realign

all: helpers

helpers: libclair3 realigner debruijn_graph

libclair3:
	$(PYTHON) build.py --jobs $(JOBS)

realigner: preprocess/realign/realigner

preprocess/realign/realigner: preprocess/realign/ssw.c preprocess/realign/ssw.h preprocess/realign/ssw_neon.h preprocess/realign/ssw_cpp.cpp preprocess/realign/ssw_cpp.h preprocess/realign/realigner.cpp preprocess/realign/realigner.h
	$(CC) $(PORTABLE_CFLAGS) -Ipreprocess/realign -c preprocess/realign/ssw.c -o preprocess/realign/ssw.o
	$(CXX) -std=c++14 -O2 -fPIC -Ipreprocess/realign -c preprocess/realign/ssw_cpp.cpp -o preprocess/realign/ssw_cpp.o
	$(CXX) -std=c++14 -O2 -fPIC -Ipreprocess/realign -c preprocess/realign/realigner.cpp -o preprocess/realign/realigner.o
	$(CXX) $(SHARED_FLAGS) -o $@ preprocess/realign/ssw.o preprocess/realign/ssw_cpp.o preprocess/realign/realigner.o
	rm -f preprocess/realign/ssw.o preprocess/realign/ssw_cpp.o preprocess/realign/realigner.o

debruijn_graph:
	@if [ -n "$(BOOST_INCLUDE)" ]; then \
		echo "Building preprocess/realign/debruijn_graph with Boost headers from $(BOOST_INCLUDE)"; \
		$(CXX) -std=c++14 $(PORTABLE_CXXFLAGS) $(SHARED_FLAGS) -I"$(BOOST_INCLUDE)" -o preprocess/realign/debruijn_graph preprocess/realign/debruijn_graph.cpp; \
	else \
		echo "Skipping preprocess/realign/debruijn_graph (Boost headers not found; only required for Illumina realignment)."; \
	fi

samtools-$(SAMVER)/Makefile:
	curl -L -o samtools-$(SAMVER).tar.bz2 https://github.com/samtools/samtools/releases/download/$(SAMVER)/samtools-$(SAMVER).tar.bz2
	tar -xjf samtools-$(SAMVER).tar.bz2
	rm -f samtools-$(SAMVER).tar.bz2

libhts.a: samtools-$(SAMVER)/Makefile
	cd samtools-$(SAMVER)/htslib-$(SAMVER) && \
		CC="$(CC)" CFLAGS="$(PORTABLE_CFLAGS)" ./configure && \
		$(MAKE) -j$(JOBS) CFLAGS="$(PORTABLE_CFLAGS)" libhts.a
	cp samtools-$(SAMVER)/htslib-$(SAMVER)/libhts.a libhts.a

longphase:
	@if [ "$(OS)" = "Linux" ] && [ "$(ARCH)" = "x86_64" ]; then \
		curl -L -o longphase-$(LPVER).tar.xz https://github.com/twolinin/longphase/releases/download/v$(LPVER)/longphase_linux-x64.tar.xz && \
		tar -xJf longphase-$(LPVER).tar.xz && \
		mv longphase_linux-x64 $@ && \
		rm -f longphase-$(LPVER).tar.xz; \
	else \
		curl -L -o v$(LPVER).tar.gz https://github.com/twolinin/longphase/archive/refs/tags/v$(LPVER).tar.gz && \
		tar -zxf v$(LPVER).tar.gz && \
		(cd longphase-$(LPVER) && autoreconf -i && CC="$(CC)" CXX="$(CXX)" CFLAGS="-O3" CXXFLAGS="-O3" ./configure && $(MAKE) -j$(JOBS)) && \
		cp longphase-$(LPVER)/longphase $@ && \
		rm -rf v$(LPVER).tar.gz longphase-$(LPVER); \
	fi

clean: clean_libclair3 clean_realign clean_htslib clean_longphase

clean_htslib:
	@if [ -d samtools-$(SAMVER) ]; then $(MAKE) -C samtools-$(SAMVER) clean || true; fi
	@if [ -d samtools-$(SAMVER)/htslib-$(SAMVER) ]; then $(MAKE) -C samtools-$(SAMVER)/htslib-$(SAMVER) clean || true; fi
	rm -f libhts.a

clean_longphase:
	rm -rf longphase longphase-$(LPVER)

clean_libclair3:
	rm -f libclair3.so libclair3*.so libclair3.c libclair3.o

clean_realign:
	rm -f preprocess/realign/realigner preprocess/realign/debruijn_graph preprocess/realign/*.o
