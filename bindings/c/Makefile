# make                      build libmerkat, shared and static
# make test                 test it from C and C++
# make install PREFIX=/usr  install it with its headers and pkg-config file

PREFIX ?= /usr/local
CARGO ?= cargo
CFLAGS ?= -O2
CXXFLAGS ?= -O2

VERSION := $(shell sed -n 's/^version = "\(.*\)"/\1/p' Cargo.toml)
BUILT := target/release
OUT := target/c
ROOT := $(DESTDIR)$(PREFIX)

# What the static library needs besides the C library.
ifeq ($(shell uname -s),Darwin)
SHARED := libmerkat.dylib
PRIVATE := -liconv
else
SHARED := libmerkat.so
PRIVATE := -lpthread -lm -ldl
endif

C := $(CC) -std=c11 -Wall -Wextra -pedantic $(CFLAGS) -Iinclude
CXX17 := $(CXX) -std=c++17 -Wall -Wextra -pedantic $(CXXFLAGS) -Iinclude
LINK_SHARED := -L$(BUILT) -lmerkat -Wl,-rpath,$(abspath $(BUILT))
LINK_STATIC := $(BUILT)/libmerkat.a $(PRIVATE)

.PHONY: all test install uninstall clean

all:
	$(CARGO) build --release --locked

test: all
	mkdir -p $(OUT)/files
	$(C) tests/test.c $(LINK_SHARED) -lpthread -o $(OUT)/shared-c
	$(C) tests/test.c $(LINK_STATIC) -lpthread -o $(OUT)/static-c
	$(CXX17) tests/test.cpp $(LINK_SHARED) -lpthread -o $(OUT)/shared-cpp
	$(CXX17) tests/test.cpp $(LINK_STATIC) -lpthread -o $(OUT)/static-cpp
	$(C) examples/count.c $(LINK_SHARED) -o $(OUT)/count
	$(CXX17) examples/lookup.cpp $(LINK_SHARED) -o $(OUT)/lookup
	for test in shared-c static-c shared-cpp static-cpp; do \
		$(OUT)/$$test $(OUT)/files || exit 1; \
	done
	$(OUT)/count 5 $(OUT)/files/left.fa $(OUT)/files/example.merkat
	$(OUT)/lookup $(OUT)/files/example.merkat ACGTTGCA NACGTTN
	rm -r $(OUT)/files

install: all
	mkdir -p $(ROOT)/include $(ROOT)/lib/pkgconfig
	install -m 644 include/merkat.h include/merkat.hpp $(ROOT)/include
	install -m 644 $(BUILT)/libmerkat.a $(ROOT)/lib
	install -m 755 $(BUILT)/$(SHARED) $(ROOT)/lib
ifeq ($(SHARED),libmerkat.dylib)
	install_name_tool -id $(PREFIX)/lib/$(SHARED) $(ROOT)/lib/$(SHARED)
endif
	sed -e 's|@prefix@|$(PREFIX)|' -e 's|@version@|$(VERSION)|' \
		-e 's|@private@|$(PRIVATE)|' merkat.pc.in > $(ROOT)/lib/pkgconfig/merkat.pc

uninstall:
	rm -f $(ROOT)/include/merkat.h $(ROOT)/include/merkat.hpp $(ROOT)/lib/libmerkat.a \
		$(ROOT)/lib/$(SHARED) $(ROOT)/lib/pkgconfig/merkat.pc

clean:
	$(CARGO) clean
