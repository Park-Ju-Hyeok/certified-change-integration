CC ?= gcc
# optional: make ARCH=-march=native  (faster on this machine, not portable)
ARCH ?=
CFLAGS = -std=c99 -O3 $(ARCH) -ffreestanding -ffp-contract=off -fno-fast-math -fno-builtin -Wall -Wextra -pedantic -Werror -fPIC
SRC = cci_distance.c cci_planar.c cci_spatial.c cci_orbit.c
OBJ = $(SRC:.c=.o)
all: libcci_cert.a libcci_cert.so
%.o: %.c cci_cert.h cci_stream.h cci_iv.h cci_env.h
	$(CC) $(CFLAGS) -c $< -o $@
libcci_cert.a: $(OBJ)
	ar rcs $@ $(OBJ)
libcci_cert.so: $(OBJ)
	$(CC) -shared -nostdlib -o $@ $(OBJ)
test: libcci_cert.so
	python3 test_c.py
clean:
	rm -f test_stream $(OBJ) libcci_cert.a libcci_cert.so

# host test of the streaming API (links libm; the library does not)
test_stream: test_stream.c libcci_cert.a
	$(CC) -std=c99 -O2 -ffp-contract=off -Wall -Wextra -Werror $< libcci_cert.a -lm -o $@

check-stream: test_stream
	./test_stream
