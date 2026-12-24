CC ?= gcc
# optional: make ARCH=-march=native  (faster on this machine, not portable)
ARCH ?=
CFLAGS = -std=c99 -O3 $(ARCH) -ffreestanding -ffp-contract=off -fno-fast-math -fno-builtin -Wall -Wextra -pedantic -Werror -fPIC
SRC = cci_distance.c cci_planar.c cci_spatial.c cci_orbit.c
OBJ = $(SRC:.c=.o)
all: libcci_cert.a libcci_cert.so
%.o: %.c cci_cert.h cci_iv.h cci_env.h
	$(CC) $(CFLAGS) -c $< -o $@
libcci_cert.a: $(OBJ)
	ar rcs $@ $(OBJ)
libcci_cert.so: $(OBJ)
	$(CC) -shared -nostdlib -o $@ $(OBJ)
test: libcci_cert.so
	python3 test_c.py
clean:
	rm -f $(OBJ) libcci_cert.a libcci_cert.so
