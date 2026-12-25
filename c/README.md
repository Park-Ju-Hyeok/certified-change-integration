# cci_cert: C99 core with outward rounding

Distance from a speed log, 2-D and 3-D enclosures, and the Clohessy-Wiltshire tube. API: `cci_cert.h`.
`make` builds the library; `make test` runs the checks (Python with numpy, scipy, mpmath).

## What is guaranteed, and by what
Every arithmetic result is moved one unit in the last place outward (`cci_iv.h`); `sqrt`, `sin`, `cos` are implemented here
with verified bounds. Given IEEE 754 binary64 round-to-nearest, no flush-to-zero, no fast-math and a conforming compiler,
rounding cannot make a returned bound tighter than the stated formula. This is an argument by construction, **not a formal
verification**, and it does not make any sensor or motion assumption true. The orbit linearisation term is an unproved estimate.

## Streaming (cci_stream.h)
`init` with the first sample, then `step` once per sample. `H` (or `lo`, `hi`) holds at the time of the last
accepted sample. See the header for return codes and the latching rule.

- Causal: later readings are not propagated backwards, so bounds are in general looser than batch bounds.
- Work per step is bounded by CCI_STREAM_CELLS x directions (orbit: directions x burns).
- Orbit: the burn-error convolution is replaced by sliding-window sums, O(1) per step.
  Burns must be known at `init`. The separation check of `cci_orbit_check` runs inside every step.
- State sizes with the default macros: distance 104 B, planar 6 KB, spatial 13 KB, orbit 33 KB.
- The target needs IEEE doubles with subnormals (no flush-to-zero).
- Not measured on a microcontroller. Cortex-M4/M7 builds use software double arithmetic here.

Test: `make check-stream`.

## Speed and stack
`cci_spatial` processes blocks of 32 cells x 32 directions held on the stack (about 6 KB with gcc -O3).
On a small target, build with `-DCCI_CELLS=4 -DCCI_DIRS=4` to use less stack; results are identical, only slower.

## Checked
- Against exact rationals (distance) and 50-digit arithmetic (primitives, planar, spatial, orbit): never narrower.
- Agreement with Python within 2e-9 m. gcc -O0, -O2, -O3 -march=native.
- With the outward step of the arithmetic removed, the primitive, distance and orbit checks fail. The planar and spatial
  checks do NOT detect it (other margins hide it), so for those two the guarantee rests on construction, not on testing.
- Compiles for Cortex-M4 and M7 (zig cc 0.13). Only compiler double-precision runtime routines (`__aeabi_d*`) remain
  external; no libc or libm. **Not run on any target hardware.**

## Not covered
Fusion with fixes, GPS gate, wind, attitude cones from a gyro, polytope construction (Python only). No incremental
(streaming) interface: each call processes the whole log. On a desktop, 3-D for 300 s and 126 directions took about 0.15 s;
embedded timing is unmeasured. No coding-standard audit (MISRA), no requirements traceability, no DO-178C or NASA NPR 7150.2 process.
