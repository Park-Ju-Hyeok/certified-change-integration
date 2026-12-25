# Certified Integration from Finite Changes and Derivative Bounds

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25623803.svg)](https://doi.org/10.5281/zenodo.25623803)

*Guaranteed integral enclosures from function samples and derivative certificates, with a speed-log distance tool.*

**Author:** Park JuHyeok ([ORCID 0009-0003-7180-273X](https://orcid.org/0009-0003-7180-273X))  
**Status:** working draft · v1.1.0 (2026-12-25) · first version 2026-12-22 · not peer reviewed  
**Paper:** [`paper/main.pdf`](paper/main.pdf) (source: [`paper/main.tex`](paper/main.tex))

## Abstract

Finitely many function values do not determine an integral. This project combines the observed **changes** of a function with a **certificate** (a condition on the function that is assumed or proved) and returns an interval that contains the true value.
If the certificate is false, the guarantee is void.

## New in v1.1.0

- **Faster C99 core and Python loops.** Batch results were bit-identical to v1.0.0 in differential tests. `cci_spatial` now uses about 6 KB of stack (see [`c/README.md`](c/README.md)).
- **Streaming API** ([`c/cci_stream.h`](c/cci_stream.h)): `init`/`step` for distance, planar, spatial and orbit. It is causal, so bounds are in general looser than batch bounds. Not yet run or timed on a microcontroller. Test with `make -C c check-stream`.

## Main results

| | |
|---|---|
| Data alone | give only a lower bound on a Hölder constant [Known] |
| Order-n enclosure | exact range of the integral as a convex dual; **every multiplier gives a valid bound** [A] |
| n = 1, 2 | closed forms on a single panel [A] |
| Adaptive bisection | halves the width; stops with fewer than C·L²/ε intervals [A] |
| Worst case | no method beats the midpoint rule on a whole Hölder class [Known] |
| Distance from a speed log | exact range in linear time [A] |
| Speed log + position fixes (1-D) | exact range as a finite convex program [A] |
| Position enclosure (2-D, 3-D) | polytope containing the position from speed, direction and fixes [A, N] |

## Navigation extensions (paper, Section "Extensions")

Synthetic data unless stated. Every guarantee assumes the stated sensor and motion bounds.

| topic | result | note |
|---|---|---|
| 3-D fusion, 300 s, fixes every 30 s | median volume 3.85e10 → 1.16e6 m3 | [11](docs/progress_addendum_11_fusion3d.md) |
| Faulty GPS fixes (10% / 30%, every 30 s) | flights leaving the set 3, 8 → 0 of 20; volume about 7x | [16](docs/progress_addendum_16_gate_logger.md) |
| Wind and slip | ignoring them violates the set; learned mean wind shrinks volume 1.6–3.3x | [13](docs/progress_addendum_13_orbit_wind.md), [14](docs/progress_addendum_14_upgrades.md) |
| Orbit (Clohessy–Wiltshire) and thrust | no violation against two-body simulation | [13](docs/progress_addendum_13_orbit_wind.md), [14](docs/progress_addendum_14_upgrades.md) |
| Phone gyro (**real data**, one phone) | rotation end errors 6–8° inside cones of 38–47° | [10](docs/progress_addendum_10_real_rotation.md), [12](docs/progress_addendum_12_free_motion.md) |

**First real-data checks** ([17](docs/progress_addendum_17_real_data.md), one recording each): on a bus ride and a walk, 99.6% and 100% of held-out GPS points were inside; using the gyro made the area 2.3–9.6 times (bus) and 1.6–1.9 times (walk) smaller.

**Not yet done:** no check against accurate ground truth; no repeated recordings.

## Evaluations needed for half-width 1e-10 on [0,1]

| function | slope | curvature | SciPy `quad` (evals, actual error) |
|---|---|---|---|
| \|x-1/3\| | 18 | 33 | 189, 5.6e-17 |
| x² | 57,695 | 3 | 21, 5.6e-17 |
| sin 10x | 279,378 | 6,999 | 21, 2.8e-17 |
| narrow spike | 16,062 | 1,305 | 63, **1.8e-3** (reported estimate 7.7e-73) |

The methods use more information (the formula, via interval differentiation) than `quad`, and the cost of differentiation is not counted.

## Proof status (read this first)

| Tag | Meaning |
|---|---|
| **[A]** | analytic argument written in the paper, not independently checked |
| **[N]** | floating-point experiment |
| **[Known]** | classical fact, restated |
| **[Open]** | not established: instance optimality, differentiation, automatic handling of jumps and oscillation |

- **Novelty is not established.** See "Relation to prior work" in the paper; no systematic literature comparison has been done.
- Outward rounding is provided by the C core ([`c/`](c/README.md)) for distance, planar, spatial and orbit enclosures, and by `code/cci_exact.py` for the first-order 1-D integral. The Python fusion, GPS gate, wind and polytope code has none. Nothing here is formally verified, and rounding safety does not make the sensor assumptions true.
- The order-n solver was tested only for n ≤ 4 and N ≤ 24.
- The distance experiment uses synthetic data.
- Fault-tolerant GPS gate: valid only if at most q fixes in a window are faulty; spoofing cannot be detected as such.

## Repository layout

```
paper/main.tex, main.pdf     paper
c/                           C99 core with outward rounding, batch and streaming (no libc/libm, no dynamic memory)
code/cci_engine.py           slope-certified adaptive integration
code/cci_curvature.py        curvature-certified adaptive integration
code/cci_general.py          global order-n enclosure
code/cci_distance.py         distance range from a speed log (command-line tool)
code/cci_tests.py            tests
code/cci_fusion.py           speed log + position fixes, 1-D
code/cci_planar.py           planar dead reckoning
code/stress_sim.py           stress simulator
code/analyze_gyro.py         stationary gyroscope analysis
code/analyze_rotation.py     first rotation test
code/heading_error.py        gyro error cone, including clipping
code/cci_spatial.py          3-D enclosure
code/cci_fusion3d.py         3-D fusion with position and attitude fixes
code/cci_gate.py             fault-tolerant GPS gate
code/cci_wind.py             wind, slip, learned mean wind
code/cci_orbit.py            orbital relative motion and thrust
code/cci_exact.py            rounding-free 1-D enclosure
code/exp_sensor_logger.py    analysis of Sensor Logger recordings (car, walk, elevator)
code/exp_real.py             real position recordings (raw data not included)
code/exp_motion.py, exp_real_attitude.py   checks on real gyro recordings (raw data not included)
code/exp_*.py, test_*.py     experiments and tests
docs/                        research notes, including dead ends and corrections
logs/                        run logs and environment
run_all.sh                   re-run tests and experiments (exp_gate.py alone takes more than 5 minutes)
```

## Reproduce

```bash
pip install -r requirements.txt
bash run_all.sh
# a real recording (see the script for the required sensors):
# python3 code/exp_sensor_logger.py recording.zip --mode car --plot car.png
cd paper && latexmk -pdf main.tex
```

Distance tool (CSV without header: time in seconds, speed in m/s):

```bash
python3 code/cci_distance.py log.csv --brake 8 --accel 3 --vmax 40 --err 0.3
```

## Citation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25623803.svg)](https://doi.org/10.5281/zenodo.25623803)

See also [`CITATION.cff`](CITATION.cff):

> Park JuHyeok. *Certified Integration from Finite Changes and Derivative Bounds* (v1.1.0, working draft). 2026. https://doi.org/10.5281/zenodo.25623803

## AI-assistance statement

The initial research outline was supplied by the author. The subsequent definitions, proofs, code, experiments, paper and repository structure were produced with substantial assistance from Claude (Anthropic).
The author is responsible for the content.

## License

Code: MIT (see [`LICENSE`](LICENSE)). Paper text (`paper/`): CC BY 4.0.

## Integrity

```bash
sha256sum -c CHECKSUMS.sha256
```
