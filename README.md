# Certified Integration from Finite Changes and Derivative Bounds

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25516875.svg)](https://doi.org/10.5281/zenodo.25516875)

*Guaranteed integral enclosures from function samples and derivative certificates, with a speed-log distance tool.*

**Author:** Park JuHyeok ([ORCID 0009-0003-7180-273X](https://orcid.org/0009-0003-7180-273X))  
**Status:** working draft · first version 2026-12-22 · not peer reviewed  
**Paper:** [`paper/main.pdf`](paper/main.pdf) (source: [`paper/main.tex`](paper/main.tex))

## Abstract

Finitely many function values do not determine an integral. This project combines the observed **changes** of a function with a **certificate** (a condition on the function that is assumed or proved) and returns an interval that contains the true value.
If the certificate is false, the guarantee is void. The work started under the working name "Universal Change Calculus" (UCC), which explains the `ucc_` file prefix; it is not a claim of universality.

## Main results

| | |
|---|---|
| Data alone | give only a lower bound on a Hölder constant [Known] |
| Order-n enclosure | exact range of the integral as a convex dual; **every multiplier gives a valid bound** [A] |
| n = 1, 2 | closed forms on a single panel [A] |
| Adaptive bisection | halves the width; stops with fewer than C·L²/ε intervals [A] |
| Worst case | no method beats the midpoint rule on a whole Hölder class [Known] |
| Distance from a speed log | exact range in linear time [A] |
| Speed log + position fixes (1-D) | exact range as a finite convex program [A]; not in the paper yet |
| Speed + heading log (2-D) | polygon containing the position [N]; not in the paper yet |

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
| **[Open]** | not established: rigorous rounding, instance optimality, differentiation, automatic handling of jumps and oscillation |

- **Novelty is not established.** See "Relation to prior work" in the paper; no systematic literature comparison has been done.
- No outward rounding: the bounds are **not** computer-assisted proofs.
- The order-n solver was tested only for n ≤ 4 and N ≤ 24.
- The distance experiment uses synthetic data.

## Repository layout

```
paper/main.tex, main.pdf     paper
code/ucc_engine.py           slope-certified adaptive integration
code/ucc_curvature.py        curvature-certified adaptive integration
code/ucc_general.py          global order-n enclosure
code/ucc_distance.py         distance range from a speed log (command-line tool)
code/ucc_tests.py            tests
code/ucc_fusion.py           speed log + position fixes (docs/progress_addendum_4_fusion.md; not yet in the paper)
code/test_fusion.py          tests for the fusion solver
code/ucc_planar.py           planar dead reckoning (docs/progress_addendum_5_planar.md; not yet in the paper)
code/stress_sim.py           stress simulator (docs/progress_addendum_6_stress.md)
code/analyze_gyro.py         stationary gyroscope analysis (docs/progress_addendum_7_phone_gyro.md)
code/heading_error.py         gyro attitude error cone (docs/progress_addendum_8_rotation_2d.md)
code/ucc_spatial.py           3-D enclosure (docs/progress_addendum_9_spatial.md)
code/exp_real_attitude.py     attitude check on real gyro recordings (docs/progress_addendum_10_real_rotation.md)
code/ucc_fusion3d.py         3-D fusion with position and attitude fixes (docs/progress_addendum_11_fusion3d.md)
code/exp_motion.py           free-motion phone recordings (docs/progress_addendum_12_free_motion.md)
code/exp_*.py                scripts for the tables in the paper
docs/                        research notes, including dead ends and corrections
logs/                        run logs and environment
run_all.sh                   re-run tests and experiments (about 6 minutes on the machine used)
```

## Reproduce

```bash
pip install -r requirements.txt
bash run_all.sh
cd paper && latexmk -pdf main.tex
```

Distance tool (CSV without header: time in seconds, speed in m/s):

```bash
python3 code/ucc_distance.py log.csv --brake 8 --accel 3 --vmax 40 --err 0.3
```

## Citation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25516875.svg)](https://doi.org/10.5281/zenodo.25516875)

See also [`CITATION.cff`](CITATION.cff):

> Park JuHyeok. *Certified Integration from Finite Changes and Derivative Bounds* (v0.1.0, working draft). 2026. https://doi.org/10.5281/zenodo.25516875

## AI-assistance statement

The initial research outline was supplied by the author. The subsequent definitions, proofs, code, experiments, paper and repository structure were produced with substantial assistance from Claude (Anthropic).
The author is responsible for the content.

## License

Code: MIT (see [`LICENSE`](LICENSE)). Paper text (`paper/`): CC BY 4.0.

## Integrity

```bash
sha256sum -c CHECKSUMS.sha256
```
