# Addendum 9: First 3-D step (`code/ucc_spatial.py`)

Speed log plus direction-of-motion log with an error cone. For each direction n the support function is bounded by
integrating max v cos(max(0, angle(n, u) - cone)). This is the 2-D formula on the sphere.

## Results [N], synthetic data (`code/exp_spatial.py`)
- No violations (errors were generated inside the assumed cone, so this checks the code, not the assumptions).
- Polytope (126 directions) is about half the volume of the per-axis box.
- With gyro-only attitude the cone reaches about 11 deg at 60 s and 55 deg at 300 s: long flights need attitude and position fixes.

## Not covered
Spacecraft (gravity, orbits), wind, angle of attack, side slip, position fixes in 3-D, dynamics dx/dt = f(x, u), outward rounding.
