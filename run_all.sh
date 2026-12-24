#!/usr/bin/env bash
# Re-runs every test and experiment (needs NumPy >= 2.0 and SciPy). Logs are written to logs/.
set -u
cd "$(dirname "$0")/code"; mkdir -p ../logs
{ date -u +%FT%TZ; python3 --version; python3 -c "import numpy,scipy;print('numpy',numpy.__version__,'scipy',scipy.__version__)"; } | tee ../logs/environment.txt
rc=0
for s in cci_tests exp_adaptive exp_global exp_distance test_fusion exp_fusion exp_planar exp_stress exp_spatial test_fusion3d exp_fusion3d test_orbit_wind exp_orbit exp_wind test_upgrade exp_upgrade exp_robust test_gate exp_gate test_sensor_logger; do
  echo "== $s.py"; ( time python3 -B "$s.py" ) > "../logs/$s.log" 2>&1; e=$?; echo "   exit=$e"; [ $e -ne 0 ] && rc=1
done
# C core (needs a C compiler and mpmath)
echo "== c/test_c.py"; ( cd ../c && python3 -B test_c.py ) > ../logs/test_c.log 2>&1; e=$?; echo "   exit=$e"; [ $e -ne 0 ] && rc=1
[ $rc -eq 0 ] && echo "ALL RUNS FINISHED" || echo "SOME RUN FAILED"
exit $rc
