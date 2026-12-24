# Addendum 18: C99 core with outward rounding

See `c/README.md`. Logs: `logs/test_c.log`. Built with interval arithmetic by one-ulp outward steps (no `fesetround`,
which compilers may ignore). The four engines of the request are covered: distance, planar, spatial, orbit.
