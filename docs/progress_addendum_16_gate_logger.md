# Addendum 16: fault-tolerant GPS gate; Sensor Logger analysis

## Gate (`code/cci_gate.py`, test `test_gate.py`, experiment `exp_gate.py`, synthetic)
Checking a fix against the previous one through the motion bounds changed nothing (3/20 -> 3/20): it repeats the set test.
The gate instead assumes at most q faulty among 2q+1 recent fixes and uses the (q+1)-th tightest bound per direction.
Flights with an unflagged violation, fixes every 30 s (old rule -> q=1): 10% faulty 3 -> 0; 30% faulty 8 -> 0.
Fixes every 5 s: 10% 3 -> 0; 30% faulty 4 -> 1 (q=2: 0). Cost: median final volume about 7 times (30 s) and 4 times (5 s) larger.
A real violation (600 m jump) raises the alarm after 3 fixes (median 210 s for a jump at 140 s, 160 s with 5 s fixes);
positions in between are NOT covered. A consistent offset (spoofing) raises the same alarm and is then followed.

## Sensor Logger (`code/exp_sensor_logger.py`, test `test_sensor_logger.py`)
Modes car, walk, elevator. Tested on made-up files only; NO real recording has been analysed yet.
Limits are preset assumptions. The elevator band from acceleration alone is very wide (tens of metres in 40 s).
