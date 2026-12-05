# QCD axion misalignment screen

This folder contains a deterministic Link 4 filter for the pre-inflationary QCD axion model class in the frozen gate. It solves the published anharmonic abundance fit, verifies its analytic logarithmic response against a centered difference, scans the declared $f_I/f_a$ values, and exports strict JSON plus CSV.

The saved run command uses only Python's standard library and works on macOS and Linux aarch64. On macOS, it reads the 1-minute load average and refuses to start at load `>= 24`; on Linux, it reads the 1-minute load and `MemAvailable`, refuses load `> 16`, requires at least twice the declared peak-memory estimate, and records guard inputs and peak RSS. A fixed Mac-derived configuration is checked at runtime for platform consistency.

Run the full verification suite with `python3 -m pytest -p no:cacheprovider -W error`. Run the frozen calculation through the tracked experiment runner using `python3 -B reproduce.py --tracked` from this directory. The output remains conditional; no stabilized vacuum or Gate 5 grade is supplied.
