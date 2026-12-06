# QCD axion misalignment screen

This folder contains a deterministic Link 4 filter for the pre-inflationary QCD axion model class in the frozen gate. It solves the published anharmonic abundance fit, verifies its analytic logarithmic response against a centered difference, scans the declared $f_I/f_a$ values, and exports strict JSON plus CSV.

The CDI reducer follows the strict-bound contact rule: relative contact within `1e-12` of `beta_iso_max` remains `UNDETERMINED`, while survival and exclusion require values strictly below and above the threshold. Numeric JSON `n_II=1` and `n_II=1.0` are equivalent; booleans and non-finite values are rejected. Handoff read-back rejects duplicate JSON keys and non-standard numeric constants.

The saved run command uses only Python's standard library and works on macOS and Linux aarch64. Before a tracked local launch, check that fewer than two swarm runs are active. On macOS the runner reads `top -l 1 -n 0` and `memory_pressure`, requires CPU idle `>= 15%` and free memory `>= 25%`, and records both measurements and thresholds. On Linux it reads the 1-minute load and `MemAvailable`, refuses load `> 16`, requires at least twice the declared peak-memory estimate, and records guard inputs and peak RSS. A fixed Mac-derived configuration is checked at runtime for platform consistency.

Run the full verification suite with `python3 -m pytest -p no:cacheprovider -W error`. Run the frozen calculation through the tracked experiment runner using `python3 -B reproduce.py --tracked` from this directory. The output remains conditional; no stabilized vacuum or Gate 5 grade is supplied.
