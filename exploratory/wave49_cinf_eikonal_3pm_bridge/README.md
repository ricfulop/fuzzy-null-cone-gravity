# Wave 49 Track 3 | Smooth $C^\infty$ spectral eikonal and 2-loop ACV/DHRV 3PM bridge

This lane implements `W49-CINF-EIKONAL-3PM`, replacing the hard-edge square-root threshold of `W48-UNIFIED-EIKONAL-BRIDGE` with a strictly positive normalized $C^\infty$ Friedrichs bump spectral density on $[1.0, 2.5]$ inside the clean Wave 47 6-family Weyl framework, and constructing the splice-free impact-parameter eikonal phase $\hat{\delta}_{\rm eik} = \hat{\delta}_0^{C^\infty} + \hat{\delta}_1^{\rm 2PM} + \hat{\delta}_2^{\rm 3PM,ACV}$ with explicit 2-loop ACV/DHRV 3PM gravitational scattering.

## Verification

Run from the repository root using the pinned Wave 47 offline Python 3.12 toolchain (or any Python 3.12 environment with `numpy`, `scipy`, `mpmath`, `python-flint`, `sympy`, `matplotlib`, `pillow`, `pytest`, and Lean 4.36.0):

```sh
exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/local.sh -W error -m pytest -q -p no:cacheprovider exploratory/wave49_cinf_eikonal_3pm_bridge/tests
exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/local.sh -W error exploratory/wave49_cinf_eikonal_3pm_bridge/hygiene.py
exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/local.sh -W error exploratory/wave49_cinf_eikonal_3pm_bridge/lean_check.py
exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/local.sh -W error exploratory/wave49_cinf_eikonal_3pm_bridge/reproduce.py --check
```

The lane mirror at `artifacts/wave49-cinf-eikonal-3pm-bridge-2026-12-09/` is byte-identical (`diff -rq`).
