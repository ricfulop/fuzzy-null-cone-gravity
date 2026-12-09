# Wave 49 desert bridge with Dirac neutrinos

**Frozen verdict: `PARTIAL_C1A_N1_DESERT`.** Both axion-scale variants pass the ±2σ input box in the mixed-order benchmark. The Dirac source reaches the baryon target in the specified one-flavor network, and the computed threshold shifts pass the finite-IR AMD-01 gate. A complete two-loop scalar–Yukawa flow and four one-loop Wilson-coefficient channels remain open. The benchmark addresses perturbative EFT consistency at the tested inputs.

## D1. RGE, axion and decay results

- With $f_a=2.22\times10^{11}$ GeV and $10^{12}$ GeV, respectively, the ±2σ boxes each pass **125/125** and the ±3σ boxes each pass **294/343**. All 49 failures per scale occur on the $\alpha_s=-3\sigma$ plane, where $M_U$ falls below $1.11\times10^{16}$ GeV. Across both full boxes, $M_U=1.084$–$1.914\times10^{16}$ GeV and the smallest sampled Higgs quartic is 0.01430. The species ceiling is $3.989\times10^{16}$ GeV at weight 411, including the PQ radial mode.
- The existing $D_{1L}$ assignment gives $N_{\rm DW}=1$ at both axion scales with zero additional colored multiplets and a neutral tree-level decay vertex. The PQ mass Yukawa is 0.02167 at the lower scale and 0.004812 at the higher one. The $Y=0$ extra-triplet diagnostic raises $M_U$ to $(1.012$–$1.379)\times10^{17}$ GeV. The $Y=-1/3$ extra triplet gives $(1.038$–$1.422)\times10^{17}$ GeV. Both exceed the $3.904\times10^{16}$ GeV ceiling of the corresponding extra-matter spectrum.
- For each $f_a$ at each tested top offset (central and +2σ), **36/39** sampled decay Yukawas clear both the benchmark RGE conditions and $\tau<0.1$ s. The passing sampled range is $6.525\times10^{-16}$ to 0.11744. The two smallest points fail the lifetime cut, and $y=0.3$ drives the Higgs quartic negative. The large gap between the last two Yukawa samples leaves the continuous upper endpoint unresolved.
- The lifted N2 diagnostic is separate from the N1 decision. At $\langle\sigma\rangle=3.0\times10^{12}$ GeV the mixed-order flavon flow reaches $M_P$ with positive sampled $\lambda_\sigma$ for threshold values 0.23 and 0.30. The threshold choice 0.04 gives $\min\lambda_\sigma=-0.07792$. The lower $2.48\times10^{12}$ GeV comparison point also has positive flow at the larger quartics. This is a fixed-$M_{\rm VL}$ comparison, with a numerical seesaw reconstruction in the light Takagi basis.

## D2. Dirac Boltzmann network

With gauge inputs taken from the central lower-$f_a$ RGE, separate LSODA and Radau integrations at $\sin\delta=0.04661505$ return $\eta_B=6.1200\times10^{-10}$ and $\Delta N_{\rm eff}=0.01826733$. The relative difference between the baryon yields is below $10^{-8}$. The phase was fitted to the baryon target. The radiation yield is an output of the specified kinetic model.

At fixed doublet masses, **876/900** sampled Yukawa pairs admit a phase in $0.01\le\sin\delta\le0.99$ that hits the target. A fully populated initial right-handed flavor increases $\Delta N_{\rm eff}$ to 0.02494. Dropping the modeled off-shell scattering term shifts the baryon yield by about 0.012%. This is a one-flavor, one-evolving-doublet treatment with Maxwell–Boltzmann statistics.

## D3. One-loop thresholds and AMD-01

All **28 matching rows** are ADMISSIBLE independently in both unit conventions, for 56 live positive scorings. There are two axion choices, seven rungs and two UV boundary inputs. The smallest coupled margin is 277.97213. All returned margins agree at the stored floating-point precision. The $M_U$ and $\Lambda_{\rm SMG}$ scenarios have zero heavy-matter shifts. At equal-mass rungs the corresponding field is active. The $g_3$ and coupled-wall controls are rejected by the coupled gate, and the zero-IR and missing-coefficient controls fail input validation. Each was scored in both unit conventions.

The calculated channels are $g_2$, $f_2$, and $\beta$, with $c_{hh}=c_{R^2}=0$ in the strict gate convention. The remaining channels $g_3$, $c_{R^2F^2}$, $c_{4\psi}$ and $c_{h\psi}$ retain the inherited boundary inputs. The live implementation and its certified bounds are also carried in the package as byte-identical reference files for standalone replay.

![Desert input box, decay scan, Dirac corridor and live EFT margins](figures/desert.png)

**Figure.** (a) Median and full spread over the sampled top and Higgs inputs at each strong-coupling offset. (b) Minimum Higgs quartic for both top-mass offsets at the lower axion scale. Dotted lines mark the first BBN-safe sample. (c) Phase required to fit the baryon target over the Yukawa grid. Gray cells lack a viable phase, and the cross marks the benchmark Yukawas. (d) Smallest coupled margin across the two boundary inputs at each rung. The colors and markers in (d) use the axion assignments from (a). One deterministic sweep. [PDF](figures/desert.pdf) · [SVG](figures/desert.svg) · [Source data](results/evidence.json)

## Custody and verification

The clean branch starts at `9a33928b676bd7ec4837b9d476d052d52b399371`. Task-0 is `1aee3d28`, and its three files are byte-identical through finalization. The Spark snapshot `4bce856762d67245b8515570fa33e2d984934e46` is 510,420 bytes compressed. Spark used three CPU workers, Python 3.12.3, NumPy 1.26.4 and SciPy 1.11.4. Elapsed sweep time was 26.58 s and the conservative peak RSS bound was 281 MB. The three result files were reconstructed from all 87 stdout chunks and checked against both sets of recorded SHA-256 digests. [Spark ledger](results/spark_ledger.json) · [Custody](results/custody.json)

Lean 4.36.0 checks 32 pure-Init theorems with zero imports, proof holes or warnings and rejects all 16 live semantic mutations. This covers exact coefficient arithmetic, the vectorlike gauge shifts and dimension bounds under the specified charge and Lorentz-count assumptions. [Lean certificate](lean/Desert.lean) · [Lean status](results/lean_status.json)

Use `python3 -B reproduce.py --check` for archive hashes, the frozen verdict, selected local RGE and Boltzmann replays, all live EFT rows and controls, and the Lean mutation suite. The same command works in the lane and in its byte-identical mirror. [Methods and assumptions](methods.md) · [Frozen verdict](results/verdict.json) · [Secondary diagnostics](results/diagnostics.json)
