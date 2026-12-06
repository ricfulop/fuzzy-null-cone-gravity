# Wave 25 Link 4: primordial tensors and axion isocurvature

**Verdict: reusable Day-0 constraints are frozen and replayable; no Link 3 candidate was scored, and this earns no Gate 5 credit.**

## Scope and disposition

This package handles only the primordial tensor amplitude and scale-invariant, uncorrelated cold-dark-matter isocurvature from a light axion already present during inflation. The other Link 4 components remain with their separate owners. The filter is candidate-dependent: without a stabilized vacuum and its cosmological history, the output is `UNDECIDED`, not a theory exclusion or pass. This follows Erratum 36's requirement for a quantitative prediction from the actual surviving vacuum and EFT.

## Frozen numerical corridors

### Primordial tensors

At pivot $k=0.05\,\mathrm{Mpc}^{-1}$, the conservative current gate is the BICEP/Keck BK18 result combined with Planck and WMAP, $r_{0.05}<0.036$ at 95% confidence. Under standard Einstein gravity and vacuum tensor production,

$$H_* = \pi M_{\rm Pl}\sqrt{A_s r/2},\qquad A_s=2.1\times10^{-9},\quad M_{\rm Pl}=2.435\times10^{18}\,\mathrm{GeV}.$$

The current limit corresponds to $H_*<4.70\times10^{13}\,\mathrm{GeV}$ under those assumptions. A prediction is excluded only when its full 95% lower envelope exceeds $0.036$; it survives this current screen only when its full 95% upper envelope is at or below $0.036$. An interval that crosses the threshold is `UNDECIDED`.

Future figures are reach targets, not present limits: Simons Observatory SAT targets $\sigma(r)=0.003$; the reformed 2026 LiteBIRD mission design targets $\delta r<0.002$ at 68% confidence; and the CMB-S4 Science Book gives a design goal of $r<0.002$ at 95%. The first two are uncertainty targets and the last is an upper-limit goal; the code preserves these as distinct metrics rather than treating them as interchangeable observations.

### Pre-inflationary axion CDI

The frozen 95% threshold is $\beta_{\rm iso}(0.05)<0.0245$ for the fixed, scale-invariant $n_{II}=1$ case, uncorrelated with adiabatic fluctuations. This is the Planck-only result in a 2026 analysis that also tests Planck+ACT and Planck+SPT; those combinations give weaker fixed-tilt limits of 0.0336 and 0.0262. The older, broader scale-invariant CDI benchmark is 0.038. The selected 0.0245 bound is explicitly scoped to that analysis's $n_{II}=1$ likelihood.

For axion fraction $F_a=\Omega_a/\Omega_{\rm DM}$, inflationary normalization $f_I$, late-time decay constant $f_a$, initial angle $\theta_i$, and abundance response $D=\partial\ln\Omega_a/\partial\theta_i$, the screened isocurvature amplitude is

$$A_I=\left(F_a\frac{H_*}{2\pi f_I}D\right)^2,\qquad \beta_{\rm iso}=\frac{A_I}{A_s+A_I}.$$

Inverting the frozen threshold gives

$$H_* < \frac{2\pi f_I}{F_a|D|}\sqrt{A_s\frac{0.0245}{1-0.0245}}.$$

At the reference values $f_I=10^{12}\,\mathrm{GeV}$, $F_a=1$, and harmonic response $D=2/\theta_i$ with $\theta_i=1$, the bound is $H_*<2.28\times10^7\,\mathrm{GeV}$. This illustrates the tension between detectable tensor amplitudes and a conventional pre-inflationary axion component; it is a reference normalization, not an abundance-validated QCD-axion vacuum. The distinction between $f_I$ and $f_a$ is mandatory: the inflationary fluctuation is set by $f_I$, while the relic abundance and its derivative require the late-time potential and $f_a$.

Synthetic reachability controls produce $\beta_{\rm iso}=4.80\times10^{-3}$ at $H_*=10^7\,\mathrm{GeV}$ and $0.325$ at $10^8\,\mathrm{GeV}$ for those reference parameters. They exercise the pass and fail branches; they are not proposed cosmologies. The code returns `UNDECIDED` for missing $f_I$, $f_a$, $\theta_i$, abundance response, a non-unit tilt, nonzero correlation, or an unverified pre-inflationary PQ history. Non-scale-invariant spectra require a candidate-matched likelihood and are outside this gate.

No future numerical axion-isocurvature threshold is frozen: the forecast depends on the tilt, transfer functions, mass range, correlation and survey likelihood. Simons Observatory, LiteBIRD and CMB-S4 sensitivities must not be converted into an unsupported future exclusion line.

## Link 3 handoff fields

For each actual vacuum, the next audit needs: the tensor spectrum and uncertainty at the frozen pivot; $A_s$ and its pivot; the inflationary Hubble scale and tensor tilt; $f_I$ and $f_a$; the stabilized axion potential and mass history; $\theta_i$; a computed $F_a$ and $D$ with uncertainties; PQ breaking/restoration history; the isocurvature spectral tilt and cross-correlation; and the post-inflationary transfer history. Incomplete or nonmatching inputs stay `UNDECIDED`. The current package has no route to upgrade itself into a Gate 5 result without that vacuum-level handoff.

## Literature and frozen provenance

- BICEP/Keck Collaboration, [BICEP/Keck XV: The BICEP3 CMB Polarimeter and the First Three Year Data Set](https://arxiv.org/abs/2110.00482), with the BK18 $r_{0.05}<0.036$ result also summarized in [the collaboration's 2024 status paper](https://arxiv.org/abs/2405.19469).
- Planck Collaboration, [Planck 2018 results. X. Constraints on inflation](https://doi.org/10.1051/0004-6361/201833887).
- Petretti et al., [CMB Constraints on Pre-Inflationary Axion Dark Matter Isocurvature](https://arxiv.org/abs/2606.11312), 2026 preprint; used for the fixed-$n_{II}=1$ 0.0245 bound and its stated spectrum assumptions.
- Simons Observatory Collaboration, [The Simons Observatory: science goals and forecasts](https://www.repository.cam.ac.uk/items/d1f5051e-46d6-4331-8166-9fbd44d9e048).
- LiteBIRD Collaboration, [LiteBIRD Mission Overview after Mission Reformation](https://arxiv.org/abs/2607.25285).
- [CMB-S4 Science Book](https://cmb-s4.uchicago.edu/book.php).

Frozen gate SHA-256: `4df2c3f9864c9413b6975dfab142742bd424abbf21df24452b3c325665d1e98b`. The gate was committed before deterministic reproduction and tests. No parameter sweep or compute run was launched; remote spend is $0. No Lean formalization was attempted because this unit is a likelihood-screening protocol and numerical identity check, not a theorem about the gravity model.
