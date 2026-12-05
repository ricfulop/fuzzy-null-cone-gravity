# Wave 25 short-range gravity survival filter

The filter carries two published 95% confidence limits into Link 3 candidate intake. The Eöt-Wash single-Yukawa exclusion for gravitational strength $|\alpha|=1$ crosses at 38.6 µm. The authors' toroidal interpretation gives a 30 µm radius crossing. For a flat circle at that radius, higher Kaluza–Klein (KK) modes contribute 37.99% as much radial point force as the first shell at the nominal 52 µm experimental separation. Turning the 30 µm template crossing into an exclusion for the full tower requires a matched torque calculation. [Lee et al., Fig. 5 and conclusion](https://arxiv.org/html/2002.11761#S0.F5)

| Severity | Check | Verdict |
|---|---|---|
| VERIFIED_PASS | Single attractive Yukawa | Published exclusion applies to a matched single-term template with the entire interval satisfying $38.6<\lambda\le100$ µm and $\alpha\ge1$. |
| VERIFIED_PASS | One dominant, flat, localized circle | Published leading-mode exclusion applies in the screen for $30<R<52$ µm and first-shell $\alpha=8/3$. |
| MAJOR | Transfer from the first shell to the full tower | The exact point-source force diagnostic crosses a chosen 10% tail size at $R\simeq17.6991$ µm for $r=52$ µm. This radius is below the 30 µm leading-mode crossing. |
| VERIFIED_PASS | Matter overlap | For identical profiles supported inside a common arc of half width $w$, the first shell retains $\alpha_1\ge1$ up to the exact $w/R$ threshold $\arccos\sqrt{3/8}\simeq0.9117383$. |
| OPEN | Link 4, Gate 5 | No stabilized Link 3 vacuum currently enters the filter with a lab-frame mode spectrum and matter overlaps supplied by this work. |
| OPEN | Multi-mode and warped models | Match the torque template with the full mass and coupling spectrum. |

Severity tally is 0 CRITICAL, 1 MAJOR, 0 MINOR, 3 VERIFIED_PASS and 2 OPEN. The first two rows describe published template results. The next two numerical values evaluate analytic identities and a sufficient inequality. The test suite passed all 16 checks with 0 failures, 0 skips and 0 warnings. It independently sums 148 higher shells and reproduces the rounded point-source results. Independent scientific audit is pending.

## Experimental input and Day-0 rule

The single-Yukawa handoff labels Fig. 5 as **abs_alpha** with construction **gaussian_window_2sigma**. Lee fit one Yukawa term with independent nuisance adjustments at each trial range. The thesis describes a 95% Gaussian integration window symmetric about zero. The paper calls the limit both 95% and 2σ. At 40 µm the rounded thesis row yields a Gaussian window mass of about 0.9544, consistent with 2σ. This is an approximate reconstruction from one rounded row. The handoff keeps the published 95% label.

The separate signed limits use the $\Delta\chi^2=6.17$ contour. At 40 µm these constructions give $|\alpha|_{95}=0.877$ and $+\alpha_{95}=1.06$, respectively. For this intake, $\alpha>0$ denotes attraction, so an attractive term with $\alpha\ge1$ is in the published Fig. 5 exclusion wherever its absolute limit is below 1. A consumer requiring the signed positive contour needs a separate comparison. The 30 µm result carries a distinct label for the reported leading-mode toroidal interpretation. [Lee et al., Fig. 5](https://arxiv.org/html/2002.11761#S0.F5), [Lee thesis, §§11.4–11.5](https://digital.lib.washington.edu/bitstreams/6013936a-da00-42b7-ba0a-4dff0cb05bf8/download)

Use the potential convention $V(r)=-G_Nm_1m_2[1+\alpha e^{-r/\lambda}]/r$ and the reduced Compton relation $mc^2=\hbar c/\lambda$. The crossings 38.6 and 30 µm correspond to mass energies 5.11210 and 6.57757 meV, respectively. Lee et al. measured separations 52 µm to 3.0 mm and fitted one Yukawa term at 66 assumed ranges between 5 µm and 9 mm. Their 30 µm statement is the toroidal interpretation. Kapner et al. explicitly use $\alpha=8/3$ and $\lambda=R$ for one dominant compact extra dimension and report the earlier 44 µm result. The independent HUST publication reported a unit-strength crossing at 48 µm. It is a cross-check here. [Lee et al.](https://arxiv.org/html/2002.11761#S0.F5), [Kapner et al., Fig. 6 and conclusion](https://arxiv.org/pdf/hep-ph/0611184#page=4), [Tan et al.](https://doi.org/10.1103/PhysRevLett.124.051301)

Provide the interval across all controlled model uncertainty. The screen uses strict lower bounds at the rounded published crossings. The upper limit of 100 µm for the single term is a chosen use window within the experimental range scan. The flat-circle leading-mode window is restricted to $R<52$ µm following Lee et al.'s geometrical scope for approximating extra dimensions by one Yukawa term. Its adequacy for actual torque exclusion is open. Neither acceptance window adjusts or combines experimental confidence levels.

| Candidate prediction | Filter use |
|---|---|
| One derived attractive mass-proportional term, with the stated coupling and range intervals | `PUBLISHED_SINGLE_YUKAWA_EXCLUSION` applies when the entire box is excluded by the rule. The candidate's matching calculation must justify a single-term response over the experiment. |
| One dominant flat circle with pointlike colocated visible matter, supplied as its first-shell template | `PUBLISHED_LEADING_MODE_EXCLUSION_ONLY` flags a conflict in that template. Carry the full-tower result as open. |
| Flat-circle full tower, warped or multi-scale geometry, nonuniversal coupling, unknown lab-frame spectrum or only a volume | `TEMPLATE_CHECK_REQUIRED`. The route needs a matched mass-and-overlap prediction and a corresponding experimental response. |
| Matched template whose interval intersects the exclusion region and extends outside it | `UNRESOLVED_BOX_STRADDLE`. Report the overlap without ruling out the whole box. |
| Matched template whose interval is disjoint from this rule | `NO_EXCLUSION_FROM_THIS_RULE`. The rest of the experimental exclusion curve and other measurements can still apply. |

The v4 handoff gives these two outcomes separate labels. This bounded-window rule cannot certify compatibility across the whole short-range gravity corridor. An aggregate requiring every in-scope corridor to be compatible therefore remains open when this is its only gravity rule.

The v4.1 audit correction uses decimal comparisons at both circle endpoints. With synthetic fractional cutoffs of 30.2 and 52.1 µm, a singleton at either open endpoint is disjoint, while an interval extending from either endpoint into the window is unresolved. The handoff records the ideal Gaussian window coverage $100\,\mathrm{erf}(\sqrt{2})=95.4499736104\%$ alongside the published 95% confidence label. The frozen gate supplies the same published crossings. [Independent statistical audit](../wave25-X-E-short-range-stat-audit-2026-12-04/report.md)

Link 3 builders can use this rule for any of the live construction routes once they can supply a response. Record the light spin-2 spectrum in the laboratory frame after the same stabilization used for C1, its wavefunctions sampled by visible matter, and any light scalar, vector, or screened forces. A point-contraction certificate, Kähler volume, PFV tadpole budget, chiral index, or ratio $m_{\mathrm{KK}}L_{\mathrm{AdS}}$ alone provides insufficient information in this screen.

## Circle and overlap derivation

Assume linear Einstein gravity on a flat circle of circumference $2\pi R$, stabilized radion with negligible direct response, conserved nonrelativistic sources, and no brane terms that change wavefunctions or the measured Newton coupling. Each massive spin-2 state contributes $4/3$ times the squared coupling relative to the massless graviton for static sources. This is the ratio of the trace factors $1-1/3$ and $1-1/2$ in the conserved-source exchange. The two momentum signs per level give the $8/3$ coefficient for colocated pointlike sources, with mode mass energy $n\hbar c/R$. This agrees with the convention of the single-dimension interpretation of Kapner et al. and the doubled degeneracy for the equal-radius two-torus in the PDG review. [Kapner et al.](https://arxiv.org/pdf/hep-ph/0611184#page=4), [Particle Data Group, §85.2.2](https://pdgaws.lbl.gov/2024/reviews/rpp2024-rev-extra-dimensions.pdf#page=3)

Write $x=r/R$ and $q=e^{-x}$. The total KK correction to the potential in units of the first shell is $1/(1-q)$. Differentiating each mode gives a radial-force factor $(1+nx)q^n$. The exact tail contributions in units of their respective first-shell corrections are

$$
\frac{\Delta V_{n\ge2}}{\Delta V_1}=\frac{q}{1-q},
\qquad
\frac{\Delta |F|_{n\ge2}}{\Delta |F|_1}
=\frac{q}{1-q}+\frac{xq}{(1+x)(1-q)^2}.
$$

Both ratios decrease strictly with $x>0$. For the force ratio this follows termwise since the log derivative of $e^{-(n-1)x}(1+nx)/(1+x)$ is $-(n-1)[1-1/((1+nx)(1+x))]$. The table gives the maxima of the pointwise relative tails over $r\ge52$ µm, the nominal experimental separation floor.

| Radius (µm) | Potential tail / first | Radial-force tail / first |
|---:|---:|---:|
| 30 | 21.46% | 37.99% |
| 38.6 | 35.13% | 62.38% |
| 52 | 58.20% | 104.23% |

These are ratios to the first KK shell. The experimental channels are signed harmonic torques of finite patterned masses. A pointwise bound on radial forces does not supply a relative error bound on a projected torque whose leading component can cancel. At a minimum, a full-tower test needs $\tau_j^{\rm KK}=\sum_n \alpha_n \tau_j^{Y}(R/n)$ for each channel and separation, followed by the nuisance-parameter fit. Independent single-template limits cannot supply that joint test.

For two normalized, nonnegative compact-direction mass profiles $p_A(\theta)$ and $p_B(\theta)$, write $f_{i,n}=\int_0^{2\pi}p_i(\theta)e^{in\theta}d\theta$. The mode projection gives $\alpha_n=(8/3)\operatorname{Re}(f_{A,n}\overline{f_{B,n}})$. Identical profiles have $\alpha_n=(8/3)|f_n|^2$. If both share support inside $|\theta-\theta_0|\le w/R\le\pi/2$, then the real part of the recentered $f_1$ is at least $\cos(w/R)$. Therefore $\alpha_1\ge1$ is guaranteed for $w/R\le\arccos\sqrt{3/8}$. A uniform profile on the full circle gives zero massive overlaps. Point sources separated by an angle $\pi$ give $\alpha_1=-8/3$. These controls fix why the radius alone cannot determine exclusion.

## Reproduction and provenance

Run from this folder with Python 3. `python3 reproduce.py` verifies the handoff against the canonical replay. `python3 reproduce.py --case /path/to/case.json` classifies one box using the examples in `design_gate.json`. To regenerate the handoff use `python3 reproduce.py --write`. The design was committed at `15fb51d7c4d2f99f16ff51f37e6e1e620184038b` from the Wave 25 pinned baseline before evaluating the controls. Published observations informed the freeze. Controls are synthetic, and there was no parameter sweep or experiment job. Verification uses `pytest -p no:cacheprovider -W error -v`. This derivation uses ordinary analytic identities with no Lean claims.

Remote spend was \$0. No push, PR, or paper edit.

## Honest Open Limits

The cutoff for the 10% radial-force diagnostic is a chosen precision target. The experiment did not use it as a statistical threshold. The measured force curve would need a full response-level refit or independent validation before it could exclude a genuine multi-mode prediction at a stated confidence. The filter does not scan existing candidates or infer that one is experimentally viable. Link 4 receives a Link 3 intake rule with 0 new prospective conditional-test slots and 0 vacuum-level Gate 5 credit. The earlier eight program slots documented in Erratum 33 remain separate from this retrospective use of a published bound.
