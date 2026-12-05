# Wave 25 thermal axiverse inverse filter

**VERIFIED_PASS for the class-level screen. Gate 5 stays OPEN.** At an ideal Standard Model entropy plateau of 106.75, one fully thermalized real scalar contributes `0.026772117683–0.026772117684` to ΔN_eff. Six such scalars give 0.160633 and seven give 0.187405. Seven are in tension with the ACT DR6 P-ACT-LB 95% positive-excess limit of 0.17 in the undiluted class. Twofold pre-neutrino visible entropy dilution changes the seven-scalar prediction to 0.074372. [ACT DR6, Eq. (32)](https://www.alphaxiv.org/pdf/2503.14454?page=29)

| Severity | Verdict | Result |
| --- | --- | --- |
| VERIFIED_PASS | Thermal count and entropy corridor | Three exact integer comparisons in pure Init Lean 4.36.0. |
| VERIFIED_PASS | Link 3 handoff | All three decision labels reached in nine synthetic controls. |
| MAJOR | Entropy and source dependence | Seven-scalar classifications reverse under a factor-two entropy increase. A nonthermal population requires a separate phase-space calculation. |
| OPEN | Derived Link 4 falsifier | Zero actual vacuum predictions. Each forecast row is a single-hypothesis sensitivity calculation. |

## Derivation and scope

Consider free-streaming, stable, ultrarelativistic, canonically normalized real bosons with zero chemical potential, equilibrated with the visible bath before instantaneous freeze-out and collisionless thereafter. For group i, let g_i be the entropy degrees of freedom of the bath whose temperature sets the decoupled distribution. Let D_i be the ratio of comoving entropy in that consistently traced bath immediately before neutrino decoupling to its value at group i decoupling. The implementation covers D_i ≥ 1 and g_i ≥ 10.75. If other species leave the bath at different epochs, the entropy ledger must account for their entropy at each exit and verify the net D_i convention. The two-epoch control uses stipulated effective bounds. It supplies no self-consistent multi-sector trajectory.

The decoupled scalar temperature redshifts inversely with the scale factor. Applying S_vis ∝ g_s (aT)^3 between decoupling and neutrino decoupling gives T_i/T_ν = (10.75/(g_i D_i))^(1/3). At late times the convention is T_ν = (4/11)^(1/3) T_γ. The scalar-to-one-neutrino energy density ratio gives

$$
\Delta N_{\rm eff} = \sum_i \frac{4n_i}{7}
       \left(\frac{10.75}{g_i D_i}\right)^{4/3} + R.
$$

The nonnegative R covers any extra free-streaming radiation still allowed by the same likelihood model. Standard neutrino reheating enters the ACT baseline through N_eff,SM = 3.044. The 10.75 and 106.75 inputs are idealized thermal degree counts used in the analytic approximation. Finite-temperature and gradual decoupling errors require a separate bound before the numerical margins can be applied to a realistic history. [ACT DR6, Fig. 20 and text](https://www.alphaxiv.org/pdf/2503.14454?page=29), [Badziak and Laletin, p. 2](https://www.alphaxiv.org/pdf/2410.18186?page=2)

For a common gD, zero remainder and threshold Δ_lim, the interior of the allowed side of the class corridor is

$$
 gD > 10.75\left(\frac{4n}{7\Delta_{\rm lim}}\right)^{3/4}.
$$

For heterogeneous groups take the largest allowed g_i and D_i to construct the lower bound on their sum. Take the smallest allowed g_i and D_i for the upper bound and add a bound on R. This makes a conservative enclosure even when the endpoint extrema cannot occur together. The implementation cubes the positive expression and uses integer comparisons to enclose each contribution on a 10⁻¹² grid. The three Lean statements certify the cross-multiplied inequalities for six and seven undiluted plateau scalars and seven with D = 2. The physics assumptions and the general software are outside those statements.

## Observed and forecast corridors

P-ACT-LB combines Planck and ACT with CMB lensing and DESI Year-1 BAO. Equation (32) is the published upper limit from the positive-excess fit. The same analysis reports 0.14 from P-ACT and 0.36 from Planck-LB. Under the same ideal plateau assumptions these cross at six and fourteen scalars, respectively, illustrating dataset dependence. The frozen implementation uses only the P-ACT-LB 0.17 value. [ACT DR6, Eq. (32)](https://www.alphaxiv.org/pdf/2503.14454?page=29)

| Forecast scenario | σ(N_eff) | First plateau count above median one-sided 95% threshold | First above median 5σ threshold | First with at least 95% power at 5σ |
| --- | ---: | ---: | ---: | ---: |
| Simons Observatory + Planck nominal | 0.07 | 5 | 14 | 18 |
| Simons Observatory + Planck goal | 0.05 | 4 | 10 | 13 |
| Original CMB-S4 design, historical | 0.03 | 2 | 6 | 8 |

For a Gaussian estimate X with statistical standard deviation σ, reject a fixed positive model prediction Δ at one-sided significance z if X < Δ − zσ. Under the zero-excess reference distribution the power is Φ(Δ/σ − z). The frozen thresholds for the three columns are 1.644854σ, 5σ and 6.644854σ. A 95% chance of 5σ rejection needs Δ > 0.19934562 even in the historical σ = 0.03 scenario. That threshold lies above the observed 0.17 screen ceiling, so no prediction wholly within that ceiling can meet this power criterion at any of the listed design precisions. Even in the most favorable listed scenario the Gaussian power has a supremum of about 75% for predictions under 0.17. These are separate forecasts without any combination across datasets, search trials or correlated model predictions. [Simons Observatory, Table 9](https://www.alphaxiv.org/pdf/1808.07445?page=47), [CMB-S4 design, p. 41](https://www.alphaxiv.org/pdf/1907.04473?page=41), [CMB-S4 project status](https://cmb-s4.org/)

LiteBIRD's reformed mission targets primordial polarization and r. This handoff leaves its ΔN_eff threshold open pending a verified, relevant joint high-resolution likelihood or forecast. [LiteBIRD reformed mission overview](https://www.alphaxiv.org/pdf/2607.25285?page=4)

## Link 3 Day-0 handoff

Supply the underlying candidate's evidence for thermalization, late free streaming and ultrarelativistic masses through the epochs relevant to the likelihood. Derive the canonically normalized axion kinetic, mass and interaction matrices, the reheating history, the coupled-bath entropy bounds, and upper bounds on any remainder. The JSON counts distinguish independently populated real degrees of freedom. Where one interaction direction spans the populated subspace, counting the many fields appearing in its coupling vector can dramatically overstate the contributing count. More general masses, mixing and collision operators can change the population analysis. [Dessert, Kumar and Ruderman, pp. 4–5](https://www.alphaxiv.org/pdf/2511.09631?page=5)

For a single dimension-five channel with Γ = κ(T) T³/(f_a/|C|)² in a radiation-dominated era, Γ/H = κ(T) M̄_Pl T / [(f_a/|C|)² sqrt(π²g_ρ(T)/90)]. Thus the Γ/H = 1 locus depends on the physical coupling f_a/|C|, the temperature, the rate coefficient and the expansion rate. For a gluon-coupled QCD benchmark the literature estimates T_d ∼ 10¹¹ GeV (f_a/10¹² GeV)² for its specified coupling and history. A crossing alone gives no lower bound on occupation near the reheating boundary. Rate evolution over the available temperature interval or a solved phase-space distribution is needed for a thermal witness. The inverse corridor applies at Day 0 only after that witness. [Dessert, Kumar and Ruderman, p. 4](https://www.alphaxiv.org/pdf/2511.09631?page=4), [Badziak and Laletin, pp. 2–5](https://www.alphaxiv.org/pdf/2410.18186?page=5)

Copy one object from `synthetic_candidates.json` to a separate file as an input template. The provenance fields are self-attestations and require scientific review. Use a null remainder when its upper bound is unknown.

~~~sh
python3 reproduce.py --candidate candidate.json
python3 reproduce.py --check
PYTHONDONTWRITEBYTECODE=1 ELAN_OFFLINE=1 pytest -p no:cacheprovider -W error -v
~~~

`TENSION_95` flags the scoped history for review when its lower bound exceeds 0.17. `WITHIN_95_SCREEN` means the full upper bound is below 0.17. `OPEN` preserves candidates with missing scope evidence or an inconclusive interval. The lower bound can exceed 0.17 even when R has no upper bound. The finite upper bound requires evidence covering R. The machine summary is `handoff.json`. Reported C4 tier A and tier B status for compact vacua is unassessed here.

## Honest Open Limits

There are zero vacuum applications. A topology-only census, an unknown reheat temperature, late entropy transfer, massive relics and new radiation interactions can invalidate the reduction to these input intervals or the choice of likelihood. Controlled moduli or inflaton decay into axions can be an important nonthermal channel and would need an independent calculation of branching fractions and distributions. This work advances Link 3 triage and the Link 4 observable map while leaving Gate 5 open. It adds zero frozen model-derived falsifier tests to the program tally and makes no program-wide significance claim. Forecasts assume a fixed model shift and a common Gaussian error. The published ACT 95% limit belongs to its specific positive-excess fit.
