# Wave 59 Track 1. Irreversible horizon-flux dark energy

**Frozen verdict: `CONCEPT_C_PARTIALLY_VIABLE`.** The three geodesic interacting-vacuum profiles satisfy the equilibrium entropy and sampled stability diagnostics and remain competitive with LambdaCDM in all three joint panels. Every C model trails CPL by more than 6 in joint DESY5 and Union3. None improves joint BIC over LambdaCDM. These data leave room for a dark-sector energy exchange while providing limited support for this specified horizon-flux family.

## Covariant effective theory

Take a constant Einstein-Hilbert coefficient, minimally coupled baryons and radiation, and vacuum stress $T_V^{\mu\nu}=-Vg^{\mu\nu}$. An irrotational CDM proper-time potential $T$ with $u_c=-\nabla T$ and $(\nabla T)^2=-1$ supplies a covariant geodesic completion before shell crossing. For example, include $-\lambda[(\nabla T)^2+1]/2-V(T)$ in the dark-sector Lagrangian density, with $\lambda=\rho_c$. The vacuum gradient is parallel to $u_c$ and $Q=-dV/dT>0$ transfers energy to CDM. Reconstruct $V(T)$ from the chosen homogeneous branch. This construction prescribes a clock potential per background and leaves the microscopic origin of the flux, clock validity through caustics, and matching into nonlinear local systems open. A perturbed local replacement $H\mapsto\nabla\cdot u_c/3$ in the homogeneous flux would generally violate the geodesic integrability condition $dQ\wedge dT=0$.

In flat FLRW, $R_A=H^{-1}$, $A_A=4\pi R_A^2$ and the Cai-Kim temperature convention is $T_A=H/(2\pi)$. The dimensionless horizon area rate is $X=\dot A_A/(2H A_A)=1+q$. Write $J=Q/H$ and use primes for $d/d\ln a$ in this section. Then $\rho_c'=-3\rho_c+J$, $V'=-J$ and $H^2=8\pi G(\rho_c+\rho_b+\rho_r+V)/3$. All three models take $J=\beta V\,F(q)$, with

| Model | $F(q)$ | Prescription |
|---|---|---|
| C-I | $X$ | Horizon-area flux, since $G T_A\dot S_A=1+q$ |
| C-II | $X^2$ | Horizon flux proportional to the normalized equilibrium total entropy production |
| C-III | $Xq$ | Sign change at the scale-factor inflection $q=0$ |

On the positive-density branch $X>0$. The C-III joint best fits switch at $z=0.6893,0.6928,0.6930$ for DESY5, PantheonPlus and Union3 and reach the frozen negative coupling boundary $\beta=-0.5$. The present epochs are accelerating. The $\beta=0$ limit is exactly the corresponding LambdaCDM expansion and linear system. No regulator enters the solver. R1 (finite-matrix cutoff), R2 (Gaunt projection), R3 (renormalization scale), and R4 (cavity level) are distinct.

Minimal baryon coupling, constant $G$, and absence of a conformal mediator give the GR local weak-field metric identities $\gamma_{\rm PPN}=\beta_{\rm PPN}=1$ and $\dot G/G=0$ in the minimally coupled Solar-System sector. The dark stress can still source ordinary metric perturbations. This lane establishes the absence of a direct fifth-force coupling in the effective action, with local matching to a realistic Solar-System environment left open.

### Generalized entropy

Use $S_A=A_A/(4G)$ and the effective Gibbs interior $T_m\dot S_m=d(\rho W)/dt+p\dot W$, with $W=4\pi/(3H^3)$ and $\rho,p$ the *total* conserved stress components. For $\tau=T_m/T_A$,

$$
\frac{GH}{2\pi}(\dot S_A+\dot S_m)=X(1+q/\tau).
$$

The equilibrium choice $\tau=1$ gives $X^2\geq0$ pointwise, including the full specified redshift interval. The sampled minima across the joint solutions are in the range 0.2164 to 0.2496. The temperature perturbation F2 at $\tau=0.30$ gives negative minima for each DESY5 C profile. The Gibbs assumption describes effective interior entropy and leaves any multicomponent heat, chemical potential, or nonequilibrium entropy production calculation open. The inequality alone also holds for LambdaCDM in this convention. [Apparent-horizon thermodynamic convention](https://arxiv.org/abs/gr-qc/0610151)

## Linear perturbations and growth

Use the Newtonian potentials $\Phi$ (curvature) and $\Psi$ (lapse) and the velocity convention $U_j=\mathcal H\theta_j/k^2$. In the no-shear radiation-fluid closure $\Psi=\Phi$. The clock fixes $\delta V=V_N U_c$ and $\delta V_{\rm CDM\ rest}=0$. Because $\rho_V+p_V=0$, vacuum has zero momentum and no independent Euler equation. The zero stored for $\theta_{de}$ is the momentum-free representative. The effective dark-sector rest-frame sound speed is zero. The fluid doom denominator proportional to $1+w$ is inapplicable on this constrained sector.

The solver evolves the rest-frame variables $D_c=\delta_c-(\rho_{c,N}/\rho_c)U_c$ and $D_b=\delta_b+3U_b$ along with dust velocities, radiation density and velocity, and the metric. For example $D_{c,N}=-[k/\mathcal H]^2 U_c+3(\Phi_N+U_{c,N})-(J/\rho_c)D_c$ and $U_{c,N}=\Psi-(1+q)U_c$. The Einstein momentum equation supplies $\Phi_N$ and the separately evaluated energy constraint tests closure. The 11 sampled $k$ values span $10^{-4}$ to $0.2\,h\,\mathrm{Mpc}^{-1}$. Radiation-era initial conditions are imposed at $a=10^{-7}$ and the delivered grid spans $10^{-4}\le a\le1$. The approximation treats baryons as dust and radiation as one perfect fluid from initialization. It omits photon-baryon tight coupling and free-streaming shear. [Geodesic interacting vacuum](https://arxiv.org/abs/1301.5315)

Across the nine nonzero-coupling fits, the largest dimensionless Einstein constraint residual is below $7.4\times10^{-9}$, the largest modewise refinement difference is below $3.1\times10^{-8}$, and the maximum present growth-amplitude ratio for each run lies between 0.9305 and 0.9816. Starting a C-III control earlier changes its potential and ISW source by about $1.42\times10^{-5}$ in the adopted modewise norm. These are finite-grid results for the specified initial conditions and closure.

**Instability control.** The separate $w=-0.99$ fluid uses $Q_{de}=\Gamma\rho_c$ with $\Gamma/H_{100}=-0.067$ and $c_s^2=1$. The radiation-era tracking ratio is $Q_{de}/(H\rho_{de})\to 3w+2$, giving doom factor $32.3333$ under $d=-Q_{de}/[3H\rho_{de}(1+w)]$. The VMM leading entropy matrix gives index $194.969067$ and log gain $96.822624$. With the finite-$k$ Einstein-fluid system at $k=10^{-4}\,h\,\mathrm{Mpc}^{-1}$, the entropy-source index is $194.215121$, the entropy-source log gain is $96.558326$, and the metric log gain is $65.914090$. The Einstein residual is $3.13\times10^{-15}$. Flipping the transfer sign in the leading matrix at fixed positive densities changes its log gain to $-0.377830$. That flip is an equation-level counterfactual, since flipping $\Gamma$ on the negative-$\Gamma$ tracking branch invalidates the positive tracker. [Valiviita, Majerotto and Maartens, equations 47-50 and 73](https://arxiv.org/abs/0804.0232)

**RSD.** At late times the dust density and velocity obey $D_N=M-JD/(\rho_c+\rho_b)$ and $M_N=-(1-q)M+3\Omega_m D/2$. RSD uses $f_\mathrm{vel}\sigma_8=\sigma_{8,0}M/D(1)$ because it measures the velocity response. The density-growth quantity $\sigma_{8,0}D_N/D(1)$ is recorded separately. The approximation differs from the full solver at $k=0.1\,h\,\mathrm{Mpc}^{-1}$ by less than $1.51\times10^{-6}$ in absolute growth amplitude at the eight measured redshifts for each vacuum profile and LambdaCDM. CPL uses smooth dark energy in the late subhorizon fit, including its background phantom divide. The comparison omits CPL large-scale crossing closure. $\sigma_{8,0}$ is fitted independently for all models because the distance priors do not constrain the primordial amplitude. The fit neglects inter-tracer and cross-survey covariance except for the released BOSS low/mid marginal block. It uses published marginal growth amplitudes with no survey-window, template, or model-specific Alcock-Paczynski reanalysis. [RSD data and conventions](inputs/rsd.json)

**ISW.** The data products contain $d(\Phi+\Psi)/d\eta$ per Mpc at all 11 modes through $z=2$, using equal early positive $\Phi$ normalization in the deterministic transfer solutions. This is a source-term prediction. A measured ISW likelihood would require primordial weighting, sky projection and tracer or CMB cross-spectra. Figure 1 shows DESY5-based joint growth profiles and the eight 1-sigma marginal errors. Figure 2 shows the DESY5-based ISW source at $k=0.005\,h\,\mathrm{Mpc}^{-1}$ with no uncertainty band, since it compares deterministic best fits. [Growth curves and data](figures/growth.pdf) [ISW source](figures/isw.pdf)

## Likelihood and scope

Background fits use the original Wave 58 archive's 13 correlated DESI DR2 BAO measurements, combined separately with the 1829 DESY5, 1590 PantheonPlus and 22 compressed Union3 SN measurements and their archived covariance. All fits profile out one additive magnitude per panel. Geometry uses $D_M$, $D_H$, and $D_V$ divided by the drag ruler. The background-only ruler is free, $\omega_b=0.02223$, and $H_0$ and $r_d$ are nearly degenerate. The fitting code compares candidate Hubble endpoints with the unconstrained solution within the frozen model ranges. Numbers are the deterministic bounded profile estimates. [DESI DR2](https://arxiv.org/abs/2503.14738)

Joint fits add the Wave 58 correlated $\theta_*,\omega_b,\omega_{bc}$ compression and eight RSD amplitudes. Sound horizons use that lane's Hu-Sugiyama and rescaled Eisenstein-Hu epochs, neutrino bookkeeping, and the early limiting comoving matter coefficient for the compression. The CPL archive is retained byte-for-byte for provenance and benchmark context. The CPL rows are refit with the same numerical objective as the C models. The cosmology dependence of these distance priors beyond their calibration family remains unvalidated. AIC and BIC use the number of fitted parameters including the profiled SN magnitude and the number of data entries, including the compressed entries in joint fits. BIC comparisons are heuristic given correlated, compressed data and active parameter boundaries. [Input hashes](inputs/sha256.json) [Objective records](results/likelihood.json)

F0 recovered the nested LambdaCDM solution. F1 exercised the instability and sign counterfactual. F2 violated the entropy bound with a cold interior. F3 dropped the three eBOSS growth points and refit DESY5. The closest C model remained 11.627 in $\chi^2$ behind CPL. F4 checked sensitivity to an earlier perturbation start. [Counterfactual records](results/counterfactuals.json)

## Verification and replay

The Pure-Init Lean 4.36.0 file proves 28 algebraic certificates in integer or natural-number encodings, including sign bounds for positive magnitudes, volume/area ordering, energy bookkeeping, PPN coupling identities and information-criterion penalties. The certificates cover those algebraic steps. The continuum thermodynamics and differential equations are supported by derivation and numerical checks. The verifier kernel-checks all 28 declarations without warnings or dependencies, checks explicit counterexamples to negated universal statements, and requires the corresponding 28 live statement mutations to fail. Five GigaLean signature pins matched by HTTPS GET with zero writes. Live repository heads had advanced from the historical pins while the verified declaration signatures matched. [Lean verification](results/lean.json) [Read-only pin evidence](results/pins.json)

Use the lane root on the Git branch or its single-commit squash. With the pinned Python stack, Lean and Poppler installed, run:

```sh
. ./compute_env.sh
python3 reproduce.py --check
PYTHONDONTWRITEBYTECODE=1 pytest -q -W error -p no:cacheprovider
```

The scientific replay is offline. It checks exact committed bytes for all six frozen paths, owned commit topology, input hashes, byte-identical numerical and SVG regeneration, formal verification, and existing PDF/PNG font and resolution attributes. The separate live verification entry point is `python3 live_pins.py`. PDF and PNG regeneration uses the platform CoreGraphics and CoreText renderer plus Poppler. Both 300-dpi export images were visually reviewed. Run `sh verify_clone.sh` to exercise the local two-commit branch and the separately cloned simulated squash with unrelated changes on both sides.

## Score tables

Delta triples are model minus reference, in the order $\chi^2$, AIC, BIC. Lower values favor the model. The archive retains full numeric precision.

| Sample | Fit | Model | $\chi^2$ | AIC | BIC | Delta vs LambdaCDM | Delta vs CPL | RSD $\chi^2$ |
|---|---|---|---:|---:|---:|---|---|---:|
| DESY5 | background | LCDM | 1659.01466 | 1667.01466 | 1689.08909 | +0.00000 / +0.00000 / +0.00000 | +13.56710 / +9.56710 / -1.47012 |  |
| DESY5 | background | CPL | 1645.44756 | 1657.44756 | 1690.55921 | -13.56710 / -9.56710 / +1.47012 | +0.00000 / +0.00000 / +0.00000 |  |
| DESY5 | background | C-I | 1649.00741 | 1659.00741 | 1686.60044 | -10.00725 / -8.00725 / -2.48865 | +3.55984 / +1.55984 / -3.95877 |  |
| DESY5 | background | C-II | 1650.00153 | 1660.00153 | 1687.59457 | -9.01313 / -7.01313 / -1.49452 | +4.55396 / +2.55396 / -2.96464 |  |
| DESY5 | background | C-III | 1656.99324 | 1666.99324 | 1694.58628 | -2.02142 / -0.02142 / +5.49719 | +11.54568 / +9.54568 / +4.02707 |  |
| DESY5 | joint | LCDM | 1667.02772 | 1677.02772 | 1704.65052 | +0.00000 / +0.00000 / +0.00000 | +15.59595 / +11.59595 / +0.54683 | 6.12076 |
| DESY5 | joint | CPL | 1651.43177 | 1665.43177 | 1704.10370 | -15.59595 / -11.59595 / -0.54683 | +0.00000 / +0.00000 / +0.00000 | 5.94518 |
| DESY5 | joint | C-I | 1663.37500 | 1675.37500 | 1708.52237 | -3.65271 / -1.65271 / +3.87185 | +11.94323 / +9.94323 / +4.41867 | 6.16793 |
| DESY5 | joint | C-II | 1664.59815 | 1676.59815 | 1709.74552 | -2.42957 / -0.42957 / +5.09499 | +13.16638 / +11.16638 / +5.64182 | 6.17546 |
| DESY5 | joint | C-III | 1665.40326 | 1677.40326 | 1710.55062 | -1.62446 / +0.37554 / +5.90010 | +13.97149 / +11.97149 / +6.44693 | 6.01758 |
| PantheonPlus | background | LCDM | 1416.17146 | 1424.17146 | 1445.68998 | +0.00000 / +0.00000 / +0.00000 | +4.89712 / +0.89712 / -9.86214 |  |
| PantheonPlus | background | CPL | 1411.27433 | 1423.27433 | 1455.55213 | -4.89712 / -0.89712 / +9.86214 | +0.00000 / +0.00000 / +0.00000 |  |
| PantheonPlus | background | C-I | 1411.76899 | 1421.76899 | 1448.66716 | -4.40246 / -2.40246 / +2.97717 | +0.49466 / -1.50534 / -6.88497 |  |
| PantheonPlus | background | C-II | 1412.12116 | 1422.12116 | 1449.01932 | -4.05030 / -2.05030 / +3.32933 | +0.84682 / -1.15318 / -6.53281 |  |
| PantheonPlus | background | C-III | 1414.99431 | 1424.99431 | 1451.89247 | -1.17715 / +0.82285 / +6.20248 | +3.71997 / +1.71997 / -3.65966 |  |
| PantheonPlus | joint | LCDM | 1423.44031 | 1433.44031 | 1460.37267 | +0.00000 / +0.00000 / +0.00000 | +5.80704 / +1.80704 / -8.96590 | 6.08904 |
| PantheonPlus | joint | CPL | 1417.63328 | 1431.63328 | 1469.33857 | -5.80704 / -1.80704 / +8.96590 | +0.00000 / +0.00000 / +0.00000 | 5.97879 |
| PantheonPlus | joint | C-I | 1422.71885 | 1434.71885 | 1467.03768 | -0.72146 / +1.27854 / +6.66501 | +5.08557 / +3.08557 / -2.30090 | 6.10583 |
| PantheonPlus | joint | C-II | 1423.09267 | 1435.09267 | 1467.41150 | -0.34764 / +1.65236 / +7.03883 | +5.45940 / +3.45940 / -1.92708 | 6.10705 |
| PantheonPlus | joint | C-III | 1421.86491 | 1433.86491 | 1466.18374 | -1.57540 / +0.42460 / +5.81107 | +4.23163 / +2.23163 / -3.15484 | 5.98926 |
| Union3 | background | LCDM | 38.84372 | 46.84372 | 53.06511 | +0.00000 / +0.00000 / +0.00000 | +10.06369 / +6.06369 / +2.95300 |  |
| Union3 | background | CPL | 28.78002 | 40.78002 | 50.11211 | -10.06369 / -6.06369 / -2.95300 | +0.00000 / +0.00000 / +0.00000 |  |
| Union3 | background | C-I | 32.96095 | 42.96095 | 50.73769 | -5.88276 / -3.88276 / -2.32741 | +4.18093 / +2.18093 / +0.62558 |  |
| Union3 | background | C-II | 33.79281 | 43.79281 | 51.56955 | -5.05090 / -3.05090 / -1.49556 | +5.01279 / +3.01279 / +1.45744 |  |
| Union3 | background | C-III | 37.70465 | 47.70465 | 55.48139 | -1.13907 / +0.86093 / +2.41628 | +8.92463 / +6.92463 / +5.36928 |  |
| Union3 | joint | LCDM | 46.09063 | 56.09063 | 65.23383 | +0.00000 / +0.00000 / +0.00000 | +11.27463 / +7.27463 / +3.61735 | 6.08598 |
| Union3 | joint | CPL | 34.81599 | 48.81599 | 61.61648 | -11.27463 / -7.27463 / -3.61735 | +0.00000 / +0.00000 / +0.00000 | 5.92915 |
| Union3 | joint | C-I | 45.42371 | 57.42371 | 68.39556 | -0.66692 / +1.33308 / +3.16172 | +10.60772 / +8.60772 / +6.77907 | 6.11169 |
| Union3 | joint | C-II | 45.82418 | 57.82418 | 68.79603 | -0.26644 / +1.73356 / +3.56220 | +11.00819 / +9.00819 / +7.17955 | 6.10693 |
| Union3 | joint | C-III | 44.54932 | 56.54932 | 67.52117 | -1.54130 / +0.45870 / +2.28734 | +9.73333 / +7.73333 / +5.90469 | 5.98741 |

## Joint ISW source at $z=0$, $k=0.005\,h\,\mathrm{Mpc}^{-1}$

| Sample | LambdaCDM source per Mpc | C-I / LambdaCDM | C-II / LambdaCDM | C-III / LambdaCDM |
|---|---:|---:|---:|---:|
| DESY5 | -0.0001417162 | 0.923706 | 0.951111 | 0.957443 |
| PantheonPlus | -0.0001421269 | 0.964131 | 0.980627 | 0.956908 |
| Union3 | -0.0001421669 | 0.959488 | 0.980695 | 0.956785 |
