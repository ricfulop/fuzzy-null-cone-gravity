# Wave 23G · Leading-order type IIB LVS reopen screen

**REOPEN-POSSIBLE.** Appendix A of 1206.5237 gives a stretch pass at 2.1888 on its resolved dP0, with the proposed three-family quiver unresolved in the compact embedding. The Kreuzer–Skarke count gives 112 Hodge pairs and 429 polytopes at the raw cutoff. The published (11,491) example has a low-O-plane-charge reflection for which the printed inputs imply $\widehat\chi\le-784$. Its diagonal divisor, non-perturbative sector and chiral stack still need a same-phase check.

**Core Link 3, C1 stays OPEN.** The screen gives two leads. It establishes no all-moduli positive Hessian. The separate Model I route decision remains with the user at Gate ii. C2 beyond family multiplicity and C4 tiers A and B remain OPEN. Zero conditional falsifier tests were charged.

| Task | Result |
|---|---|
| 0 · Design | PASS. Pre-result commit freezes the screening scope, criteria and stop rule. Model I gives 0.274629 and 0.393371, symmetric cutoff 1100.55894. Enlarging to $\widehat\chi=-2000$ gives 2.97834. |
| 1 · Formula | PASS for the specified diagonal LVS potential. The weighted sum is fixed at leading order. Finite $a\tau$ increases the symmetric size by $g_s/(3a)$ at first order. |
| 2a · Existing models | One eligible leading stretch pass, eleven eligible fails across named rows, zero joint T1/T3 passes. |
| 2b · Database | PASS for an unbuilt lead. 112 distinct pairs and 429 polytopes at the raw filter. |
| 2c · Flux budget | OPEN. The low-charge reflection has at most 24 covering units with local D7 cancellation. The large-tadpole reflection has $\widehat\chi=0$. |
| 3 · Recommendation | REOPEN-POSSIBLE for the specified leading diagonal LVS diagnostic and this screened corpus. |

## Derivation

**VERIFIED_PASS F1.** Let $J=t_bD_b+\sum_i t_i S_i$ in a diagonal small-divisor basis with $t_i<0$, $\kappa_i=S_i^3>0$, $\tau_i=\kappa_i t_i^2/2$ and $\mathcal V=\mathcal V_{\rm bulk}-\sum_i d_i\tau_i^{3/2}$. The cubic gives $d_i=\sqrt{2/\kappa_i}/3$. A diagonal dP$_n$ has $\kappa_i=9-n$ by adjunction. A fibred bulk also permits this calculation if the small-hole term stays diagonal and decoupled to this order.

Use $\xi=-\widehat\chi\,\zeta(3)/[2(2\pi)^3]>0$, with $\chi=2(h^{1,1}-h^{2,1})$ and $\widehat\chi=\chi+2\int_X D_{\rm O7}^{3}$. The cubes add for disjoint smooth O7 components. The extension of the source's orientifold correction to arbitrary D7 stacks is conditional. [Cicoli et al., Eq. (5.47) and n. 29](https://www.alphaxiv.org/pdf/2106.11964v2), [Junghans, Eq. (2.4)](https://www.alphaxiv.org/pdf/2609.35985v1).

At the small-axion minima, expand $K=-2\log(\mathcal V+\xi/(2g_s^{3/2}))$ and use $K^{i\bar i}\simeq8\mathcal V\sqrt{\tau_i}/(3d_i)$ from $K_{i\bar i}\simeq3d_i/(8\mathcal V\sqrt{\tau_i})$. The cross term uses the tree no-scale identity $K^{i\bar j} K_{\bar j}=-2\tau_i$. Drop a common positive factor from the frozen dilaton and complex structure. The resulting potential from $W=W_0+\sum_i A_i e^{-a_iT_i}$ is

$$
U=\sum_i\left[\frac{8a_i^2|A_i|^2\sqrt{\tau_i}\,e^{-2a_i\tau_i}}{3d_i\mathcal V}
-\frac{4a_i|A_i W_0|\tau_i e^{-a_i\tau_i}}{\mathcal V^2}\right]
+\frac{3\xi|W_0|^2}{4g_s^{3/2}\mathcal V^3}.
$$

Set $x_i=a_i\tau_i$, $y_i=a_i|A_i|\mathcal V e^{-x_i}/|W_0|$ and $\zeta_{\rm LVS}=\xi/g_s^{3/2}$. From the $\tau_i$ derivatives at independent fixed $\mathcal V$,

$$y_i=3d_i\sqrt{\tau_i}\frac{x_i-1}{4x_i-1}.$$

The $\mathcal V$ derivative gives

$$
\frac94\zeta_{\rm LVS}=\sum_i[-8y_i^2\sqrt{\tau_i}/(3d_i)+8y_i\tau_i],
\qquad
\zeta_{\rm LVS}=32\sum_i d_i\tau_i^{3/2}\frac{x_i(x_i-1)}{(4x_i-1)^2}.
$$

With $u_i=g_s\tau_i=\tau_{{\rm str},i}$, the large-$x_i$ expansion is $\xi=2\sum_i d_i u_i^{3/2}[1-g_s/(2a_i u_i)+O((g_s/(a_i u_i))^2)]$. At fixed ratios $A_i/A_j$ without exponential dependence on $1/g_s$, the logarithm of the $y_i$ equation gives common leading $a_i u_i^{(0)}=L=[\xi/(2\sum_i d_i a_i^{-3/2})]^{2/3}$. For $u_i=u_i^{(0)}+g_s\delta_i$, the first corrections obey

$$
\sum_i d_i\sqrt{u_i^{(0)}}\left(\delta_i-\frac{1}{3a_i}\right)=0,\qquad
a_i\delta_i-a_j\delta_j=\log\frac{a_i |A_i|d_j\sqrt{u_j^{(0)}}}{a_j |A_j|d_i\sqrt{u_i^{(0)}}}.
$$

For identical cycles and terms, each $u_i=(\xi/(2Nd))^{2/3}+g_s/(3a)+O((g_s/a)^2/u_i^{(0)})$. The $N^{-2/3}$ penalty agrees with (5.43), where $N$ denotes the total number of Kähler moduli and the authors use $N-2$ stabilized holes. An asymmetric branch still obeys the leading sum. Every Model I hole has $u_i<0.436$ at corrected $\chi$ even if the other consumes none of the sum. [Cicoli et al., Eqs. (5.23), (5.36), (5.43)](https://www.alphaxiv.org/pdf/2106.11964v2), [Gao et al., Eqs. (2.3)–(2.4)](https://www.alphaxiv.org/pdf/2202.04087v4).

For $N$ identical holes,

$$
\xi_{\min}=\frac{8N}{3\sqrt{9-n}},\qquad
|\widehat\chi|_{\min}=\frac{16(2\pi)^3 N}{3\,\zeta(3)\sqrt{9-n}} .
$$

For unequal geometry the necessary all-cycles bound is $\xi\ge2\cdot2^{3/2}\sum_i d_i$. Equality needs every $u_i=2$ and may be inaccessible with unequal exponents. A single dP0 needs 366.85 and a single dP8 needs 1100.56. The 550 cutoff in the brief is rounded from 550.28 for a single dP5. When present, an anticanonical degree-one curve on a diagonal divisor has area $\sqrt{2u_i/\kappa_i}$, so $u_i\ge2$ represents unit area for such a curve at $\kappa_i=4$. Its geometric interpretation differs for other surfaces.

**VERIFIED_PASS F2.** For primitive supersymmetric flux with the charge convention of X23E,

$$
\frac{g_s S_{\rm E3}}{2\pi}=u_i-\frac{\chi(S_i)}{24}
-\frac12\int_{S_i}\mathcal F\wedge\mathcal F,\qquad \chi(S_i)=n_i+3 .
$$

Curvature exceeds the tree term for $0<u_i<\chi(S_i)/24$. For identical holes it crosses at $|\widehat\chi|=|\widehat\chi|_{\min}[\chi(S)/48]^{3/2}$. Model I crosses at 74.88355 ($\xi=0.181444$). Its corrected value 0.274629 is below $1/3$ and its bare value 0.393371 is above. A flux root with square $-2$ adds one to the scaled action, suppressing the term by $e^{-2\pi/g_s}$ while potentially removing zero modes. At fixed dilaton the same shift in both E3 actions rescales both prefactors. The leading geometric size stays fixed. Unequal shifts can change how the leading sum is shared, while the necessary all-cycles bound survives. A cancellation of the full signed instanton sum would change the set of active terms. [Junghans, §6 and Eq. (6.5)](https://www.alphaxiv.org/pdf/2609.35985v1) and X23E, pinned report §Task 1.

## Published models

**MAJOR F3.** In Appendix A of 1206.5237 the E3 is on $D_Z\simeq\mathbb P^2$. Its cubic is 9 and the O7 class $(\widehat\Gamma_1-\widehat\Gamma_4)/3$ has cube $(9-9)/27=0$. Thus $\widehat\chi=-420$ and $u_Z=2.1888$. The two dP8 divisors collapse and are exchanged. The local Wijnholt–Verlinde spectrum appears in Fig. 6. Section 5 says realizing that model globally needs five nontrivial two-cycles for lifting additional vectors and $h^{1,1}\ge9$. Appendix A has $h^{1,1}=4$ and proposes a brane configuration that could yield the local quiver. A fixed three-family compact realization is OPEN. The spectrum with its compact cycle map, instanton zero modes beyond the chiral index and the all-moduli Hessian would each need a separate calculation. [Cicoli et al., §5 and App. A, Eqs. (91)–(102)](https://www.alphaxiv.org/pdf/1206.5237v1).

| Model | $\chi,\widehat\chi$ | Resolved LVS holes | Corrected $u$ | T1 / T2 / T3 |
|---|---:|---|---:|---|
| 2106.11964 Model I | −96, −56 | 2 dP5 | 0.2746 | FAIL / FAIL / PASS |
| 2106.11964 Model II | — | Local visible dP5 | — | OPEN / OPEN / OPEN |
| 1312.0014 main | −132, −132 | dP6 | 0.7015 | FAIL / PASS / OPEN |
| 1206.5237 main and 1304.0022 | −216, −144 | dP0 | 1.0722 | FAIL / PASS / PASS |
| 1206.5237 App. A | −420, −420 | dP0 | 2.1888 | PASS / PASS / OPEN |
| 1706.06128 | −420, −24 | 2 dP8 | 0.0983 | FAIL / FAIL / PASS |
| 1110.3333 §§4–5 | −204, −28 | dP7 | 0.2180 | FAIL / FAIL / FAIL |
| 1709.01518 main | −188, −28 | dP7 | 0.2180 | FAIL / FAIL / FAIL |
| 1709.01518 App. A | −204, −192 | dP7 | 0.7867 | FAIL / PASS / OPEN |
| 2412.08723 SO/Sp and Whitney | −212, −192 | dP7 | 0.7867 | FAIL / PASS / OPEN |

The JSON has bare values and input locators. Model II's local orientifold and Higgsing are explicit. The compact CY/orientifold and stabilization of §§4–5 are for Model I. The dP6 parent spectrum in (3.19) is explicit. The realistic Pati–Salam version cited there needs flavour D7s, which the published compact example omits. The 1110.3333 examples use condensates, so T2 compares curvature with the tree size of their support. For the 1709.01518 main geometry, substituting the integral flux ansatz into (3.17) and (3.22)–(3.24) makes each listed net chirality even. Its appendix uses a different index formula. T3 measures visible chiral family count, with light exotics and hypercharge issues outside its remit. [Cicoli et al., §3.5 and App. A.5](https://www.alphaxiv.org/pdf/1709.01518v3).

**MINOR F4.** The 2202.04087 anti-D3 control has $\chi=-260$ and total O7 cube $9+9$, giving $u=1.4395$ with no three-family sector. The cited 1208.3208 large-tadpole model uses Kähler uplift. Its total O7 cube pulls back $2\int_B(9H+2S)^3=252$. A formal single-hole LVS comparison at $\widehat\chi=-36$ gives $u=0.4255$. The 2609.35985 catalogue is screened at the level of its 11 printed CY intersection forms, 23 grouped viable fixed-divisor rows and 10 named configurations. The larger set of 605 brane/flux choices depends on this same topology calculation. The screened topology rows have $u\le0.9631$ and lack a three-family visible model. Section 6 of 2609.35985 uses chiral models from 2106.11964 and 1706.06128. [Gao et al., §4.2](https://www.alphaxiv.org/pdf/2202.04087v4), [Louis et al., §3.1](https://www.alphaxiv.org/pdf/1208.3208v2), [Junghans, §§5–6 and App. B](https://www.alphaxiv.org/pdf/2609.35985v1).

**OPEN F5.** Relevant geometry, local-brane and non-standard-potential comparators remain in the inventory. KKLT sizes require fluxed $D_TW=0$ data. The LVS Euler bound cannot grade them. In 0811.4599, first-geometry scenario I fails the source's large-volume cone discriminant. The corrected Euler for scenario II and a fixed three-family spectrum remain open here, as do other early Swiss-cheese variants. [Collinucci et al., §§5–6 and App. B](https://www.alphaxiv.org/pdf/0811.4599v3), [Braun et al., §6](https://www.alphaxiv.org/pdf/1509.06918v1), [McAllister et al., §5](https://www.alphaxiv.org/pdf/2406.13751v2).

## Hodge count and orientifold feasibility

**VERIFIED_PASS F6.** Filtered the official 30,108 distinct pairs at $h^{2,1}-h^{1,1}\ge275$, $h^{1,1}\ge2$, checking the Euler relation on every line. The result is 112 pairs with $7\le h^{1,1}\le31$. Queried the official service by pair and counted the returned Hodge headers, checking against the service totals. The sum is 429 reflexive polytopes. One pair can have many polytopes, each with potentially several triangulations. 111 pairs clear the integer raw cutoff of 551 for one dP5. Zero clear the raw cutoff of 1101 for the symmetric pair. Raw $\chi$ spans −960 to −550. A negative O7 cube can strengthen $|\widehat\chi|$, so these cuts do not exhaust possible corrected-Euler hits. [Kreuzer–Skarke data](https://hep.itp.tuwien.ac.at/~kreuzer/CY/CYcy.html).

**MAJOR F7.** For $(11,491)$, §5 of 2204.13115 gives a single-coordinate reflection at the low end of the printed charge range, $|Q_{\rm Op}|=8$ in covering units. Here $|Q_{\rm Op}|=\chi(O7)/6+N_{\rm O3}/2$, so $\chi(O7)\le48$. The O7 components in this reflection class are coordinate divisors of the described threefold. Their total $c_2(X)\cdot D$ is at least −40, since ten coordinates give −4 and all others are nonnegative. Adjunction gives $\sum D_i^3\le88$ and $\widehat\chi\le-960+176=-784$. That clears the single-dP5 and the single-dP1 thresholds if an appropriate invariant diagonal divisor is supplied. The Hodge rank leaves plausible room for a visible sector. The low-charge reflection identity, diagonal divisor and viable chiral stack have yet to be exhibited together. The reviewed literature supplies no joint witness in the 112 pairs. The cheapest follow-up is to recover the low-charge phase ID from published data, test the rank-one intersection criterion for diagonality and check an E3/D7 charge assignment on that phase. The arithmetic triage should take under one local core-hour once the phase data are available. [Crinò et al., §5, Eqs. (5.1)–(5.6)](https://www.alphaxiv.org/pdf/2204.13115v1).

**OPEN F8.** The raw CY statistic $|\chi_{\rm CY3}|/24$ runs from 22.92 to 40, a proxy. The F-theory tadpole uses $\chi(Y_4)/24$ and the orientifold flux budget uses actual O3/O7 and D7 charges, less expenses for mobile branes and gauge flux. If D7s cancel locally, the low-charge reflection has gross covering charge $8+2\chi(O7)/6\le24$ before these expenses. The different high-tadpole reflection on the same Hodge pair has O7 cube $440+5(4+4)=480$, hence $\widehat\chi=0$. Its gross charge 6664 involves a Whitney brane and cannot be transferred to the low-charge reflection. X23E A02's benchmark efficiency $7/(29\cdot112)$ would yield $r_1\le0.05172$ at 24 covering units, compared with $0.08621$ at 40. Its Model I illustrative target $r_1=0.475507$ would need about 221 covering units at that efficiency. Both numbers depend on the flux system. The low-charge lead's nonlocal D7 budget remains open. [Gao et al., Eq. (4.1)](https://www.alphaxiv.org/pdf/2202.04087v4), [Crinò et al., Eqs. (5.6)–(5.12)](https://www.alphaxiv.org/pdf/2204.13115v1).

## Reproduction and exact scope

The cubic contractions and Hodge filters use integer or rational arithmetic. Lean checks the cross-products given the certified constants for $\pi$ and $\zeta(3)$, using $u^3=9\kappa|\widehat\chi|^2\zeta(3)^2/[32N^2(2\pi)^6]$. The independent Python test bounds $\pi$ using Machin's identity and alternating series, and $\zeta(3)$ by partial sums and an integral tail. Decimal volumes are numerical evaluations. Lean covers the one-cycle threshold brackets for dP0 through dP8, the symmetric dP5 bracket, the synthetic pass and each definite equal-cycle T1/T2 boundary on transcribed inputs. It does not verify the potential, geometry or spectra.

Run python3 -I reproduce.py --fetch-hodge with PYTHONDONTWRITEBYTECODE=1 and run pytest -p no:cacheprovider -W error -v. The optional --fetch-cgi mode verifies all per-pair counts against the live service. The --check-cgi mode verifies original service response hashes before recounting. A fresh response can carry a different runtime footer and hash. The multiplicity summary retains the original hashes for provenance and omits response bodies and vertex matrices. The source pins are X23E cec88ec39da88c5ceea772ff9eba4df6d77b259a and 23E 69abfc49f7ba804c6ef7c3dbcf6ee5e40d7adde4. Their reports and serialized data were used.

## Honest Open Limits

**OPEN F9.** The result depends on the diagonal LVS large-volume potential, the stated orientifold correction and the frozen geometric stretch diagnostic. Literature coverage is bounded by the named corpus and its direct leads. Some early chiral models lack a recomputed corrected Euler number in this inventory. The 112 Hodge pairs are the denominator of a raw proxy screen, with one literature-conditioned corrected-Euler lead. Its exact reflection, divisor diagonality and chiral compatibility remain open. Neither lead supplies control of all corrections, quantized open/closed flux data or a positive physical Hessian. No geometry, triangulation or flux vacuum was constructed.
