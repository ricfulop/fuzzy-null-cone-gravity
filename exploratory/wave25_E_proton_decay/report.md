# Wave 25 Link 4: proton-decay Day-0 filter

## Core-Link scoreboard

| Link | Status | This wave | Sharpest blocker |
|---|---|---|---|
| Link 1 | PARTIAL | No advancement in this lane. | Mixed-channel positivity and a common certificate remain open. |
| Link 2 | PARTIAL | No advancement in this lane. | Unpolarized large-N emergence remains unestablished. |
| Link 3 | OPEN | No advancement in this lane. | No audited compact vacuum passes C1–C5. |
| Link 4 | OPEN | VERIFIED_PASS: froze and reproduced two-channel current limits and future reference sensitivities. | No surviving vacuum has a computed proton partial lifetime; this filter is not a derived falsifier. |
| Bonus link | OPEN | No advancement in this lane. | No connection to Paper I/II is tested or required here. |

## Verdict

**VERIFIED_PASS — the proton-decay corridor is ready as a Day-0 input filter for the two named partial-lifetime channels.** It reproduces Super-Kamiokande 90% CL lower limits of $2.4\times10^{34}$ years for $p\to e^+\pi^0$ and $5.9\times10^{33}$ years for $p\to\bar\nu K^+$. This is an observation-threshold handoff only; no model-specific decay rate has been calculated.

## Frozen quantitative corridor

| Channel | Current Super-K limit, 90% CL | Hyper-K 10-year reference, 90% CL | DUNE reference |
|---|---:|---:|---:|
| $p\to e^+\pi^0$ | $2.4\times10^{34}$ yr | $7.8\times10^{34}$ yr; one tank, 1.9 Mton·yr | OPEN: no quantitative threshold used |
| $p\to\bar\nu K^+$ | $5.9\times10^{33}$ yr | $3.2\times10^{34}$ yr; one tank, 1.9 Mton·yr | $8.7\times10^{33}$–$1.1\times10^{34}$ yr full-simulation range at 400 kton·yr; $1.3\times10^{34}$ yr in the simplified background-free estimate |

The current Super-K limits are reported for partial lifetimes $\tau/B$. A Link 3 model must supply the matching partial lifetime, or a total lifetime and branching fraction from which it can be computed. The thresholds come from the Super-K $p\to e^+\pi^0$ search ([2010.16098](https://www.alphaxiv.org/abs/2010.16098)) and $p\to\bar\nu K^+$ search ([1408.1195](https://www.alphaxiv.org/abs/1408.1195)).

The Hyper-K numbers are the design-report sensitivities for 1.9 Mton·yr ([1805.04163](https://www.alphaxiv.org/abs/1805.04163)). The DUNE values are from the TDR's 400 kton·yr study ([2002.03005](https://www.alphaxiv.org/abs/2002.03005)): its full-simulation estimate depends on energy smearing, while the larger $1.3\times10^{34}$ value uses a simplified background-free treatment. The published cross-experiment projection study explicitly warns that future background and efficiency assumptions are preliminary and may change ([2210.07735](https://www.alphaxiv.org/abs/2210.07735)).

## Reproduced comparisons

**VERIFIED_PASS — exact arithmetic on the frozen decimal inputs.** Hyper-K's 10-year reference is 3.25 times the current limit for $p\to e^+\pi^0$ and 5.423728813559 times the current limit for $p\to\bar\nu K^+$. DUNE's full-simulation band for $p\to\bar\nu K^+$ is 1.474576271186–1.864406779661 times the current limit; the simplified background-free estimate is 2.203389830508 times the current limit. The generated values are recorded in `handoff.json`.

**VERIFIED_PASS — reachable controls.** The frozen control with partial lifetimes $10^{34}$ and $10^{33}$ years is excluded by the present limits in both channels. The $5\times10^{34}$ and $10^{34}$ year control survives present limits but lies below both Hyper-K references; the kaon value lies inside the DUNE full-simulation sensitivity band. The $2\times10^{35}$ and $5\times10^{34}$ year control lies above both Hyper-K references.

**MAJOR — future projections are planning references.** A predicted partial lifetime below a future median sensitivity is a future-test priority, not a current exclusion. A prediction above a projected sensitivity is not proof of proton safety.

## Task verdicts

| Task | Verdict | Key result |
|---|---|---|
| Current $p\to e^+\pi^0$ filter | VERIFIED_PASS | $\tau/B>2.4\times10^{34}$ years, 90% CL |
| Current $p\to\bar\nu K^+$ filter | VERIFIED_PASS | $\tau/B>5.9\times10^{33}$ years, 90% CL |
| Hyper-K future reference | VERIFIED_PASS | 10-year, 1.9 Mton·yr: $7.8\times10^{34}$ and $3.2\times10^{34}$ years |
| DUNE future reference | VERIFIED_PASS | 400 kton·yr kaon mode: full-simulation range $8.7\times10^{33}$–$1.1\times10^{34}$ years; simplified estimate $1.3\times10^{34}$ years |
| DUNE $p\to e^+\pi^0$ | OPEN | No quantitative threshold assigned in this handoff |
| Compact-model proton safety / C4 | OPEN | No UV prediction, dressed amplitude, or vacuum has been evaluated |

## Link 4 and Link 3 handoff

This filter moves Link 4 by making the required comparison inputs explicit and reachable before a candidate's rates are computed. It can screen a Link 3 candidate only after the model supplies a frozen spectrum, all relevant baryon- and lepton-number-violating operators, channel branching fractions, renormalization-group evolution, hadronic matrix elements, and dressed amplitudes where applicable. Erratum 32's tier B requirements and erratum 55's M02 requirements remain binding; this two-channel filter alone earns neither tier.

The machine-readable gate is `design_gate.json`; `reproduce.py` regenerates the handoff; `handoff.json` is checked field-by-field by the test suite. No sweep, GPU job, or figure was needed. No Lean formalization was attempted because the arithmetic and classifications are elementary executable checks, not a mathematical theorem claim.

## Honest Open Limits

- **OPEN:** No candidate geometry, stabilized vacuum, Wilson coefficient, operator coefficient, hadronic matrix element, or partial decay width was computed. The work cannot falsify a surviving Link 3 construction.
- **OPEN:** DUNE's $p\to e^+\pi^0$ reach is intentionally unscored, and Hyper-K's figures are design sensitivities whose assumptions and detector configuration can evolve.
- **OPEN:** The two channels are not exhaustive. A model whose dominant decay modes, nuclear effects, or detector signatures differ needs its own channel map and data.
- **OPEN:** Passing the current thresholds or sitting beyond a future reference does not establish C4, strict tier A, tier B, M02, or a derived Gate 5 prediction.
