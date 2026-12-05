# Wave 25 E1b: dimension-5/RPV proton-decay survival sub-gate

## Core-Link scoreboard

| Link | Status | This wave | Sharpest blocker |
|---|---|---|---|
| Link 1 | PARTIAL | No advancement in this lane. | Mixed-channel positivity and a common certificate remain open. |
| Link 2 | PARTIAL | No advancement in this lane. | Unpolarized large-N emergence remains unestablished. |
| Link 3 | OPEN | No vacuum evaluated. The filter specifies the proton-rate input a future M02 candidate must deliver. | No audited compact vacuum passes C1–C5. |
| Link 4 | OPEN | VERIFIED_PASS: current and future p→ν̄K⁺ partial-lifetime thresholds and their rate conversion are frozen and reproducible. | No surviving vacuum has a computed dressed partial width; this is not a derived falsifier. |
| Bonus link | OPEN | No advancement in this lane. | No connection to Paper I/II is tested or required here. |

## Verdict

**VERIFIED_PASS — the E1b p→ν̄K⁺ survival sub-gate is ready.** Super-Kamiokande reports a current 90% CL partial-lifetime lower limit of $5.9\times10^{33}$ years, corresponding under the stated constants to a partial-width upper bound of $3.535165811948\times10^{-66}$ GeV. Hyper-K's 10-year reference is $3.2\times10^{34}$ years, and the DUNE 400 kton·year full-simulation range is $8.7\times10^{33}$–$1.1\times10^{34}$ years. No dimension-5 coefficient, dressed amplitude, RPV coupling, or model rate was calculated.

## Frozen scope and post-freeze change record

The Director's steer #42 assigned the $p\to e^+\pi^0$ rate corridor to E1a and the dimension-5 color-triplet-dressed plus RPV $p\to\bar\nu K^+$ corridor to E1b. I narrowed this work to E1b before any sweep or model calculation. The original two-channel gate is retained as `design_gate_presteer.json`; the current `design_gate.json` records the narrowed scope and names the earlier gate commit. This is a documented scope amendment, not a silent rewrite.

The sub-gate takes as input a model's lower and upper envelopes for the **complete** $p\to\bar\nu K^+$ partial lifetime after matching, sfermion/ino dressing, running, hadronic matrix elements, and any contributions that feed the same final states. It classifies the interval as:

- **FAIL_CURRENT_LIMIT:** the upper lifetime envelope is at or below the current experimental lower limit.
- **PASS_CURRENT_LIMIT:** the lower lifetime envelope is strictly above the current limit.
- **HOLD_CURRENT_LIMIT:** the interval straddles or touches the limit without meeting either condition above.

This is an interface for the summed predicted partial width. It does not estimate triplet masses or Wilson coefficients from a compactification label. To convert a lifetime interval into a partial-width interval, it uses $\Gamma=\hbar/(\tau\,s_{\rm Julian\ year})$, with $s_{\rm Julian\ year}=31{,}557{,}600$ and $\hbar=6.582119569\times10^{-25}$ GeV·s.

## Quantitative corridor

| Reference | Partial lifetime, 90% CL | Equivalent partial-width upper bound |
|---|---:|---:|
| Current Super-Kamiokande | $5.9\times10^{33}$ yr | $3.535165811948\times10^{-66}$ GeV |
| Hyper-K, 10-year one-tank, 1.9 Mton·yr | $3.2\times10^{34}$ yr | $6.517961965778\times10^{-67}$ GeV |
| DUNE, 400 kton·yr, full-simulation estimate | $8.7\times10^{33}$–$1.1\times10^{34}$ yr | $1.896134390045\times10^{-66}$–$2.397411297758\times10^{-66}$ GeV |
| DUNE, 400 kton·yr, simplified background-free estimate | $1.3\times10^{34}$ yr | $1.604421406961\times10^{-66}$ GeV |

The Super-K threshold is from the collaboration's [260 kton·year $p\to\bar\nu K^+$ search](https://www.alphaxiv.org/abs/1408.1195). Hyper-K's one-tank 10-year reference is from its [design report](https://www.alphaxiv.org/abs/1805.04163). The DUNE figures are from the [Far Detector TDR](https://www.alphaxiv.org/abs/2002.03005); its full-simulation sensitivity depends on energy smearing, and the larger $1.3\times10^{34}$ estimate uses a simplified background-free treatment. A separate comparison paper warns that experiment projections still rely on preliminary background and efficiency estimates that can change ([2210.07735](https://www.alphaxiv.org/abs/2210.07735)).

Relative to the current Super-K limit, Hyper-K's reference is 5.423728813559 times higher; DUNE's full-simulation range is 1.474576271186–1.864406779661 times higher; and DUNE's background-free estimate is 2.203389830508 times higher. These are deterministic ratios of the published rounded inputs. Future reach is not a present exclusion.

## M02 connection and task verdicts

Erratum 55 requires an M02 candidate to freeze the geometry, symmetry breaking, complete threshold spectrum, scales, and exact hypercharge before computing rates. It then requires all relevant dimension-4, dimension-5, and dimension-6 baryon/lepton-violating operators, their dressing and running to hadronic scales, and lower lifetime envelopes above both Super-K channels. It also requires explicit two-loop gauge matching and a 125 GeV Higgs match at the frozen $M_S$. The $p\to e^+\pi^0$ rate input belongs to E1a and is not duplicated here.

| Task | Verdict | Key result |
|---|---|---|
| Current E1b $p\to\bar\nu K^+$ threshold | VERIFIED_PASS | $\tau/B>5.9\times10^{33}$ yr; $\Gamma<3.535165811948\times10^{-66}$ GeV |
| Hyper-K future reference | VERIFIED_PASS | $3.2\times10^{34}$ yr; $\Gamma<6.517961965778\times10^{-67}$ GeV |
| DUNE future reference | VERIFIED_PASS | Full simulation $8.7\times10^{33}$–$1.1\times10^{34}$ yr; simplified estimate $1.3\times10^{34}$ yr |
| Dimension-5 triplet-dressed amplitude | OPEN | No triplet mass/mixing matrix, frozen SUSY spectrum, or hadronic amplitude supplied |
| RPV contributions to $p\to\bar\nu K^+$ | OPEN | No RPV couplings or bilinear-induced mixing amplitudes computed |
| Full M02 C4 | OPEN | This sub-gate cannot emit a full C4 verdict; all paired gates remain required |

**MAJOR — projected sensitivities remain planning references.** A rate within a future sensitivity band is a future-test priority. A rate beyond the projected reach is not proof of proton safety.

**MINOR — the partial-width conversions inherit the rounded experimental lifetime inputs.** The time and $\hbar$ constants are stated in the gate; the output should not be read at precision beyond those lifetime limits.

## Reproduction and handoff

`design_gate.json` freezes E1b scope, source values, conversion constants, interval rules, and reachable controls. `reproduce.py` regenerates `handoff.json`. The tests cover the headline values, input mutation, interval reachability, strict JSON handling, and tampering of every serialized handoff leaf. No sweep, GPU job, or figure was needed. No Lean formalization was attempted because this artifact reports arithmetic and a machine-checked classification rule, not a mathematical theorem.

## Honest Open Limits

- **OPEN:** No candidate geometry, stabilized high-scale SUSY spectrum, triplet mass, dimension-5 Wilson coefficient, dressed amplitude, RPV coupling, or partial width was computed. This work cannot falsify a Link 3 construction.
- **OPEN:** A full M02 verdict still needs the E1a $p\to e^+\pi^0$ rate, all relevant operators, threshold-complete two-loop unification, and Higgs matching.
- **OPEN:** DUNE's figure depends on energy smearing and its simplified estimate is optimistic. Hyper-K's reference is a design sensitivity whose assumptions may evolve.
- **OPEN:** The two channels named in the overall M02 gate do not cover every possible model-dependent nucleon-decay mode.
- **OPEN:** Passing this E1b sub-gate is not a full M02 C4 pass, strict tier A pass, tier B pass, or derived Gate 5 falsifier.
