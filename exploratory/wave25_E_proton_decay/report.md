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

**AMENDED — E1b's threshold map is corrected and its classifier now fails closed.** Super-Kamiokande reports a current 90% CL partial-lifetime lower limit of $5.9\times10^{33}$ years, corresponding under the stated constants to a partial-width upper bound of $3.535165811948\times10^{-66}$ GeV. Hyper-K's 10-year reference is $3.2\times10^{34}$ years. The DUNE TDR gives a $p\to K^+\bar\nu$ 90% CL projection of $1.3\times10^{34}$ years at 400 kt·yr; it assumes 30% signal efficiency, one expected background event per Mt·yr, and no observed candidates. The former $8.7\times10^{33}$–$1.1\times10^{34}$ range is for $p\to e^+\pi^0$, and the TDR's separate $1.1\times10^{34}$ value is for $n\to e^-K^+$. Neither enters this E1b corridor. No dimension-5 coefficient, dressed amplitude, RPV coupling, or model rate was calculated.

## Frozen scope and post-freeze change record

The Director's steer #42 assigned the $p\to e^+\pi^0$ rate corridor to E1a and the dimension-5 color-triplet-dressed plus RPV $p\to\bar\nu K^+$ corridor to E1b. I narrowed this work to E1b before any sweep or model calculation. The original two-channel gate is retained as `design_gate_presteer.json`; the source-audit amendment preserves the immediately preceding frozen gate and handoff as `design_gate_v2_frozen.json` and `handoff_v2_pre_source_audit.json`. These are post-freeze corrections with zero sweeps before the amendment; the current v3 gate records the source rationale and hashes.

The amendment follows an independent source check of DUNE TDR v2. Section 6.1.2 reports $p\to K^+\bar\nu$ at $1.3\times10^{34}$ years, 90% CL, 400 kt·yr, using full simulation and reconstruction. Section 6.1.3 identifies $n\to e^-K^+$ and gives its separate $1.1\times10^{34}$-year projection; the next paragraph gives $p\to e^+\pi^0$ at $8.7\times10^{33}$–$1.1\times10^{34}$ years depending on energy smearing, without stating a confidence level. Reconstruction was not applied to this $p\to e^+\pi^0$ range. [DUNE TDR v2, §§6.1.2–6.1.3, pp. 6–203–204](https://cds.cern.ch/record/2709273/files/2002.03005.pdf).

The sub-gate takes as input a model's lower and upper envelopes for the **complete** $p\to\bar\nu K^+$ partial lifetime after matching, sfermion/ino dressing, running, hadronic matrix elements, and any contributions that feed the same final states. It classifies the interval as:

- **FAIL_CURRENT_LIMIT:** the upper lifetime envelope is strictly below the current experimental lower limit.
- **PASS_CURRENT_LIMIT:** the lower lifetime envelope is strictly above the current limit.
- **HOLD_CURRENT_LIMIT:** the interval straddles or touches the limit, including an interval equal to the limit, without meeting either condition above.

This is an interface for the summed predicted partial width. It does not estimate triplet masses or Wilson coefficients from a compactification label. To convert a lifetime interval into a partial-width interval, it uses $\Gamma=\hbar/(\tau\,s_{\rm Julian\ year})$, with $s_{\rm Julian\ year}=31{,}557{,}600$ and $\hbar=6.582119569\times10^{-25}$ GeV·s.

## Quantitative corridor

| Reference | Partial lifetime, 90% CL | Equivalent partial-width upper bound |
|---|---:|---:|
| Current Super-Kamiokande | $5.9\times10^{33}$ yr | $3.535165811948\times10^{-66}$ GeV |
| Hyper-K, 10-year one-tank, 1.9 Mton·yr | $3.2\times10^{34}$ yr | $6.517961965778\times10^{-67}$ GeV |
| DUNE $p\to K^+\bar\nu$, 400 kt·yr, TDR projection | $1.3\times10^{34}$ yr | $1.604421406961\times10^{-66}$ GeV |

The Super-K threshold is from the collaboration's [260 kton·year $p\to\bar\nu K^+$ search](https://arxiv.org/abs/1408.1195). Hyper-K's one-tank 10-year reference is from its [design report](https://arxiv.org/abs/1805.04163). The DUNE 90% CL projection is the TDR's full simulation-and-reconstruction $p\to K^+\bar\nu$ result, with 30% signal efficiency and an expected background of one event per Mt·yr; the TDR assumes zero observed candidates. It is not a background-free estimate.

Relative to the current Super-K limit, Hyper-K's reference is 5.423728813559 times higher and DUNE's $p\to K^+\bar\nu$ projection is 2.203389830508 times higher. These are deterministic ratios of the published rounded inputs. Future reach is not a present exclusion.

## M02 connection and task verdicts

Erratum 55 requires an M02 candidate to freeze the geometry, symmetry breaking, complete threshold spectrum, scales, and exact hypercharge before computing rates. It then requires all relevant dimension-4, dimension-5, and dimension-6 baryon/lepton-violating operators, their dressing and running to hadronic scales, and lower lifetime envelopes above both Super-K channels. It also requires explicit two-loop gauge matching and a 125 GeV Higgs match at the frozen $M_S$. The $p\to e^+\pi^0$ rate input belongs to E1a and is not duplicated here.

| Task | Verdict | Key result |
|---|---|---|
| Current E1b $p\to\bar\nu K^+$ threshold | VERIFIED_PASS | $\tau/B>5.9\times10^{33}$ yr; $\Gamma<3.535165811948\times10^{-66}$ GeV |
| Hyper-K future reference | VERIFIED_PASS | $3.2\times10^{34}$ yr; $\Gamma<6.517961965778\times10^{-67}$ GeV |
| DUNE $p\to K^+\bar\nu$ future reference | VERIFIED_PASS | $1.3\times10^{34}$ yr at 90% CL, 400 kt·yr |
| Dimension-5 triplet-dressed amplitude | OPEN | No triplet mass/mixing matrix, frozen SUSY spectrum, or hadronic amplitude supplied |
| RPV contributions to $p\to\bar\nu K^+$ | OPEN | No RPV couplings or bilinear-induced mixing amplitudes computed |
| Full M02 C4 | OPEN | This sub-gate cannot emit a full C4 verdict; all paired gates remain required |

**MAJOR — projected sensitivities remain planning references.** A rate within a future sensitivity band is a future-test priority. A rate beyond the projected reach is not proof of proton safety.

**MINOR — the partial-width conversions inherit the rounded experimental lifetime inputs.** The time and $\hbar$ constants are stated in the gate; the output should not be read at precision beyond those lifetime limits.

## Reproduction and handoff

`design_gate.json` freezes the amended E1b scope, source values, conversion constants, interval rules, and reachable controls. `reproduce.py` regenerates `handoff.json`. The tests cover the source amendment hashes, headline values, boolean/NaN/infinity rejection, equality and interval reachability, strict JSON handling, and tampering of every serialized handoff leaf. No sweep, GPU job, or figure was needed. No Lean formalization was attempted because this artifact reports arithmetic and a machine-checked classification rule, not a mathematical theorem.

## Honest Open Limits

- **OPEN:** No candidate geometry, stabilized high-scale SUSY spectrum, triplet mass, dimension-5 Wilson coefficient, dressed amplitude, RPV coupling, or partial width was computed. This work cannot falsify a Link 3 construction.
- **OPEN:** A full M02 verdict still needs the E1a $p\to e^+\pi^0$ rate, all relevant operators, threshold-complete two-loop unification, and Higgs matching.
- **OPEN:** DUNE's $p\to K^+\bar\nu$ value is a projection based on stated efficiency, background, and zero-candidate assumptions. Hyper-K's reference is a design sensitivity whose assumptions may evolve. The neighboring DUNE $p\to e^+\pi^0$ range has no confidence level stated in the cited TDR passage and belongs to E1a.
- **OPEN:** The two channels named in the overall M02 gate do not cover every possible model-dependent nucleon-decay mode.
- **OPEN:** Passing this E1b sub-gate is not a full M02 C4 pass, strict tier A pass, tier B pass, or derived Gate 5 falsifier.
