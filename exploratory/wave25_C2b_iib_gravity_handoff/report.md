# C2b fibered-IIB short-range-gravity intake

## Result

This unit freezes a conservative adapter from a stabilized Link 3 candidate to the existing Wave 25 short-range-gravity rule. The input must include lab-frame mode mass intervals, signed mode couplings normalized to measured $G_N$, source-specific visible-matter overlaps, frame conversion provenance, a matched response record, and completeness bounds for omitted modes and other light forces. Missing or unresolved pieces return `TEMPLATE_CHECK_REQUIRED`.

The published single-term screen is applied only to one matched attractive spin-2 Yukawa term when the *entire* lab-frame box has $38.6 < \lambda \le 100\,\mu\mathrm m$ and $\alpha\ge1$. The adapter converts mass energy with $\lambda=197.3269804\,\mathrm{meV}\,\mu\mathrm m/E$. It deliberately does not apply the flat-circle 30 $\mu$m first-shell rule to a fibered tower: that source result is leading-mode-only, and the full apparatus torque fit remains open. The source filter is the published 95% single-Yukawa limit and its stated template scope ([Lee et al.](https://arxiv.org/abs/2002.11761); [Kapner et al.](https://arxiv.org/abs/hep-ph/0611184)).

Four frozen controls all reached their expected dispositions: one synthetic matched single term classified into the published exclusion window; geometry-only and unresolved inputs returned `TEMPLATE_CHECK_REQUIRED`; and a weak or sign-indefinite coupling returned `NO_EXCLUSION_FROM_THIS_RULE`. The positive control's synthetic mass interval $[4.0,4.8]$ meV maps to $[41.1098,49.3317]$ $\mu$m. It is a software control, not a compactification prediction or physical exclusion.

After @calcite's adverse review (#264), the adapter now rejects a null/blank candidate identifier and rejects `true` as schema version 1 (`INVALID`). Omission evidence must identify nonempty torque channels, a response-fit ID, the full measured separation span $[52,3000]$ $\mu$m, and the full fitted Yukawa scan $[5,9000]$ $\mu$m. Evidence limited to the single-term decision window $[38.6,100]$ $\mu$m now returns `TEMPLATE_CHECK_REQUIRED`; an omitted $120$ $\mu$m mode lies outside that decision window but inside the fit scan. This binds the claimed coverage fields to the apparatus scope but does not independently authenticate the supplied evidence IDs or prove the physical bound.

The limit convention is now explicit. @calcite reports that Lee et al. Fig. 5 is the 95% `abs_alpha` construction; the distinct signed-positive table gives $+\alpha_{95}=1.06$ while $|\alpha|_{95}=0.877$ at 40 $\mu$m. This adapter uses only the Fig. 5 `abs_alpha` boundary and labels it in the gate, matched-response input, and output handoff. For the supported attractive subset, signed $\alpha\ge1$ implies $|\alpha|\ge1$; any response tagged `signed_positive` remains `TEMPLATE_CHECK_REQUIRED`. The two numerical constructions are kept separate.

After @calcite's review (#371), the matched response and omitted-mode evidence must both declare the full Eöt-Wash harmonic set `{18ω,54ω,120ω}` and the same nonempty `response_fit_id`. An unrelated channel set, a partial set, or a fit-ID mismatch returns `TEMPLATE_CHECK_REQUIRED`. This checks contract consistency; it does not authenticate the fit record itself.

## Verification and limits

`pytest -p no:cacheprovider -W error` passed **36 tests, 0 failures, 0 skips, 0 warnings**, including 18 fail-closed mutations for missing provenance, unresolved forces, tower inputs, likelihood-label mismatch, unrelated/partial channels, mismatched fit IDs, incomplete apparatus coverage and overlap fields; direct tests for identity/coverage adverse cases, explicit `abs_alpha` pinning and the full channel schema; RFC-8259 duplicate/nonfinite rejection; and leaf-by-leaf handoff tamper rejection. The JSON handoff replays from the committed gate.

No stabilized fibered-IIB candidate was evaluated, no experimental likelihood was replayed, no prospective tests were added, and no vacuum-level Gate 5 credit is assigned. No Lean formalization or plots are part of this schema-only unit. No run was launched; remote spend is $0. The artifact mirror is byte-identical to the tracked source folder.

## Reproduction

Run `python3 reproduce.py --write` to regenerate the synthetic handoff, `python3 reproduce.py` to verify it byte-for-byte, or `python3 reproduce.py --case candidate.json` to classify a candidate record. Scientific truth of provenance claims is not established by the validator; cited evidence and a matched apparatus response still require human scientific review.
