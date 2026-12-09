# W48-XDESERT Probe 2c: independent operator scan and selection-rule certificate

Scope: the W47 operator claims for option N2 (W47 `pillar_c2.py` lines 267-456, `results.json`
key `C2.option_N2_broken_Z3lep_flavon_seesaw.operator_enumeration`, `report.md` lines 84-86).
Nothing from the W47 lane is imported. `operator_scan.py` is a separate implementation: it fixes
the H count from hypercharge and has a direct 8-field recursion as a cross-check in the tests.

Reproduce:

    python3 -B operator_scan.py --check
    python3 -B verify_lean.py --check
    python3 -B -m pytest -W error -p no:cacheprovider tests/test_operator_scan.py

## Conventions

- **Fields.** Fermions are left-handed Weyl fields, and a negative net count is the conjugate. Net
  counts only, so a field/conjugate pair cancels. No field strengths. Post-VEV dim = UV dim - |n_sig|.
- **Gauge.** U(1)_Y neutrality, SU(3) triality, and an even number of SU(2) doublets.
- **Lorentz, W47 convention.** An even fermion count only (W47 `pillar_c2.py:310`).
- **Lorentz, gate convention.** The design-gate `P2c_operator_scan` rule also charges one
  derivative when n_L and n_R are both odd.
- **W47 recording filter.** Dim 4..9, one of {O, O^dag}, kept iff dB != 0 or dL_sm != 0 or
  n_sig != 0 (`pillar_c2.py:313`, `:347-350`).

## Reproduction of the W47 dim <= 9 counts

| Count | W47 | W48 (W47 convention) | W48 (gate convention) |
|---|---|---|---|
| total recorded, dim 4-9 | 631 | 631 | 514 |
| Delta B != 0 under U(1)_{B-L} x Z_3^lep | 0 | 0 | 0 |
| Delta B = +/-1 under Z_3^lep only | 86 | 86 | 64 |
| Delta B = +/-1, post-VEV dim 6, Z_3^lep only | 20 | 20 (10 UV dim 7 + 10 UV dim 8) | 12 (6 + 6) |
| Delta B = +/-1 UV dim 6 under U(1)_{B-L} only | 6 | 6 | 6 |

All five counts reproduce exactly under W47's convention. The convention difference is the
derivative rule: a content with n_L and n_R both odd (for example dc^3 ec^dag sig) cannot form a
Lorentz scalar without a derivative, so W47 lists it one dimension too low.

## Findings with W47 file:line references

1. **Dim-17 witness fails the gate Lorentz rule at its stated dimension.** The witness
   `sigma^dag (uc dc dc)^3 L^dag H^dag` is stated as UV dim 17 / post-VEV dim 16 (`pillar_c2.py:393`,
   `:407-418`; `report.md:85`). It has n_L = 9 and n_R = 1, so it needs one derivative: UV dim 18,
   post-VEV dim 17. Its gauge and selection checks pass. Lean `t4b_w17_needs_derivative` certifies
   n_L = 9, n_R = 1 and 2*dim = 36. Under A8 ("either W47 dim-15/16 witness fails
   gauge/Lorentz/selection checks"), `cond_witness` is True and A8 fires on this condition alone.
2. **The "pure SM" claim is not minimal.** W47 calls the dim-17 witness the first Delta B != 0
   operator with only SM external fields (`report.md:85`, `pillar_c2.py:407`). Contents without nuc
   reach UV dim 16 / post-VEV dim 15, the same as the nuc witness. Examples are
   `sigma^dag uc^4 dc^5 ec` (Lean `t4c_sm_only_dim16`) and `sigma Q^7 dc^dag^2 L`. Nine such contents
   exist; see `results/operator_scan.json` key `sm_only_no_nuc_U1xZ3_dB3`.
3. **"Twenty dim-7 operators" mislabel.** `report.md:86` and the key name
   `count_dim7_collapsing_to_eff_dim6_proton` (`pillar_c2.py:386`, `:445`, note `:448`) count every
   Z_3^lep-only Delta B = +/-1 content with post-VEV dim 6. That is 10 UV dim-7 and 10 UV dim-8
   (sigma^2) contents. Under the gate Lorentz rule the count drops to 12 (6 + 6).
4. **Content-level overcount (diagnostic).** 66 of the 631 recorded contents have no doublets except
   at least two identical H (or H^dag). Their epsilon contraction vanishes without derivatives. One
   example is W47's listed sample `ec nuc H^dag^2 sig` (`results.json:2094`). Under the gate
   convention, 29 such contents remain. Neither scan imposes Bose or Fermi vanishing, and no
   decision below depends on it.
5. **W47's Lean covers U(1)_{B-L} only.** The selection theorems in W47 `lean/DesertComplete.lean`
   (`inv1FlavonBlocksAllDeltaB1ProtonDecay` and the next two) use an exact Delta(B-L) = 0
   hypothesis. The Z_6^{B-L} x Z_3^lep case has no theorem there. W48 adds it: `t1_z6z3_dB_mod3`
   and `t1_z6z3_dB_not_pm1_pm2`.
6. **No dim-17 Z_6 claim in W47's files.** The committed W47 files make no "Z_6-only contents first
   appear at dim 17" claim; the only Z_6 mention is the flag at `pillar_c2.py:440`. The W48 values
   are below.

## Decisions (gate convention, through UV dim 17)

- **(a)** Under U(1)_{B-L} x Z_3^lep there are no Delta B = +/-1 contents at any scanned
  dimension. Only |Delta B| in {0, 3} occurs.
- **(b)** sigma nuc nuc is allowed at dim 4. sigma^dag (L H)^2 is allowed at UV dim 6 / post-VEV
  dim 5 under both regimes.
- **(c)** No Delta B = +/-1 or +/-2 content occurs at UV or post-VEV dim <= 15 under either
  U(1)_{B-L} x Z_3^lep or Z_6^{B-L} x Z_3^lep. In fact none occurs through dim 17.
- **(d)** In all four regimes, the first |Delta B| = 3 content is at UV dim 16 and post-VEV dim 15.
  W47's convention gives the same. For comparison, Z_3^lep only gives |Delta B| = 1 at UV 7 /
  post-VEV 6 and |Delta B| = 2 at 9 / 9. U(1)_{B-L} only gives 6 / 6 and 10 / 9.
- **(e)** The first Z_6-only content (allowed by Z_6 x Z_3, forbidden by U(1) x Z_3) is sigma^3 at
  dim 3. Z_6-only contents with Delta B != 0 first appear at UV dim 17 (16 under W47's convention)
  and post-VEV dim 15, all with |Delta B| = 3.

## sigma^3 answer

No. The sigma^3 term breaks U(1)_{B-L} to Z_6^{B-L}, and it opens no Delta B = +/-1 (proton decay)
or +/-2 (n-nbar) operator at or below dim 15, or at any dimension. The proof is Lean
`t1_z6z3_dB_mod3`: 6 | (Delta B - Delta L) and 3 | Delta L imply 3 | Delta B. The scan finds zero
such contents in Z_6 x Z_3 through UV dim 17. What sigma^3 does open is new |Delta B| = 3 contents,
from UV dim 17 / post-VEV dim 15. This does not lower the U(1) x Z_3 minimum of UV dim 16 /
post-VEV dim 15.

Scope: this is perturbative field-content selection only. Electroweak sphalerons
(Delta B = Delta L_tot = 3) satisfy both rules.

## Lean certificate

`lean/XDesertSelection.lean`: no imports, 18 theorems, 0 sorry, 0 warnings, and 27 of 27 mutants
killed. Every theorem's axioms lie within {propext, Classical.choice, Quot.sound}; see
`results/lean_status.json`.

- **T3 abstraction.** A lower bound from counting quark, lepton-fermion and sigma fields, with
  fermion-count parity as the only Lorentz condition. `t3_sharp` shows the bound is attained.
- **T5 hypothesis.** pi < 22/7 is assumed (as 7 pn < 22 pd), not proved. The arithmetic gives
  y_3^2 = 100/kappa^2, which is 100, 50 or 25 for kappa^2 = 1, 2, 4. Each exceeds 4 pi.
- **Consequence for F2.** The N2 Majorana Yukawas at the literal flavon VEV fail
  `majorana_perturbativity` for every kappa in the design gate. This belongs to F2's
  Majorana-perturbativity clause, not to the operator part. The operator part of F2 passes.

## Honest Open Limits

- The scan works at the field-content level. It does not impose Fermi or Bose vanishing, flavour
  antisymmetry, or EOM reduction. Field strengths are omitted, because they are gauge neutral.
- The derivative rule is the gate's parity rule. It is a necessary condition for a Lorentz scalar
  and is not a full Lorentz-group construction.
- A8 fires through `cond_witness` only under the strict reading. The flagged content is valid with
  one derivative, so the substance of W47's minimal dimensions survives: the post-VEV dim-15 minimum
  is reproduced, and the pure-SM minimum is lower than W47 states.
