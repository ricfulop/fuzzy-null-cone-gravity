# Wave 24G · K3a point-contraction pilot

**INCOMPLETE · HOLD.** The toric prime inventory has 1,801 exact marked exclusions of the strict disjoint stencil, three reducible K1 divisor classes, and zero Stage 1 survivors. The PFV stage was gated off. A broader compact obstruction would require studying non-toric collapse classes, split components and other stabilization mechanisms.

## Task 0 · Frozen design

**VERIFIED_PASS.** The seven nominal slots, source phases, zero optional catalog rows, decision rules, charge convention, negative controls, and PFV search order were committed in `a5c44547bd5adfd77059c3a51a09e26f94822b7c` before evaluating a geometry. The frozen files are [design_gate.json](design_gate.json), [seeds.tsv](seeds.tsv), and [verdict.py](verdict.py). The source SHA-256 manifest and literature section references are in [sources.tsv](sources.tsv). The two clean upstream research commits were read without merging. The final figure and generated records come from the calculations in this folder.

DKMMR's main and alternative §6.1 inputs occupy one nominal seed slot. The three §5.1–5.3 MMNS records use polyID 28 and count as one nominal slot. MMNS §5.4 (aule, polyID 8) and §5.5 (orome, polyID 9) are separate slots. Each named MMNS record supplies two physical heights. The optional extra flux ensemble was checksum verified and excluded from the seven-slot pilot by the freeze. The 120 cut applies only to optional catalog expansion. [DKMMR §§6.1–6.4](https://www.alphaxiv.org/abs/2107.09064) · [MMNS §5](https://www.alphaxiv.org/abs/2406.13751)

## Task 1 · Marked phases

**VERIFIED_PASS.** Reconstructed 14 distinct physical fans from 15 named phase records. Aule's AdS and dS lifts deduplicate. Every one of the 1,804 toric divisor-class rows has restriction pairing rank at least two. The 1,801 irreducible rows exclude the strict disjoint $h^{1,1}_+-1$ stencil. The other three are sums of two components each on non-favorable K1. The component-level map does not follow from that of the sum. There were zero rank-one point walls in the prime inventory. For example, $S=D_1$ in DKMMR §6.1 main has a minor on $D_1,D_3$ with diagonal entries $(-2,-2)$ and determinant 4. The minimum deficit shown below is taken over the recorded **published** disjoint operator ranks relative to $h^{1,1}-1$.

| Slot | Physical phase record(s) | Prime rows | Irreducible stencil obstructions | Minimum published rank deficit | Pilot verdict |
|---|---|---:|---:|---:|---|
| D1 | DKMMR §6.1 main and alternative, corrected | 234 | 234 | 2 | INCOMPLETE |
| D2 | DKMMR §6.2 K1, corrected | 52 | 49 | 6 | SEARCH-EXHAUSTED under the strict favorability filter |
| D3 | DKMMR §6.3, corrected | 85 | 85 | 4 | INCOMPLETE |
| D4 | DKMMR §6.4, corrected | 218 | 218 | 2 | INCOMPLETE |
| M1 | MMNS aule, AdS and dS alias | 97 | 97 | 1 | INCOMPLETE |
| M2 | MMNS orome, AdS and dS | 194 | 194 | 1 | INCOMPLETE |
| M3 | MMNS manwe, lorien and tulkas, AdS and dS | 924 | 924 | 1 | INCOMPLETE |

![Strict disjoint-stencil exclusions by marked phase](figures/prime-inventory.png)

**The strict stencil is excluded on every irreducible prime in the inventory.** Rows are exact counts grouped by reconstructed physical fan and sign class. The residual three K1 marks are reducible divisor classes. The inventory has no statistical error bars.

### Exact calculations and their assumptions

**VERIFIED_PASS.** The restriction test uses the integer matrix $G_{ij}=D_iD_jS$. Each CY-active fine triangle in a two-face is saturated in the height-one lattice, and its CY triple intersection is the integral length of the dual edge. The ambient Chow wall computation cross-checks this degree. Toric principal relations give all repeated-index intersections. For a smooth irreducible surface the complete restricted span of an ample absolute class contains a time-like direction for its intersection form. Hodge index makes the form nondegenerate on that span. Thus the rank of $G$ is the numerical rank for favorable phases, and always supplies a lower bound on the rank of the full restriction. All restrictions in a torus sign-flip's toric algebra are even. A split ray in a non-favorable phase is recorded before choosing or exchanging its components. An explicit minor of size at least two excludes independent disjoint terms spanning $h^{1,1}_+-1$, since they lie in a kernel of dimension at most $h^{1,1}_+-2$. Each exclusion refers to the marked divisor and this strict stencil.

For a rank-one smooth irreducible mark with $H S^2<0$, choose an ample rational $H$ from the certified lift and put $J=H+tS$ with $t=-H^2S/(HS^2)>0$. The restriction to $S$ vanishes by Hodge index. For every curve outside $S$, $J\cdot C\ge H\cdot C>0$ by effectivity. This gives a big nef rational wall, and the basepoint-free theorem over the smooth projective CY gives a point contraction. Adjunction identifies $S|_S$ with $K_S$. This proof covers bulk curves outside the contracted locus without needing a complete effective-curve enumeration. It supplies a strict positive bulk bound relative to $H$ and leaves the bulk volumes at a stabilized KKLT point to be computed.

For a smooth degree-nine case identified as $\mathbb{P}^2$, the integral restriction is read in the line generator $H_S$ through $D_iS^2=-3D_i|_S\cdot H_S$. The local geometric orbifold is $\mathbb C^3/\mu_3$. The geometric lift of an involution acts either projectively as the identity on $S$ or as a reflection, with determinant $-1$ in the local three-coordinate cover. Its three fractional node labels are the three $\mu_3$ characters. A physical orientifold category requires the duality and Chan–Paton projection and the flavor embedding. [Orientifold enumeration](https://www.alphaxiv.org/abs/2305.06363) · [Global D3/D7 embeddings](https://www.alphaxiv.org/abs/1304.0022)

The disjoint published charge rank is computed by quotienting the free group of ray divisors by the four principal relations. An omitted divisor can still support an instanton, and a divisor that intersects $S$ can still in principle carry a legitimate neutral term once its charged zero modes are checked. No such term is counted without its worldvolume data. A D-term that enforces the collapsed locus requires a gauge charge, its FI term and an analysis of the open-field solutions. The rank condition uses one such lifting direction provisionally. [KKLT control](https://www.alphaxiv.org/abs/2009.03914) · [Racetrack precedent](https://www.alphaxiv.org/abs/hep-th/0404257)

### Controls and charge convention

**VERIFIED_PASS.** In the historical compact calibration of arXiv:1206.5237 §3.1, the restriction to $D_4\simeq\mathbb P^2$ in the integral basis $(D_1,D_4,D_7,D_8)$ is $(1,-3,0,0)$ in the line generator. The computed one-surface wall $(6,2,1,1)$ has curve pairings $(2,1,1,3,3,0)$. The invariant two-surface wall $(6,2,2,1)$ has pairings $(2,2,1,3,0,0)$ and contracts the two exchanged surfaces. This calibrates the contraction and restriction routines. The leading diagonal LVS decision is unaffected. [Compact dP0 control](https://www.alphaxiv.org/abs/1206.5237) · [Related dP5 model](https://www.alphaxiv.org/abs/2106.11964)

**VERIFIED_PASS.** The projective-bundle negative control restricts onto both ruling classes of $\mathbb P^1\times\mathbb P^1$ with determinant $-1$. The first real obstruction has determinant 4 as above. The K1 negative stabilization control has 48 independent published toric directions for 51 target classes. $D_{51}$ is split in two, absent from the published support, and its relative direction is outside that support. The inferred torus sign leaves its local edge parameter even. This provides a scoped leading-support failure rather than a statement about an arbitrary compact non-toric operator.

**VERIFIED_PASS.** The flux dot products use quotient units and independently agree with the fixed-locus curvature budgets of $60,30,44,110,50,50,80$ in the seven nominal slots. The O3 contribution is $N_{\rm O3}/4$ and an O7 with its local fluxless SO(8) stack contributes $\chi(D_{\rm O7})/4$ to the available budget. $\chi(D)=D^3+c_2(X)D$ is rebuilt from the triple intersections. See the phase rows for the flux and mobile charges. All five named MMNS examples have literal margin $-1$ before the uplift source and a quiver. [DKMMR §§2 and 6](https://www.alphaxiv.org/abs/2107.09064) · [MMNS Eqs. 2.27–2.29](https://www.alphaxiv.org/abs/2406.13751)

**MINOR.** The DKMMR main corrected lift gives 59 ordinary O3 points and 26 O7 divisors, while §6.1 quotes 48 O3 points. The alternate corrected lift gives 48. The sum of O7 Euler numbers plus O3 count is 240 in both, so this difference does not change the quotient curvature budget. For MMNS, shifting the archived O3 ray indices by one matches the phase-specific triple lists except for a single point each on manwe/dS, lorien/dS and tulkas/AdS. The phase-indexed fixed loci use the exact odd Laurent-monomial parity required for an odd residue form. [DKMMR §§5 and 6.1](https://www.alphaxiv.org/abs/2107.09064) · [MMNS §5](https://www.alphaxiv.org/abs/2406.13751)

**OPEN.** The curvature sums apply to the original locally cancelled orientifolds. A projected local fractional-brane charge, flavor flux and parity lattice are necessary to bound the new signed charge interval. A source flux value does not establish a quiver margin.

The minimum original-vacuum potent-curve proxy from the DKMMR lift and marked ray charges is approximately 1.189, 0.991, 1.061, 1.478 and 1.371 in source string-frame units in the five listed records. The MMNS rows retain their published minimum proxy and mirror GV availability. These values do not establish bulk control at a new collapsed KKLT point.

## Task 2 · PFV stage

**STOPPED-BY-STAGE-1.** No seed passed the stipulated collapse, neutral basis and data gate. The production flux scan and any post-PFV calculations were gated off.

**VERIFIED_PASS, exact algebra and numerical replay.** For DKMMR §6.1 main, rebuilding the mirror intersections gives $\det N=107648$, $p=(7/58,15/58,101/116,151/58,-13/116)$ and $K\cdot p=0$. The polynomial flux shifts are integral, with $b\cdot M=10$, and all five generating monodromies are integral symplectic. The literature convention is $p=N^{-1}K_{\rm pub}$ with $Q_{\rm flux}=-M\cdot K_{\rm pub}/2$. The search equation uses $p=-N^{-1}K_{\rm search}$ with $K_{\rm search}=-K_{\rm pub}$. Evaluate the signed charge in the published symplectic orientation, where it is 56 of 60 and leaves four units. The two-term GV racetrack with the leading Kähler derivative gives $g_s=0.01112026$ and $|W_0|=6.4589772\times 10^{-62}$. Its LCS mass estimate is $1.82\times10^{-54}$ GeV, below the target window. [PFV lemma](https://www.alphaxiv.org/abs/1912.10047) · [DKMMR §6.1](https://www.alphaxiv.org/abs/2107.09064) · [DKMMR companion](https://www.alphaxiv.org/abs/2107.09065)

**OPEN, mirror cone calibration.** The benchmark $p$ misses a strict ambient support inequality in the archived mirror fan by $1/2$. A replay through ten ambient presentations sharing the CY-active subfan found no rational certificate expressing $p$ as a sum of strictly ample ambient classes. The physical CY Kähler cone can exceed the union and sum of the tested ambient cones. Its membership at the benchmark remains open in this replay, so the PFV control passed the algebraic and racetrack checks only.

**VERIFIED_PASS, mass calibration only.** Aule gives $m_{3/2}=7.88748\times10^{10}$ GeV from its supersymmetric AdS energy, with $g_s=0.0410333$, $|W_0|=0.0524703$ and signed mobile margin $-1$. This checks the units in the M02 mass comparison. No supplied benchmark cleared the complete K3a Stage 2 criteria, which also require the new orientifold-odd parity lattice, bulk controls and quiver charge reservation. MMNS Appendix C.2 leaves the possible quotient half-cycle constraints on CY odd flux quanta open. [MMNS §5.4 and Appendix C.2](https://www.alphaxiv.org/abs/2406.13751)

## Task 3 · Recommendation and gates

**HOLD.** Allocate zero core-hours to PFVs or to the later coupled F/D and compact quiver stages on these marked toric inputs. The proposed 3 + 2 core-hour follow-up has no eligible target. Bank the marked obstructions for independent audit. A useful reopening input is a named compact exceptional surface outside this inventory and a phase with a rank-complete neutral stabilization mechanism, or a different mechanism whose gauged directions replace the strict one-D-term stencil. Any broader scan would require its own freeze and authorization.

This narrows Core Link 3's C1-to-C2 construction route at the geometry and leading-charge-rank prerequisite. C1, C2 and the two C4 grades, strict tier A and M02, remain OPEN. There is no C3, C5 or derived Link 4 credit. [wave24_handoff.json](wave24_handoff.json) · [stage1_rows.json](stage1_rows.json)

The tally is 0 CRITICAL, 0 MAJOR, 1 MINOR, 5 VERIFIED_PASS and 4 OPEN. The Python suite passed 29 tests with zero failures, skips or warnings, including all 20 handoff-field mutations and the frozen grade flip. The checked Arial-only PDF embeds ArialMT and has a 300 dpi PNG companion.

Lean 4.36.0 checks eight theorems covering the elementary rank-one pairing and rank-nullity bound, the $\mathbb P^2$ wall and integral intersection arithmetic, the marked DKMMR rank-two minor, two tadpole sums and the DKMMR flat-direction arithmetic. The largest axiom set is $\{\mathrm{propext},\mathrm{Quot.sound}\}$. Four live input mutations break compilation. The toric reconstruction, Hodge index argument, CY Kähler-cone membership and physical charge constraints remain outside this formalization. [lean_status.json](lean_status.json)

The measured local work through the successful verification suite used 31.825 CPU seconds (0.00884 core-hours) including the earlier replays and the Lean warning correction. The largest observed load at job launch was 15.676 and the longest process used 8.877 CPU seconds. Stage 2 used zero CPU hours. Remote and GPU spend were zero. [compute_ledger.tsv](compute_ledger.tsv)

### Reproduction

Run locally on the frozen branch from this folder. Use the pinned versions in [sources.tsv](sources.tsv). The reader verifies the byte hash before decoding, restricts the admitted record types, and reads arXiv archive members as numeric text. The public particle and geometry source files stay external to the deliverables.

```shell
python3 -B local_job.py /tmp/w24g-jobs.jsonl python3 -I reproduce.py --cache /tmp/w24g-cache --download
python3 -B local_job.py /tmp/w24g-jobs.jsonl python3 -B lean_check.py
python3 -B local_job.py /tmp/w24g-jobs.jsonl python3 -B figure.py
python3 -B local_job.py /tmp/w24g-jobs.jsonl python3 -m pytest -p no:cacheprovider -W error -v
```

## Honest Open Limits

**OPEN.** Coverage is finite and toric. Autochthonous contractible surfaces, other chambers and split K1 components remain open, as do intersecting neutral instantons after the charged Ext and Freed–Witten tests. A rank-two surface could contract along a higher-codimension wall. The certified failure concerns the strict disjoint rank target, and does not imply that such a surface cannot contract. No visible-sector FI or open-field branch was stabilized. No physical three-family spectrum, massless hypercharge or compact tadpole completion was computed. The optional catalog expansion is outside this pilot.
