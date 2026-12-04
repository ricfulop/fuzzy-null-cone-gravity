# Wave 23 Audit X23B | Asymmetric heterotic Pati–Salam pre-flight

**Verdict: KILL recommended for the whole Eq. (11.5) Class 3 sub-family, not only the marked row.** 23B's six-family CRITICAL is confirmed with independent code. Its cause is structural: with the Eq. (11.5) basis, every Pati–Salam weight in every b_i sector occurs an even number of times, for every consistent GGSO matrix. The net family number is therefore always even and never three. All eight printed representatives give net (6,6) and no tree tachyon. This includes Table 14 rows 1 and 2 (the §11.3 example) and the three triplet-free rows of Table 15. The starting point was CORRECT, and the obstruction belongs to the paper's model class, not the brief. The orchestrator decides the KILL and whether to bank a strike.

Core Link: **Core Link 3** (one compact SM-plus-gravity vacuum passing C1–C5). The audit moves C2 to a certified structural FAIL for this sub-family and confirms the scoped one-loop C1 KILL. It verifies the C4 charge arithmetic, while the C4 tiers stay OPEN. C3 and C5 are not addressed. No gate moves toward PASS.

| Task | Verdict | Key numbers |
|---|---|---|
| 1. Family count | CONFIRMED six (row 1); REFUTED the paper's three-family claim for every matrix of the basis | (6,6) for all 8 printed matrices; F₂-rank 6 in every b_i (Eq. 11.1: 7); internal rank 5 gives weight multiplicity 2; 7,000 random matrices, no odd net |
| 2. Which matrix | Starting point CORRECT; second matrix six | Row 1 carries −0.0280; §11.3 matrix = row 2: (6,6), 83 vectors, SO(8)² hidden enhancement, no tachyon |
| 3. M1 | CONFIRMED MAJOR, basis-wide | 6 neutral abelian-marginal scalars, 1 NS signature over 60 random matrices; frame-rotated Narain moduli |
| 4. Λ (M2) | CONFIRMED value, downgraded to MINOR | Λ/M⁴ = −0.0315589839892; displayed-truncation convention reproduces 5 of 8 printed values exactly and T14-5 within 8.2×10⁻⁵; row 1 (−0.0280) is a probable misprint |
| 5. Dilaton | 23B's scoped KILL upheld; not HOLD | ∂V/∂φ₄ = 4V at one loop for every value of the six marginal moduli; FI traces 0, hidden b₀ = −4, a₀₀ = 296; balance needs C₂/M⁴ ≥ 2.10 |
| 6. C4 and Yukawas | VERIFIED arithmetic; tiers OPEN | VEV rank 7, Smith factors 1⁷ in two lattices, Cartan rank 12; QQQL and uᶜuᶜdᶜeᶜ sums zero; Yukawa support rank 1 per charge class |
| 7. Hygiene | PASS | 23B: 67 passed, Lean 7 theorems, 3 live mutations, families tested; all 6 cited arXiv IDs exist with the cited content |

Severity tally (20 labelled findings): 2 CRITICAL, 2 MAJOR, 3 MINOR, 9 VERIFIED_PASS, 4 OPEN.

## Scope and provenance

- **Audited commit:** a1c112b0ba2416b094043be42872e62e97914bc6 of Track 23B.
- **Branch:** this branch starts from clean main 35f67a9. The quarantined commit c3c4dca is not an ancestor; this is checked in test_x23b.py.
- **Source paper:** arXiv:2604.07950v2, Detraux, Faraggi and Percival, "Classification of Pati–Salam Asymmetric Z₂ × Z₂ Heterotic String Orbifolds". Section 11 is "Example Model 3)" (printed pp. 45–50). The eprint and PDF SHA-256 hashes are in x23b_results.json.
- **Transcription:** every input was transcribed from the LaTeX source and checked against the PDF layout. Eq. (11.5) is on p. 46, the §11.3 matrix (Eq. 11.14) on p. 48, Table 14 on p. 49 and Table 15 on p. 50.
- **Independent code:** all of my code is new: ffcore.py, spectrum_x23b.py, partition_x23b.py, structure_x23b.py, analysis_x23b.py and c4_x23b.py. No 23B code is imported or copied.
- **23B data used:** only its breaking-lattice data, stored in data/track23b_breaking_data.json with a provenance line.
- **23B code runs:** these ran in a scratch clone of a1c112b, never in this folder. Their outputs are recorded as data in data/track23b_replay_crosscheck.json.
- **Compute:** about 2 local CPU core-hours in total (an estimate), against the 8 core-hour cap. Zero remote dollars.

## Tasks

### Task 1 — the family count

**Transcription.** My transcription of the nine Eq. (11.5) generators and all 81 signs of Table 14 row 1 equals 23B's. The row/column orientation is fixed by the printed q-expansion: the transposed reading also satisfies every basis rule, but for all five Table 14 rows it fails the printed coefficients (a₀₀ = 104 instead of 296 for row 1).

**Projection.** My core enumerates the Ramond zero modes explicitly. Complex pairs become Fock bits, and unpaired periodic reals become Clifford blocks. Every one of the 512 sectors is projected with all nine generators.

- Row 1 gives two (4,2,1) and two (4̄,1,2) at one helicity in each of b₁, b₂ and b₃. No other sector contributes, so the net is (6,6).
- 23B's character-projection method gives the same per-sector [2,2].
- The factor of two is not a CPT double count: opposite helicities are counted separately and only one is used. It is not a real-fermion artefact either, and it is not a misread basis.

**Why two.**
- Restricted to the 24 periodic reals of each b_i, the nine generators have F₂-rank 6. The 2¹² Ramond ground states therefore project to 2¹²⁻⁶ = 64 = 2 × 32 states, two copies of one generation with its CPT partner.
- For the paper's first basis, Eq. (11.1), the rank is 7 and the count is 32, a single copy.
- The extra generators β, γ and δ do not raise the rank: on every b_i periodic set, δ = α + β + γ.
- The paper's statement (p. 46, below Eq. 11.8) that the model has "a single complete generation coming from each of b₁, b₂ and b₃" is therefore wrong for this basis.
- The paper's own degeneracy rule points the same way (an inference): an odd generation number needs a degeneracy D_k = 1, which needs N_k ≥ 3 symmetric shift vectors (p. 17, Eqs. 6.16–6.17), and Class 3 has none (p. 46).

**Lemma (even multiplicity, every GGSO matrix of Eq. 11.5).**
1. Every generator contains both real components of ψ^μ and of each ψ̄^a (exact check). Each projector therefore acts on a Pati–Salam zero-mode weight (helicity and the five ψ̄ Fock bits) by a sign.
2. On the remaining 12 periodic internal reals, each projector acts by a Clifford product in the 2⁶-dimensional module, where every non-identity product is traceless. The restricted internal vectors have F₂-rank 5 in every b_i (Lean).
3. Each Pati–Salam weight therefore occurs with multiplicity 0 or 2⁶⁻⁵ = 2, whatever the phases.
4. Every Pati–Salam representation count in a b_i is even, so the net index of each b_i is even.
5. Only b₁, b₂ and b₃ have ψ^μ and all ψ̄^{1..5} periodic with a massless level available, which is phase independent. The total net index is therefore even and never ±3 (Lean no_three).

For Eq. (11.1) the internal rank is 6: multiplicity 1, so odd counts are possible there.

**Sampling check of the lemma.** I drew 5,000 random consistent matrices plus 2,000 in the a₀₀ scan. The per-sector content was only ever 0, 2×[(4,2,1)+(4̄,1,2)] or 2×[(4̄,2,1)+(4,1,2)]. The net histogram is {−6: 72, −4: 265, −2: 1164, 0: 2048, 2: 1168, 4: 207, 6: 76}, with no odd value.

**Verdict (Task 1):** CONFIRMED six for Table 14 row 1. The paper's three-family claim is REFUTED for every consistent GGSO matrix of the Eq. (11.5) basis.

**CRITICAL A-C1. 23B's six chiral families, confirmed.** Row 1 gives net (6,6) from two copies per b_i. The count was reproduced by independent enumeration and explained by the certified rank deficit (X23B.lean rank6_bi, multiplicity).

**CRITICAL N1. The Eq. (11.5) class cannot give three generations.** Every Pati–Salam weight in every b_i occurs 0 or 2 times for every consistent GGSO matrix. This follows from internal rank 5 (Lean internal_rank) and the complex-pair check, so the net family number is even (Lean no_three). This kills C2 for the whole sub-family, all printed representatives included.

**VERIFIED_PASS A-V1. 23B's transcription.** Eq. (11.5) and all 81 row-1 signs agree. The orientation is fixed by the printed q-expansion.

**VERIFIED_PASS A-V2. 23B's consistency and tachyon checks.** For all eight printed matrices:
- all 495 fourfold overlaps and the 512-element group rules hold, with zero reciprocity, diagonal and linearity violations;
- no physical tree tachyon survives, and the level-matched expansion has no physical tachyonic term.

**VERIFIED_PASS A-V3. 23B's row-1 spectrum.** Row 1 has 51 vectors with SU(4) × SU(2)¹⁰ × U(1)⁶, 824 bosonic and 528 fermionic massless states, and N_B − N_F = 296 = a₀₀.

**VERIFIED_PASS N7. Orientation and starting point.** The printed expansion fixes the matrix orientation. The matrix tied to −0.0280 is the brief's matrix (row 1). Task 2 has the details.

### Task 2 — which matrix the paper claims

**What §11 ties to what.**
- The vacuum energy −0.0280 belongs to Table 14 row 1 (3,337 of 10⁴ models).
- The explicit three-family walkthrough of §11.3 (p. 48, Eq. 11.14) takes "the second GGSO Matrix listed in Table 14", and my transcription of Eq. (11.14) is identical to row 2 (Λ/M⁴ printed −0.0372).
- Table 15 row 1 prints a second −0.0280 representative with the same expansion.
- The paper claims three generations, a Pati–Salam-breaking heavy Higgs (S + b_i, Eq. 11.9) and zero geometric moduli for the whole class. No printed matrix delivers three generations.

Neither the brief nor the X22E blueprint named the wrong matrix: row 1 is the matrix the vacuum-energy claim refers to.

**Results for the requested rows.** All are from my code, all eight rows reproduce their printed q-expansion exactly, and the Table 15 expansions are term for term those of Table 14 rows 1–3.

| Row | Families | Tachyon | Vectors | Gauge algebra | N_B, N_F | Triplets ψ̄^{1,2,3}\|V_i⟩ |
|---|---|---|---|---|---|---|
| T14-1 | (6,6) | none | 51 | SU(4)×SU(2)¹⁰×U(1)⁶ | 824, 528 | 0 |
| T14-2 (§11.3) | (6,6) | none | 83 | SO(8)²×SU(4)×SU(2)²×U(1)⁶ | 904, 608 | 24 (in V₁) |
| T14-3 | (6,6) | none | 83 | SO(8)²×SU(4)×SU(2)²×U(1)⁶ | 648, 672 | 24 |
| T14-4 | (6,6) | none | 83 | SO(8)²×SU(4)×SU(2)²×U(1)⁶ | 936, 480 | 24 |
| T14-5 | (6,6) | none | 83 | SO(8)²×SU(4)×SU(2)²×U(1)⁶ | 936, 480 | 24 |
| T15-1 | (6,6) | none | 51 | SU(4)×SU(2)¹⁰×U(1)⁶ | 824, 528 | 0 |
| T15-2 | (6,6) | none | 51 | SU(4)×SU(2)¹⁰×U(1)⁶ | 824, 528 | 0 |
| T15-3 | (6,6) | none | 51 | SU(4)×SU(2)¹⁰×U(1)⁶ | 568, 592 | 0 |

**Answer to the orchestrator's A13 question:** none of T14-1, T14-2 and T15-1 gives three net chiral families. Each gives (6,6), and none has a physical tree tachyon.

**23B's own replay entry point on row 2,** run in the scratch clone, gives:
- families [6,6] and per-sector traces [2,2];
- N_B = 904, N_F = 608, equal to mine;
- no tachyon and Λ/M⁴ = −0.0382435128;
- 51 vectors in its handoff field. That field sums the NS sector only (representations.py line 123), and the algebra label is a fixed string (line 122). 23B's own per-sector state list shows the extra 32 helicity-one states.

**Verdict (Task 2):** starting point CORRECT. Second matrix: six families, no tachyon, hidden SO(8)² enhancement.

**MAJOR N2. Hidden enhancement in Table 14 rows 2–5.**
- Rows 2–5, including the §11.3 example, contain 32 extra vectors from the sector 1+b₁+b₂+b₃+α+β+γ+δ = ζ+z₁ = {φ̄^{1,2,5,6}}. They enhance the hidden SO(4)⁴ to SO(8)×SO(8), for 83 vectors in total.
- Table 14 samples "phenomenological" models, a selection that in Table 13 (p. 48) includes the "No Hidden Enhancements" cut, so these printed representatives contradict their own selection.
- These four rows also carry the vectorial 10 in one V_i, including 24 colour-triplet states.
- 23B's handoff field would miss this, but 23B only claimed row 1, which is unenhanced.

**VERIFIED_PASS N5. Table 15's triplet-free rows.** All three reproduce their printed expansions and have no ψ̄^{1,2,3}|V_i⟩ states, no tachyon, 51 vectors and net (6,6). T14-1 is also triplet-free.

### Task 3 — the extra marginal directions (M1)

**Survival.** The six states are χ^{12}, χ^{34} and χ^{56} (left, two real each) times the right bilinears w̄³w̄⁶, ȳ⁵w̄¹ and ȳ²ȳ⁴. They survive every GGSO projection in all eight printed matrices and in all 60 random consistent matrices: the NS sector has a single signature (184 states, same neutral scalars). That is expected, since NS-sector phases are fixed by modular invariance. M1 is therefore basis-wide.

**Not gauge partners and not removable.**
- The right bilinears are Cartan generators of the right-moving rotation group in the frame adapted to the asymmetric pairing: {ȳ³ȳ⁶, ȳ¹w̄⁵, w̄²w̄⁴, w̄³w̄⁶, ȳ⁵w̄¹, ȳ²ȳ⁴}.
- The first three are the gauged horizontal U(1)₄,₅,₆ (p. 46). The last three have no surviving gauge boson; this is the rank reduction 22 → 19.
- The six scalars therefore carry zero charge under every gauge Cartan generator and have no root partners, so they are not part of a gauge multiplet and no gauge boson can eat them.
- Left and right currents are abelian and commute, so J_L J̄_R is exactly marginal at tree level by the Chaudhuri–Schwartz criterion (arXiv:2312.13847, §3). A field redefinition cannot remove an exactly marginal operator.

**Relation to Eqs. (4.1)–(4.5).**
- The paper counts moduli in the operator basis h_ij = |χ^i⟩ ⊗ |ȳ^j w̄^j⟩ (4.1), plus Wilson lines (4.2). The associated Thirring operators are y^i w^i ȳ^j w̄^j (4.5).
- All 36 such products are projected, and 23B and I agree on this. The six survivors are J_L ⊗ J̄_R with J̄_R in the rotated right frame. They are tangent directions of the same Narain coset SO(6,22)/SO(6)×SO(22) of Eq. (4.3), written in a different frame.
- So "zero geometric moduli" is true in the paper's frame-specific sense. The physical claim that only the dilaton remains neutral and massless is false at tree level.
- The source authors flag the same three complex states as open (arXiv:2408.03928, p. 13).

**Verdict (Task 3):** CONFIRMED, MAJOR, basis-wide. This is a different notion of modulus, not a literal contradiction of Eqs. (4.1)–(4.5). It is a C1 problem: the one-loop Hessian on these six directions is unknown.

**MAJOR A-M1. Six neutral exactly marginal directions.** These are gauge-singlet abelian current–current deformations that survive for every GGSO matrix of the basis. Their one-loop masses are not computed.

### Task 4 — the vacuum energy (M2)

**Independent evaluation for row 1.**
- I use the exact q-expansion through level 10 and apply the prefactor −1/[2(2π)⁴] (arXiv:2408.03928, Eq. 5.1).
- The width-one strip is averaged over x before the improper cusp integral, which removes every m ≠ n term at y ≥ 1. The curved cell √(1−x²) ≤ y ≤ 1 is integrated with every term.

| Quantity | Value |
|---|---|
| Strip, raw | 138.89117739594 |
| Curved cell, raw | −40.518955176876 |
| Curved cell, independent 200-point Gauss–Legendre | −40.518955176876 |
| Total, raw | 98.372222219060 |
| Λ/M⁴ | −0.0315589839892 |

- **Convergence:** cuts 7 to 10 agree to 1.3×10⁻¹¹ and cut 6 to 4.3×10⁻¹⁰. 23B's value −0.03155898398921025 (cut 20) agrees to 10⁻¹⁵.
- **Off-shell terms:** terms with a negative exponent, including the proto-graviton 2q̄⁻¹, contribute −37.4171553675 of the raw total. All m ≠ n terms, which is 23B's grouping, contribute −50.0372391080, matching 23B.

**The printed convention.** Integrating only the displayed truncated expansion gives:
- T14-2: −0.03718 (printed −0.0372), T14-3: 0.01906 (0.0191), T14-4: −0.06530 (−0.0653);
- T15-2 and T15-3: the same values as T14-2 and T14-3, matching their printed −0.0372 and 0.0191;
- T14-5: −0.05792 (printed −0.0580, off by 8.2×10⁻⁵).

Over the other rows, the full series misses by about 10⁻³. The printed values are therefore the truncated integral (an inference).

**Row 1 does not fit this convention.**
- Truncation gives −0.02980, which is 23B's −0.0298000729, and that misses the printed −0.0280 by 1.8×10⁻³, about 22 times the largest residual elsewhere.
- No subset of the ten displayed terms, and no sign flip of up to three of them, gives −0.0280.
- T15-1 prints the same −0.0280 with the same expansion.

The row-1 value is most likely a misprint copied to T15-1.

**Sign.** The sign of Λ is negative in every evaluation: full series, truncation and print. With Λ ≠ 0 of either sign the dilaton conclusion of Task 5 holds anyway.

**Verdict (Task 4):** 23B's value is CONFIRMED. The gap is a paper-side convention and misprint issue, so MAJOR is downgraded to MINOR. The sign is robust.

**MINOR A-M2. 23B's vacuum-energy mismatch.** 23B's number is right and its off-shell share is reproduced. The mismatch with the print is not a defect of 23B's computation.

**MINOR N3. Printed Λ convention and the row-1 misprint.** The printed values follow the truncated displayed expansion: exact for 5 of 8 rows and within 8.2×10⁻⁵ for T14-5. Row 1 and T15-1 (−0.0280) fit neither this convention nor any simple variant.

### Task 5 — the dilaton classification

**Is KILL the right reading of the stop criterion?** At one loop the Einstein-frame potential is V = Λ(t) e^{4φ₄}, where t denotes the six marginal moduli. Therefore ∂V/∂φ₄ = 4V at every point of the marginal family, not only at the origin.

- A stationary point in φ₄ needs Λ(t) = 0. There V vanishes identically in φ₄, so the dilaton is flat and its Hessian is zero.
- With Λ(t) < 0 the dilaton runs to strong coupling, and with Λ(t) > 0 it runs to weak coupling.
- The one-loop potential is explicit and closed. Its dilaton derivative is strictly signed throughout the perturbative patch: wherever corrections satisfy |∂_φ ΔV| < 4|Λ₁| e^{4φ₄}, which is the defining condition of the controlled patch.

23B's "KILL in the one-loop origin patch, corrected potential OPEN" is therefore the correct reading. HOLD would need a computable ingredient inside the controlled regime, and there is none:

- **Genus two.** A term C₂ e^{6φ₄} balances at g² = 2|Λ₁|/(3C₂), with C₂/M⁴ ≥ 2.10 for g ≤ 0.1. That is 67 times |Λ₁|, with the two loop orders comparable at the balance point. Such a balance sits at the edge of the perturbative patch by construction. The two-loop amplitude is not computable here, because of the dilaton tadpole and the Fischler–Susskind shift.
- **FI term.** All U(1) traces over massless Weyl fermions vanish, in all eight rows. There is no anomalous U(1) and no D-term uplift.
- **Hidden condensation.** Each hidden SU(2) has b₀ = −4 in rows T14-1, T15-1 and T15-2, and −4/3 in T15-3, so none is asymptotically free. Rows 2–5 have hidden SO(8)², which would need a separate threshold analysis.
- **Super no-scale.** a₀₀ = 296 ≠ 0. In 2,000 random matrices, 10 of the 1,890 N=0 tachyon-free ones have a₀₀ = 0, all with net ±4. Even that corner fails C2.
- **The six directions.** They multiply Λ(t) but cannot create a dilaton minimum at one loop, by the identity above.

**Opinion requested by the brief, on whether non-SUSY heterotic models with Λ ≠ 0 at one loop belong in the ranked routes.** The premise decision stays with the user. The evidence says the one-loop runaway is generic: ∂V/∂φ = 4V holds for any such model, not only this one. Stabilization then rests on ingredients that are not computable in the current framework (higher genus with tadpoles; Banks–Zaks-type balancing, arXiv:2412.01914, which needs special spectra). In this sub-family, every computable candidate is absent. I would rank such models below routes with a computable stabilizer. They remain useful as exactly solvable controls for spectra and charge lattices.

**Verdict (Task 5):** 23B's scoped KILL is upheld, not HOLD. The corrected potential is OPEN.

**VERIFIED_PASS A-V4. 23B's signed dilaton derivative.** V = Λ₁ e^{4φ₄} with Λ₁ < 0 in every evaluation, so ∂V/∂φ₄ < 0 throughout the one-loop patch.

**OPEN A-O1. 23B's balancing terms.** Confirmed open. FI traces are 0, b₀ = −4 and a₀₀ = 296, and a genus-two balance needs C₂/M⁴ ≥ 2.10, which is not computable here.

**OPEN N6. The super no-scale corner of the basis.** 10 of 2,000 random matrices are N=0, tachyon-free and have a₀₀ = 0, all with net ±4. Their full potential is not computed, and none can satisfy C2.

### Task 6 — C4 and Yukawas

My lattice code is independent of 23B's: Hermite form, Smith form and charge vectors in a 19-unit right Cartan frame. Only 23B's lattice data is used as input.

- **Rank-7 Smith.** The maximal neutral VEV set equals 23B's. Its span has rank 7 with Smith factors (1,1,1,1,1,1,1). This holds both in 23B's 512-sector lattice and in the lattice spanned by massless weights, which has index 2 in 23B's. The remaining Cartan rank is 12.
- **Witnesses.** The QQQL and uᶜuᶜdᶜeᶜ component charge sums vanish in all 19 coordinates (Lean witnesses).
- **Baryon number.** The PS vector currents join quark to lepton (leptoquarks) or a fermion to itself (Cartan and SU(2)_R), so tree gauge exchange conserves B. Scalar exchange is a separate question.
- **Yukawa bound.**
  - Bidoublet × b_i × b_i passes the sector-sum and right-Cartan test only for i = j.
  - Each bidoublet charge class supports exactly one flavor entry: rank 1 per class.
  - The full block over all bidoublets has rank 2 in each b_i, because of the two copies.
  - The six non-PS charge sums vanish (Lean yukawa).

**Verdict (Task 6):** VERIFIED. Tiers A and B are OPEN.

**VERIFIED_PASS A-V5. 23B's rank-7 Smith computation.** Reproduced in 23B's lattice and in an independently built massless lattice, with Cartan rank 12.

**VERIFIED_PASS A-m1. 23B's baryon-number argument and witnesses.** The gauge-vertex argument holds and both charge sums vanish. The finding records a verified result, not a defect.

**OPEN A-O2. 23B's C4 tiers.** There is still no stabilized PS-breaking vacuum, no masses and no rates. The charge witnesses are not amplitudes.

**OPEN A-O3. 23B's Yukawa rank.** The rank-one-per-charge-class support is reproduced. The physical Yukawa rank needs correlators and the Higgs mass eigenstates.

### Task 7 — hygiene

**23B replay** (scratch clone of a1c112b with the brief's environment):
- pytest: 67 passed;
- Lean: 7 theorems, compiled;
- mutations: all 3 live;
- the handoff field families [6,6] is checked by a test.

**Cited arXiv IDs.** All six resolve through alphaXiv to the cited content:
- 2604.07950 (the source);
- 2310.10438 (Florakis–Rizos, free fermions to orbifolds);
- 2312.13847 (Borsato, current–current deformations, Chaudhuri–Schwartz criterion);
- 2408.03928 (Basaad et al., Eq. 5.1 normalization; p. 13 neutral states);
- 2302.10075 (Diaz Avalos et al., FI D-term in non-SUSY orbifolds);
- 2412.01914 (Abel–Basile–Matyas, Banks–Zaks stabilization).

**This folder.** The handoff is rebuilt from x23b_results.json, and each of its leaves is mutated in a test. The Lean input block is regenerated from Python and compared byte for byte, and five live mutations are run. JSON is strict and the scans for control bytes and the banned token are clean.

**One process breach.** An earlier reproduce run that I had stopped left its Python child alive. For about 75 seconds it overlapped with the restarted run, two compute processes against the brief's one-process rule, before I killed it. Load stayed below 9.

**Verdict (Task 7):** PASS.

**MINOR N4. 23B's severity labels.** 23B's m1 is labelled MINOR but records a verified positive result, so it is relabelled VERIFIED_PASS. With the M2 regrade, 23B's tally becomes 1 CRITICAL, 1 MAJOR, 1 MINOR, 6 VERIFIED_PASS, 3 OPEN.

**VERIFIED_PASS N8. 23B's suite, Lean and citations.** 67 passed, 7 theorems, 3 live mutations, families tested, and all cited IDs verified.

## Per-23B-finding grades

| 23B finding | 23B label | X23B grade | Basis |
|---|---|---|---|
| V1 transcription and reachability | VERIFIED_PASS | VERIFIED_PASS | Own transcription equal; orientation fixed by Z |
| V2 modular arithmetic and tachyons | VERIFIED_PASS | VERIFIED_PASS | 495 fourfold, 512 group elements, no tachyon in 8 rows |
| C1 six chiral families | CRITICAL | CRITICAL | Confirmed; extended to the whole basis (N1) |
| V3 spectrum | VERIFIED_PASS | VERIFIED_PASS | 51 vectors, 824/528, algebra equal |
| M1 six neutral deformations | MAJOR | MAJOR | Confirmed, basis-wide |
| M2 printed energy mismatch | MAJOR | MINOR | Value right; gap is paper-side (N3) |
| V4 signed leading derivative | VERIFIED_PASS | VERIFIED_PASS | Holds for every marginal-moduli value |
| O1 balancing terms | OPEN | OPEN | No computable ingredient |
| V5 Smith calculation | VERIFIED_PASS | VERIFIED_PASS | Two lattices, Smith 1⁷ |
| m1 PS gauge exchange conserves B | MINOR | VERIFIED_PASS | Verified result, not a defect (N4) |
| O2 C4 tiers | OPEN | OPEN | No stabilized vacuum |
| O3 Yukawa rank | OPEN | OPEN | Support bound reproduced |

## Route recommendation

**KILL** for the asymmetric heterotic Class 3 control as a C2 candidate, for every GGSO matrix of the Eq. (11.5) basis. There is no HOLD computation: the obstruction is a phase-independent rank statement. Changing the matrix cannot help; only a different basis could, for example one with three degeneracy-reducing vectors per b_i in the sense of the paper's Eq. (6.17), and that would be a new track.

**Strike.** This is a certified structural obstruction in a narrow sub-family. I recommend banking one strike against the Eq. (11.5) Class 3 sub-family under the two-strikes rule. The orchestrator decides.

**Use as a control.** The models stay useful as exactly solvable non-SUSY controls (spectra, charge lattices, one-loop Λ).

## Certified results

Lean 4.36, pure Init: X23B.lean has 11 theorems, all by `decide` except no_three (`omega`). Its input block is regenerated from Python and checked byte for byte. It covers only the following finite arithmetic:

- rank6_bi: per-b_i restricted F₂-rank 6 over 24 periodic reals, with explicit independent rows and XOR dependencies;
- rank7_eq11_1: rank 7 for Eq. (11.1);
- internal_rank: internal rank 5 (Eq. 11.5) against 6 (Eq. 11.1);
- weight_multiplicity and multiplicity: 2⁶⁻⁵ = 2, 2¹²⁻⁶ = 64 = 2×32, 2¹²⁻⁷ = 32;
- delta_restricted: δ = α+β+γ on every b_i set, and α+β+γ+δ = z₁;
- no_three: three even sector indices never sum to ±3;
- witnesses: the QQQL and uᶜuᶜdᶜeᶜ charge sums;
- yukawa: the six Yukawa charge sums;
- counts_match: N_B − N_F = a₀₀ for all eight rows;
- scan_even: the scan histogram is even and totals 5,000.

**Exact in Python (integer and rational arithmetic), not in Lean:**
- the complex-pair condition;
- every projection and spectrum;
- the q-expansions, compared with print;
- the Smith and Hermite forms;
- the even-multiplicity lemma, a short representation-theory argument whose two inputs are certified.

## Numerical results

- **Λ/M⁴ for every row:** fundamental-domain quadrature (mpmath strip and cusp, Gauss–Legendre cross-check). This is not interval-certified.
- **Convergence estimate:** the change between coefficient cuts 9 and 10 is 8×10⁻¹⁵.
- **Display-truncation residuals and the row-1 subset search:** numerical values compared at four decimals.
- **Random scans:** 5,000 and 2,000 samples of consistent matrices (seeds in x23b_results.json). These are evidence, not proof. The basis-wide claim rests on the lemma, not on the scans.

## Honest Open Limits

- **The even-multiplicity lemma.** Its arithmetic inputs are certified: internal rank 5 is in Lean, and the complex-pair condition is checked exactly in Python. The step from those inputs to uniform eigenspace dimension is a standard trace argument written in this report, not a Lean proof. It assumes the free-fermionic projection rule as implemented in ffcore.py.
- **Λ values:** numerical quadrature, not interval enclosures. The reading of −0.0280 as a misprint is an inference: no author code was available.
- **The six marginal directions:** their one-loop masses and Hessian are not computed. Tree-level marginality is not stabilization or destabilization.
- **The dilaton:** genus-two, non-perturbative and tadpole-shifted contributions are not computed. The KILL is scoped to the one-loop perturbative patch, and the corrected potential is OPEN.
- **Hidden SO(8)² rows:** their hidden beta functions and condensation were not analysed.
- **C4:** the Smith and witness results are charge arithmetic only. No vacuum, masses, amplitudes or rates were derived. Tiers A and B are OPEN.
- **C3 and C5:** not addressed. Nothing here bears on Link 1, 2 or 4. Nothing here is a statement about full gravitational consistency.
- **Compute and process:** the core-hour figure is an estimate, and one process overlap of about 75 seconds occurred.
