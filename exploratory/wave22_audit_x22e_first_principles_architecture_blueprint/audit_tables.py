"""Single source for findings.tsv, decisions.tsv, literature.tsv and verdicts_22e.tsv (audit X22E)."""
import csv
from pathlib import Path

FOLDER = Path(__file__).resolve().parent

FINDING_FIELDS = ["id", "severity", "target_22e", "probe", "kind", "summary"]
FINDINGS = [
    ("A01", "VERIFIED_PASS", "V01", "1", "certified",
     "Rubric frozen at 0f00834 before amendments 629e42d and 51925d6 and before scoring 3cbcee3; rubric.json, "
     "rubric_reachability.py and its test have empty diffs after the freeze; c3c4dca is not an ancestor. An "
     "independent scorer reproduces all 20 scores, ranks and eligibilities (0 mismatches); top six 17,17,16,13,12,12 "
     "and extrema 75/-62 are Lean-checked."),
    ("A02", "MINOR", "V01", "1", "certified",
     "The frozen reachability sort test does not exercise eligibility dominance or the C4/id tie-breaks: the two "
     "synthetic rows differ in both eligibility and score, so sorting by score alone gives the same order."),
    ("A03", "MINOR", "V02", "1", "judgment",
     "Post-freeze change to the frozen EFT screen: pillar1/rge.py was edited in the results commit 3cbcee3 to add "
     "degenerate ino finite thresholds, moving the all-heavy headline from 3.20e10 to 9.46e10 GeV (x2.95). The "
     "physics is correct (1407.4081 degenerate ino threshold) and amendments.md discloses it, but it was not a "
     "separate pre-result commit."),
    ("A04", "VERIFIED_PASS", "V02;M01", "2", "numerical",
     "Independent two-loop run at 22E inputs (172.57, 0.1180, 125.10, MW 80.384), tan beta = 1: all-heavy "
     "9.4576e10 GeV (22E 9.4583e10, 0.007%); split 1.2121e8 GeV (22E 1.2046e8); without the two-loop stop term "
     "1.2043e8 (0.03%), so 22E omits that term at a 0.6% cost. SM quartic zero 2.64e10 GeV and the tan beta "
     "table (1.5, 2, 3) reproduce."),
    ("A05", "MINOR", "V02", "2", "numerical",
     "The headline carries no band. m_t +-0.58 GeV gives all-heavy 1.41e10 to 1.31e12 GeV (slope -1.86 dex/GeV) and "
     "split 6.70e7 to 2.30e8 (-0.46 dex/GeV); alpha_s +-0.0009 gives 3.07e10 to 3.73e11; three-loop SM running "
     "gives 1.41e11 (+49%); m_h = 125.10 is the PDG 2020 value, PDG 2024 125.20 gives 1.16e11 (two-loop) and "
     "1.76e11 (three-loop). The all-heavy tan beta = 1 scale is known to about one decade."),
    ("A06", "MINOR", "M01", "2;5", "numerical",
     "The split benchmark's common 1 TeV gluino is experimentally excluded: at M_S = 1.21e8 GeV the gluino lifetime "
     "is about 8.6e-4 s (c tau about 259 km, hep-ph/0506214 Eq. 63, N = 1), detector-stable, and ATLAS 2502.06694 "
     "excludes detector-stable gluino R-hadrons below 2.20 TeV. Moving all inos to 2.3 TeV shifts the split scale "
     "to 1.252e8 GeV (+3.3%); the headline survives."),
    ("A07", "VERIFIED_PASS", "M01", "2", "numerical",
     "Unification statements reproduce: all-heavy M12 = 5.58e13 GeV, delta3 = -3.79 (9.8% of 1/alpha = 38.7); split "
     "M12 = 1.498e16 GeV, delta3 = -0.331 (1.13% of 29.34); the 1e9 GeV rows (2.26e14/-2.80, 1.466e16/-0.416) "
     "and the 4.6 inverse-coupling shift reproduce."),
    ("A08", "MINOR", "M01;M05", "5", "numerical",
     "Derived d = 6 statements missed. Reading the all-heavy benchmark as a 4D GUT (X at M12 = 5.6e13 GeV, "
     "1/alpha = 38.7) gives tau(e+ pi0) of 0.85e27 to 2.6e27 yr, excluded by Super-K by about 7 orders (Super-K needs "
     "M_X >= 4.3e15 GeV at alpha = 1/25, A = 2.5). The split unification point gives 2.5e36 to 7.8e36 yr, 40 to 120 "
     "times beyond the Hyper-K 3 sigma design reach 6.3e34 yr: not a 2026-2035 falsifier."),
    ("A09", "VERIFIED_PASS", "C01", "2", "certified",
     "BHOP heavy-squark arithmetic matches erratum 40: ratio 461.5 at 3 TeV, unity at 64.45 TeV (Lean bracket "
     "64.44-64.46), about 6 TeV for ratio 4, 4.15e-9 at 1e9 GeV; at the matched scales the single-exchange ratio is "
     "4.6e-13 (9.46e10 GeV) and 2.8e-7 (1.21e8 GeV). The tier A obstruction is algebraic and scale-independent. "
     "The CRITICAL label restates erratum 40 and is not a new strike."),
    ("A10", "VERIFIED_PASS", "M02", "2", "judgment",
     "The EFT-based C4 option is stated correctly as a user decision, stricter than 'heavy sfermions solve proton "
     "decay', with LSP and tuning costs (m_h^2/M_S^2 = 1.6e-14 to 1.6e-22) disclosed. It should cite erratum 36's "
     "C4 definition next to decision O56."),
    ("A11", "VERIFIED_PASS", "V04", "3", "literature",
     "Starting point 1 is transcribed correctly: 1404.2767 Eq. (4.20) lists L1..L5 = (-1,0,0,1), (-1,-3,2,2), "
     "(0,1,-1,0), (1,1,0,-2), (1,1,-1,-1), identical to 22E's preflight; c2(TX) = (24,24,24,24) (Eq. 4.3) and "
     "c2(V) = (24,8,20,12) (Eq. 4.11) give (0,16,4,12); the Z2xZ2 generators (Eq. 5.1), monad map (4.9) and "
     "equivariant structures (5.11-5.12) are printed, so the data suffice to start."),
    ("A12", "MAJOR", "V06;ranking", "4", "judgment",
     "CICY-GS is not a structurally new handle. The tetra-quadric is CICY 7862 and the 1404.2767 model is exactly "
     "22B's BCL-V0/BCL-NA; 22B's M1 (massless U(1)_theta behind every tier A PASS) and M3 (BCL-NA Z5 remnant, "
     "matter parity not exact, Lean) are the outcomes of the Green-Schwarz/VEV remnant mechanism. The blueprint "
     "itself defers construction to an unnamed 'structurally new' mechanism. Without the +2 bonus the score is 15; if "
     "X22B confirms M1/M3 (C4 obstructed in scope, strike 1, structural stop) it is -9 and ineligible."),
    ("A13", "MINOR", "O04;blueprint-2", "3", "literature",
     "2604.07950: Table 14 row 1 is the right matrix for Lambda/M^4 = -0.0280, but the paper's explicit three-family "
     "walkthrough (Sec. 11.3, Eq. 11.14) uses Table 14 row 2 (-0.0372), and Table 15 row 1 (triplet-free subset) "
     "prints a second, independent -0.0280 representative with the same partition function. The starting point "
     "should name all three. 23B's unaudited six-family result on row 1 makes a misprint or non-representative "
     "row plausible (erratum 4)."),
    ("A14", "MAJOR", "O04;M03;ranking", "4", "judgment",
     "Asymmetric-Het's C1 'plausible' contradicts 22E's own M03, which grades SO16 and the non-SUSY orientifold C1 "
     "'obstructed' because a single nonzero one-loop source has no finite dilaton stationary point. The marked "
     "Class 3 N=0 control has no geometric moduli, one nonzero term Lambda = -0.0280 M^4, and the source says the "
     "dilaton typically runs away (Lambda < 0 pulls it to strong coupling). A stabilized dilaton would still leave "
     "an AdS vacuum with |Lambda| about 3e-2 M_s^4. Consistent grading gives score 1 (C1 obstructed) or 13 (C1 "
     "open)."),
    ("A15", "VERIFIED_PASS", "V04", "3", "literature",
     "Starting point 3 is transcribed correctly: 2106.11964 Table 3 gives (h21,h11) = (52,4), chi = -96; Eq. (4.1) "
     "I3 = 4(Db^3+D2^3+D3^3+D4^3); Eq. (4.2) c2 = 10Db^2+D2^2+D3^2+D4^2; D5 = 2Db-D2-D3-D4 with D5^3 = 20 and "
     "chi(O7) = 88; Eq. (4.15) B = -D3/2-D4/2+Db/2; Eq. (4.18) flux; Eq. (4.30) Q_D3 = -(48+16n2-16n2^2); +8 "
     "for large Model I gives 40 or 8. h12_minus = 45."),
    ("A16", "MAJOR", "V05;O03;blueprint-3", "3;4;6", "literature",
     "The dP5 track needs corrections before GO. (a) 2106.11964 Table 4 Minkowski points need |W0|/|A| = 3.6e-6 to "
     "2.9e-9 at g_s = 0.1 and volume 116-189 (numerical, not parametric, control), but the IIB pipeline enumerates "
     "small flux coefficients cut at the first 1e5 by norm. It is unlikely to hit exponentially small W0 and, never "
     "exhausting the space, cannot certify a STOP. (b) The paper asserts no E3-D7 non-chiral zero modes only "
     "'generically' (footnote 21); 23C (unaudited) reports Ext1 = Ext2 = 8, which must be settled first. (c) The "
     "Sp(1) branch (Eq. 4.39, 176 or 272 minus 16 m2^2 units) is the tadpole fallback. (d) Two-loop unification "
     "of the left-right quiver is not automatic. (e) The 32-100 core-hours are construction-side under 70/30 but "
     "exceed the pre-flight cap."),
    ("A17", "VERIFIED_PASS", "O05;V05", "6", "certified",
     "Modal arithmetic holds: 16 x 7.85 + 16 x 5.06 + 8 x 38.15 = 511.76 USD (per-job rounding; the unrounded "
     "total is 511.80). Every job is <= 250 USD and the total <= 1000 USD; each pipeline has a CPU pre-flight "
     "(8, 8, 6 core-hours); the 0.3%, 0.2% and 10% probabilities are labelled subjective estimates with reasons. "
     "Rates match Modal list prices as recalled (page not re-fetched)."),
    ("A18", "MAJOR", "ranking", "5", "literature",
     "Missed architecture: the heterotic orbifold MSSM with an anomaly-free Z4^R (1009.0905; explicit Z2xZ2 model "
     "1012.4574 with exact MSSM spectrum, Z4^R forbidding mu and dimension-4/5 proton operators perturbatively, exact "
     "Z2 matter parity, most moduli fixed; mini-landscape 0708.2691; orbifolder 1110.5229). Under the frozen rubric "
     "and conservative grades it scores 18, above every 22E row."),
    ("A19", "MINOR", "M05", "5", "literature",
     "Missed conditional falsifier for the dP5/LVS route: volume-modulus decay to its axion gives Delta N_eff = 1.56 "
     "to 1.74 for Z = 1 with only Higgs channels (1208.3562); 2106.11964 Sec. 6 names axionic dark radiation as a "
     "signature. This becomes a derived CMB test once the visible-sector couplings are computed."),
    ("A20", "VERIFIED_PASS", "hygiene", "7", "certified",
     "22E hygiene reproduces: pytest 138 passed, 0 failed/skipped/warnings; Lean 7 theorems, 0 warnings, no axioms, "
     "3 live mutations; reproduce.py byte-identical; every handoff field covered by a test."),
    ("A21", "OPEN", "O01;O04;O03", "3;4", "judgment",
     "Pending audits decide three points: X22B (whether CICY-GS takes a strike), X23B (the Table 14 row 1 "
     "six-family conflict and the GGSO consistency check, not rerun here) and X23C (dP5 E3 charged zero modes, "
     "1312.0014 control)."),
]

VERDICT_FIELDS = ["finding_22e", "label_22e", "audit_verdict", "evidence"]
VERDICTS_22E = [
    ("V01", "VERIFIED_PASS", "VERIFIED_PASS", "A01; caveat A02"),
    ("V02", "VERIFIED_PASS", "VERIFIED_PASS", "A04; band and inputs A05; freeze A03"),
    ("M01", "MAJOR", "VERIFIED_PASS", "A04 A07; one-loop truncation above 1 TeV moves split to 3.97e7 (x0.33); A06"),
    ("C01", "CRITICAL", "VERIFIED_PASS", "A09; restates erratum 40, no new strike"),
    ("O01", "OPEN", "OPEN", "concur; depends on X22B and 22D"),
    ("M02", "MAJOR", "VERIFIED_PASS", "A10"),
    ("M03", "MAJOR", "VERIFIED_PASS", "argument correct; not applied to asymmetric-Het (A14)"),
    ("V03", "VERIFIED_PASS", "VERIFIED_PASS", "Lean flipped_anomalies: k_Y = 5/3 and three anomaly sums"),
    ("O02", "OPEN", "OPEN", "concur"),
    ("V04", "VERIFIED_PASS", "VERIFIED_PASS", "A11 A15; Lean dp5_capacity, dp5_intersections, tetra_c1_c2"),
    ("M04", "MAJOR", "VERIFIED_PASS", "LVS structure correct; plan corrections in A16"),
    ("O03", "OPEN", "OPEN", "concur; 1312.0014 Table 2 values not re-read here"),
    ("O04", "OPEN", "MAJOR", "facts concur; its CONDITIONAL grading is inconsistent with M03 (A14)"),
    ("V05", "VERIFIED_PASS", "MINOR", "IIB flux window cut at 1e5 cannot certify STOP or reach small W0 (A16)"),
    ("O05", "OPEN", "VERIFIED_PASS", "A17"),
    ("M05", "MAJOR", "VERIFIED_PASS", "zero derived >5 sigma tests confirmed; additions A06 A08 A19 do not change it"),
    ("V06", "VERIFIED_PASS", "MAJOR", "two of three starts are not distinct positive construction (A12 A14)"),
    ("m01", "MINOR", "VERIFIED_PASS", "1407.4081 authors Bagnaschi, Giudice, Slavich, Strumia confirmed"),
]

DECISION_FIELDS = ["id", "decision", "reason"]
DECISIONS = [
    ("D01", "Three input sets: 22E's frozen (172.57, 0.1180, 125.10, 80.384); PDG 2024 as recalled "
     "(172.57, 0.1180, 125.20, 80.3692); BGSS 2014 (173.34, 0.1184, 125.15, 80.384)",
     "Reproduce 22E exactly, test input drift, and calibrate against the 1407.4081 published scales."),
    ("D02", "Weak-scale matching by the 1307.3536 affine fits at mu = M_t; SM running at two loops "
     "(three loops as a variant), g3 at four loops",
     "Same convention as 22E, so differences isolate the high-scale side."),
    ("D03", "Quartic boundary in the 1407.4081 convention (lambda_BGSS = 2 lambda_SM), halved before use",
     "1407.4081, 1108.6077 and hep-ph/0406088 normalize V with lambda|H|^4 / 2."),
    ("D04", "Split running: Giudice-Romanino two-loop gauge matrices, one-loop split Yukawa/ino/quartic terms "
     "plus SM two-loop yt and lambda pieces (hybrid)",
     "Matches 22E's stated scheme; the full two-loop split RGEs (1108.6077) are not reimplemented. "
     "The truncation variant measures the sensitivity."),
    ("D05", "Split ino couplings solved by three multiplicative passes then scipy root (hybr, xtol 1e-13), "
     "residual required below 1e-10",
     "The plain fixed point converges linearly (rate about 0.37 at 1e12 GeV)."),
    ("D06", "Gluino-limit variant: all inos degenerate at 2.3 TeV",
     "The code supports one common ino mass; this brackets the gluino-only shift from above."),
    ("D07", "Gluino lifetime from hep-ph/0506214 Eq. (63) with N = 1",
     "N is of order one in that paper (Fig. 5); the conclusion needs only a factor-of-1e3 margin."),
    ("D08", "d = 6 rate: SU(5)-type X,Y exchange with W0 = 0.131 GeV^2, |V_ud| = 0.974, A from 2 to 3.5, "
     "alpha_GUT = alpha_1(M12)",
     "Order-of-magnitude illustration only, as in 22E's own proton.py."),
    ("D09", "Rescoring inputs are byte copies of 22E's architecture_inputs.json, architectures.tsv and rubric.json "
     "from commit 3cbcee3 (sha256 e3827ef0..., f12171a5..., abefbb6a...)",
     "Probe 1 checks 22E's arithmetic, not its grades; the copies carry provenance."),
    ("D10", "Re-grades applied as named scenarios with overrides only on CICY-GS and asymmetric-Het, plus one "
     "added row",
     "Keep the audit's judgment separable from the frozen rubric."),
    ("D11", "Het-orbifold-Z4R graded conservatively: C1 open, C2 plausible, C3 open, C4 plausible, C5 open, "
     "8 CPU core-hours, 0 USD, new handle",
     "Published claims are not replayed here (erratum 4), so nothing is graded demonstrated."),
    ("D12", "GGSO modular-consistency replay of 2604.07950 Tables 14-15 not run",
     "X23B is dispatched on exactly this check; this audit only reads the tables."),
    ("D13", "Modal list prices taken as recalled (0.04716 USD per core-hour, 0.007992 USD per GiB-hour, "
     "2.0988 USD per A100-40GB hour)",
     "Only arithmetic consistency is audited; no remote calls."),
    ("D14", "Handoff validated by equality with a deterministic rebuild from the scripts' outputs, and each leaf "
     "field mutated in tests",
     "X16A found handoff fields escaping detection; equality covers every field."),
    ("D15", "Load guard: start heavy jobs only when the 1-minute load is <= 16; one process, two threads",
     "Brief light-load rule; the maximum load seen was about 9."),
    ("D16", "Lean scope: integer identities only, by decide, pure Init",
     "Scores, costs, tadpole, Chern sums, brackets and anomaly sums are exact integers."),
]

LIT_FIELDS = ["id", "authors_or_group", "checked_via_alphaxiv", "locator", "used_for"]
LITERATURE = [
    ("1404.2767", "Buchbinder, Constantin, Lukas", "full text", "Eqs. (4.3), (4.11), (4.20), (5.1)",
     "Starting point 1 bundles and Chern data (A11)"),
    ("2604.07950", "Detraux, Faraggi, Percival", "full text", "Sec. 11, Tables 13-15, Eq. (11.14)",
     "Starting point 2 matrices and Lambda values (A13, A14)"),
    ("2106.11964", "Cicoli, Garcia Etxebarria, Quevedo, Schachner, Shukla, Valandro", "full text",
     "Table 3, Eqs. (4.1), (4.2), (4.15)-(4.18), (4.30), (4.39), Table 4, Sec. 6",
     "Starting point 3 and its corrections (A15, A16)"),
    ("1312.0014", "Cicoli et al.", "abstract and role", "dP6 flux solution", "Solver control named by 22E"),
    ("1307.3536", "Buttazzo et al.", "full text", "Eqs. 55, 57-60, App. B", "Weak-scale matching and SM betas"),
    ("1407.4081", "Bagnaschi, Giudice, Slavich, Strumia", "full text", "Eqs. 8-14, 25-26, 35-36",
     "High-scale and split thresholds; author list (m01)"),
    ("hep-ph/0406088", "Giudice, Romanino", "full text", "App. B, Eq. 68", "Split gauge matrices and betas"),
    ("1108.6077", "Giudice, Strumia", "full text", "split RGEs, App. A", "Full two-loop split reference"),
    ("hep-ph/0506214", "Gambino, Giudice, Slavich", "full text", "Eq. (63), Fig. 2",
     "Gluino lifetime in split SUSY (A06)"),
    ("2502.06694", "ATLAS", "full text", "Sec. 6.3, Fig. 14", "Gluino R-hadron limit 2.20-2.27 TeV (A06)"),
    ("1009.0905", "Lee, Raby, Ratz, Ross, Schieren, Schmidt-Hoberg, Vaudrevange", "full text",
     "abstract, Secs. 2-4", "Unique anomaly-free Z4^R (A18)"),
    ("1012.4574", "Kappl, Petersen, Raby, Ratz, Schieren, Vaudrevange", "full text", "abstract, model sections",
     "Explicit Z2xZ2 orbifold MSSM with Z4^R (A18)"),
    ("0708.2691", "Lebedev et al.", "full text", "abstract, R-parity section", "Mini-landscape context (A18)"),
    ("1110.5229", "Nilles, Ramos-Sanchez, Vaudrevange, Wingerter", "full text", "abstract",
     "Orbifolder tool for a replay pre-flight (A18)"),
    ("1208.3562", "Cicoli, Conlon, Quevedo", "full text", "abstract, results", "LVS dark radiation (A19)"),
]


def write_tsv(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def tally():
    out = {k: 0 for k in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")}
    for row in FINDINGS:
        out[row[1]] += 1
    return out


def main():
    write_tsv(FOLDER / "findings.tsv", FINDING_FIELDS, FINDINGS)
    write_tsv(FOLDER / "verdicts_22e.tsv", VERDICT_FIELDS, VERDICTS_22E)
    write_tsv(FOLDER / "decisions.tsv", DECISION_FIELDS, DECISIONS)
    write_tsv(FOLDER / "literature.tsv", LIT_FIELDS, LITERATURE)


if __name__ == "__main__":
    main()
