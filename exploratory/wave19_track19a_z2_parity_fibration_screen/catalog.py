"""Wave 19 Track 19A: the Z2 (and Z_n containing Z2) matter-parity catalog with the
S1 / S2 / S3 outcome of every entry (own code; numbers are injected from the
computed results by reproduce.py, text fields carry the provenance)."""

FIELDS = ("id", "name", "label", "hypercharge_breaking", "fiber_or_top", "coefficient_classes",
          "height_pairing", "stack_divisors", "discrete_charges", "sources", "S1", "S1_detail",
          "S2", "S2_detail", "S3", "S3_detail", "status")


def build(n):
    """n: dict of computed headline numbers (strings)."""
    E = []

    def add(**kw):
        row = {k: kw.get(k, "") for k in FIELDS}
        E.append(row)

    add(id="C01", name="F2 + SU(2)xSU(3) tops, class (i): SU(2) top parallel to an SU(3) leg "
                       "(8 combinations incl. Y31 = 1807.01320 sec. 3 and Y32 = Table 4.1)",
        label="SM-direct", hypercharge_breaking="none (SM gauge group directly; U(1) from F2 rational sections)",
        fiber_or_top="F2 = P1xP1 (U(1)xZ2); SU(2) top {0,u} with u axis-parallel; SU(3) top a right unit triangle; "
                     "one D4 x translation orbit, Y32 = Y31 under m1 -> -m1, S9(Y31) = 2Kbar - S9(Y32) - W2",
        coefficient_classes="[d_m] = Kbar + m1(Kbar-S9) + m2(Kbar-S7) - ord_Q2(m) W2 - ord_Q3(m) W3 "
                            "(Y31: 1807.01320 eq:coefficients_F2_classes_top3x1; Y32: Table 4.1; both re-derived)",
        height_pairing="b = 2Kbar - W2/2 - 2W3/3 for all 8 (recomputed by blow-up push-forward)",
        stack_divisors="SU(2) on W2, SU(3) on W3",
        discrete_charges="geometric Z2 of F2: M2 (Y31; matter odd, Higgs even) or M1 (Y32) -- cited 1807.01320 "
                         "Tables 2.1/3.2; U(1): doublets +-1/2, 3-rep {1/3,-2/3} (up to sign), (3,2) +-1/6 (recomputed)",
        sources="1807.01320; 1408.4808",
        S1="FAIL", S1_detail=f"min alpha1^-1/alpha2^-1 = {n['class_i_ratio']} (sharp LP vertex; Farkas pair d_m + d_-m), "
                             f"needs vK* = 1 < vK_min = 3/2; Y31 slice S7=S9=Kbar: {n['y31_slice_ratio']}; "
                             "formal QSM-like limit gives sin^2 = 3/8",
        S2="PASS", S2_detail="M1 and M2 forbid LQd, LLe, udd and L Hu, keep Yukawas and mu, separate H_d from L; "
                             "Z2 is geometric (no VEV needed); lepton/baryon parities fail",
        S3="not required (S1 fail)", S3_detail="X18A: Y31 on Sage 410 (W2,W3)=(D4,D6), S7=S9=Kbar OBSTRUCTED "
                                               "(toric witnesses certify x not in H^4(Y,Z))",
        status="KILL-candidate (tree-level no-go)")

    add(id="C02", name="F2 + SU(2)xSU(3) tops, class (ii): SU(2) top parallel to the SU(3) hypotenuse (4 combinations)",
        label="SM-direct (attempted)", hypercharge_breaking="none",
        fiber_or_top="F2; SU(2) top {0,u} with u diagonal, parallel to the triangle hypotenuse",
        coefficient_classes="same formula as C01 with the class (ii) slices",
        height_pairing="b = 2Kbar - 2W3/3 (no W2 term; Cartan correction l in {0,-1})",
        stack_divisors="SU(2) on W2, SU(3) on W3",
        discrete_charges="doublets carry U(1) charge {0,+-1}; 3-rep {1/3,-2/3} (recomputed, all codim-2 splits)",
        sources="1807.01320 App. B (tops 2, 4); this work",
        S1="n/a (no SM hypercharge)", S1_detail=f"triplets force |lambda| = 1, then doublets have |Y| in {{0,1}}; "
                                                 f"formal lambda = 1/2: min ratio {n['class_ii_formal_half']} at vK_min = 2",
        S2="FAIL", S2_detail="no MSSM identification exists (no |Y| = 1/2 doublet at |lambda| = 1)",
        S3="not run", status="NO-SM")

    add(id="C03", name="F2 + SU(2)xSU(3) tops, class (iii): SU(2) top perpendicular to the SU(3) hypotenuse (4 combinations)",
        label="SM-direct (attempted)", hypercharge_breaking="none",
        fiber_or_top="F2; SU(2) top {0,u} with u diagonal, perpendicular to the hypotenuse",
        coefficient_classes="same formula as C01", height_pairing="b = 2Kbar - 2W3/3",
        stack_divisors="SU(2) on W2, SU(3) on W3",
        discrete_charges="doublets {0,+-1}; 3-rep {1/3,-2/3} (recomputed)", sources="1807.01320 App. B; this work",
        S1="n/a (no SM hypercharge)", S1_detail=f"formal lambda = 1/2: min ratio {n['class_iii_formal_half']} at vK_min = 3/2",
        S2="FAIL", S2_detail="no MSSM identification exists", S3="not run", status="NO-SM")

    add(id="C04", name="F5-type parent of class (i): d8 == 0 (corner monomial t^2 y^2 switched off)",
        label="SM-direct", hypercharge_breaking="none",
        fiber_or_top="F2 polygon + ray (1,-1) = F5 (U(1)_Y x U(1)'); Y31 tops (blow-up sequence re-validated)",
        coefficient_classes="C01 classes without d8",
        height_pairing="b_Y = 2Kbar - W2/2 - 2W3/3 (recomputed in the blown-up geometry; unchanged)",
        stack_divisors="W2 = W3 = Kbar at the unique unification point",
        discrete_charges="Z2 enhanced to U(1)' (Z2 = U(1)' mod 2 by the F5 -> F2 Higgsing); U(1)' charges not computed",
        sources="1408.4808 (F5 -> F2 Higgsing); this work",
        S1="PASS (exact, unique point)", S1_detail="ratio 1 iff (W2, W3, S7, S9) = (Kbar, Kbar, 2Kbar, 0); then "
                                                   "[d8] = -Kbar forces d8 == 0; sin^2 = 3/8; there [d1] = [d2] = [d3] = [d5] = [d9] = [d10] = 0, "
                                                   "so the Y31 u^c curve 3bar_1 = {w3} . {d1} (Y = -2/3) is empty and the "
                                                   "spectrum must be recomputed in the U(1)_Y x U(1)' model",
        S2="OPEN", S2_detail="no exact Z2: geometric Higgsing U(1)' -> Z2 restores d8 and the C01 no-go; "
                             "U(1)' itself forbids LQd, LLe, udd (odd mod 2) but may also charge Yukawas; "
                             "a Stueckelberg (flux) mass with Z2 remnant is the only escape",
        S3="not run", S3_detail="needs U(1)' charge table and a quantised three-family G4 with U(1)' Stueckelberg mass",
        status="OPEN, at risk (decisive Wave 20 candidate)")

    add(id="C05", name="Class (i) with d3 == 0 (corner monomial x^2 s^2 switched off)",
        label="SM-direct", hypercharge_breaking="none",
        fiber_or_top="F2 polygon + ray (-1,1) (F5-type); W3 top resequenced (f0,u) -> f2",
        coefficient_classes="C01 classes without d3", height_pairing="b_Y = 2Kbar - W2/2 - 2W3/3 (recomputed)",
        stack_divisors="SU(2) on W2, SU(3) on W3", discrete_charges="Z2 enhanced to U(1)'",
        sources="this work", S1="FAIL", S1_detail=f"min ratio {n['d3_off_ratio']} (LP without d3)",
        S2="OPEN", S3="not run", status="KILL-candidate (tree-level)")

    add(id="C06", name="Plain QSM (F11 fiber, all gauge divisors Kbar)", label="SM-direct (reference)",
        hypercharge_breaking="none", fiber_or_top="F11", coefficient_classes="1903.00009",
        height_pairing="alpha_1 = alpha_2 = alpha_3 at W2 = W3 = Kbar (cited); sin^2 = 3/8 at tree level", stack_divisors="Kbar",
        discrete_charges="none", sources="1903.00009; erratum 13",
        S1="PASS", S1_detail="tree ratio 1 (cited)", S2="FAIL",
        S2_detail="no discrete symmetry: LQd, LLe, udd, L Hu all allowed (erratum 13: C4 fails)",
        S3="n/a", status="reference")

    add(id="C07", name="(SU(3)xSU(2)xU(1))/Z6 general Weierstrass models", label="SM-direct",
        hypercharge_breaking="none", fiber_or_top="Weierstrass (non-toric) with U(1) of charges q <= 4",
        sources="1912.10991", discrete_charges="no Z2 factor (only Higgsed-U(1) remnants)",
        S1="not screened", S2="FAIL (no Z2)", S3="n/a", status="out of Z2 scope")

    add(id="G01", name="SU(5) x Z2, top tau_{4,1} over the P112 (polygon 4) fiber", label="GUT-derived",
        hypercharge_breaking="hypercharge flux c in ker(iota_*) on S (Wilson lines impossible on a simply connected S)",
        fiber_or_top="P112 quartic (bisection) with SU(5) top tau_{4,1}; Higgsed phase of an SU(5) x U(1) model "
                     "(charge-2 singlet VEV)",
        coefficient_classes="[b_j] = Kbar + (1-j)L, [c_k] = 2Kbar + (2-k)L, orders over S: b0 1, c0 3, c1..c4 2",
        height_pairing="n/a: SU(5) on S, alpha_1 = alpha_2 = alpha_3 = 1/vol(S) at tree level",
        stack_divisors="SU(5) on S", discrete_charges="10^(1), 5bar^(1), 1^(1) odd; Higgs 5^(0) even (R-parity)",
        sources="1408.6831 sec. 4; 1408.6448",
        S1="PASS (conditional)", S1_detail="tree ratio 1; hypercharge-flux splitting ~4-5% (0812.0248), ~1% with "
                                           "twisting (1303.3589), inside the MSSM two-loop tolerance (~3%) only for the latter",
        S2="PASS", S2_detail="R-parity: 10 5bar 5bar and 5bar 5H forbidden; Yukawas and mu allowed; H_d (even) != L (odd)",
        S3="OBSTRUCTED (hit bases)", S3_detail=f"{n['toric_S_count']} toric GUT divisors: ker iota_* = 0 (no hypercharge flux); "
                                              "every flat-compatible nef S is a fibre of a toric fibration with iota^* onto; "
                                              "P3: non-flat points for every allowed (s, L); generic flux D-T splitting obstructed",
        status="OBSTRUCTED on the tau_* hit bases; OPEN on non-toric or non-weak-Fano bases")

    add(id="G02", name="SU(5) x Z2, top tau_{4,3}", label="GUT-derived", hypercharge_breaking="hypercharge flux",
        fiber_or_top="P112 with tau_{4,3} (Higgsed SU(5) x U(1), 1408.6831 sec. 3.2)",
        discrete_charges="10^(0) even", sources="1408.6831 sec. 3.2",
        S1="PASS (conditional)", S2="FAIL", S2_detail="10 even: either H_d and L share parity or 10 5bar 5bar is allowed",
        S3="not run", status="FAIL S2")

    add(id="G03", name="SU(5) x Z2, top tau_{4,2}", label="GUT-derived", hypercharge_breaking="hypercharge flux",
        fiber_or_top="P112 with tau_{4,2}", sources="tops list of 1408.6831 ref. [16]",
        S1="not screened", S2="not screened (no parity identification in the sources)", S3="not run",
        status="OPEN (low priority)")

    add(id="G04", name="Local / semi-local SU(5) with monodromy-induced Z2 (and discrete family symmetries)",
        label="GUT-derived", hypercharge_breaking="hypercharge flux", fiber_or_top="spectral-cover / local",
        sources="1406.6290; 1505.00937; 1608.04746", S1="PASS (conditional)", S2="model-dependent (cited)",
        S3="OPEN (no global base)", status="OPEN (local only)")

    add(id="G05", name="Global SU(5) with Wilson-line breaking, R-parity and Z4^R", label="GUT-derived",
        hypercharge_breaking="hypercharge Wilson line (flat bundle on a non-simply-connected S)",
        fiber_or_top="heterotic-dual global model (Clemens-Raby)", sources="2308.13102",
        S1="PASS", S1_detail="no large GUT-scale threshold from a flat bundle (cited)", S2="PASS (cited)",
        S3="OPEN", S3_detail="non-toric quotient geometry, not screened here", status="OPEN (outside the toric screen)")

    add(id="G06", name="Flux-broken rigid E7 GUTs (approximate U(1)s)", label="GUT-derived",
        hypercharge_breaking="vertical flux breaking of rigid E7", sources="2401.00040",
        discrete_charges="approximate global U(1)s, no exact Z2", S1="cited", S2="n/a (no exact Z2)",
        S3="n/a", status="out of Z2 scope (alternative mechanism)")

    add(id="G07", name="Proton hexality / baryon triality local constructions (Z6 contains Z2)", label="GUT-derived",
        hypercharge_breaking="local", sources="1007.3915; 1007.1040; 1206.6305", S1="not screened",
        S2="PASS where realised (P6 contains matter parity)", S3="OPEN (local only)", status="OPEN (local only)")

    for fid, nm, src, why in (
            ("F01", "Fiber F1 (Z3)", "1408.4808; 1502.06953", "Z3 has no Z2 subgroup"),
            ("F02", "Fiber F4 (SU(2) x Z4)", "1408.4808", "no U(1) for hypercharge; no SU(5) tops in the sources"),
            ("F03", "Fibers F13, F15, F16 (Mordell-Weil torsion)", "1408.4808; 1709.07453",
             "torsion fixes the global group, it is not a matter parity"),
            ("F04", "Complete-intersection fibers with Z2/Z3/Z4", "1411.2615; 1608.07219; 1607.02978",
             "not toric hypersurfaces; no SM tops in the sources"),
            ("F05", "6D double covers and twisted fibrations with U(1)xZ2, Z4",
             "1908.06621; 1806.01727; 1801.06525; 2003.12037; 1905.03775; 2308.07364; 2508.16500",
             "six-dimensional, no SM")):
        add(id=fid, name=nm, label="fiber (out of scope)", sources=src,
            S1="n/a", S2="n/a", S3="n/a", status="out of scope: " + why)
    return E


def tsv(entries):
    lines = ["\t".join(FIELDS)]
    for e in entries:
        lines.append("\t".join(str(e[k]).replace("\t", " ") for k in FIELDS))
    return "\n".join(lines) + "\n"
