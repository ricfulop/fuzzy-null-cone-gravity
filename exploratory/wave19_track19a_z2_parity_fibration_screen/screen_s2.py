"""Wave 19 Track 19A, screen S2: Z2 selection rules on the MSSM operators (own code).

Parities are data cited from the source papers (U(1)/hypercharge charges of the F2
entries are recomputed independently in matter.py / screen_s1.py):
  Y31  1807.01320 Table 3.1 (parity M2): all matter odd, both Higgs doublets even;
  Y32  1807.01320 Table 4.2 (parity M1): Q, L even; H_u, H_d, u^c, d^c, e^c odd
       (= M2 times (-1)^(6Y), the same selection rules on gauge-invariant terms);
  SU(5) x Z2 tau_{4,1}  1408.6831 sec. 4 / 1408.6448: 10^(1), 5bar^(1), 1^(1) odd, Higgs 5^(0) even;
  SU(5) x Z2 tau_{4,3}  1408.6831 sec. 4: 10 sits at charge 0 (even) while 5bar matter is odd;
  plain QSM (1903.00009): no discrete symmetry (all parities even).
Each gauge-invariant operator is allowed iff its total parity is even.
"""

SM_OPS = {
    "Yu: Q Hu u": ("Q", "Hu", "u"), "Yd: Q Hd d": ("Q", "Hd", "d"), "Ye: L Hd e": ("L", "Hd", "e"),
    "mu: Hu Hd": ("Hu", "Hd"),
    "LQd": ("L", "Q", "d"), "LLe": ("L", "L", "e"), "udd": ("u", "d", "d"), "L Hu": ("L", "Hu"),
    "QQQL (dim5)": ("Q", "Q", "Q", "L"), "udue (dim5)": ("u", "d", "u", "e"),
}
SU5_OPS = {
    "Yu: 10 10 5H": ("10", "10", "5H"), "Yd/e: 10 5bar 5barH": ("10", "5b", "5bH"),
    "mu: 5H 5barH": ("5H", "5bH"),
    "RPV: 10 5bar 5bar (=LQd,LLe,udd)": ("10", "5b", "5b"), "bilinear: 5bar 5H (=L Hu)": ("5b", "5H"),
    "dim5: 10 10 10 5bar": ("10", "10", "10", "5b"),
}
REQUIRED_ALLOWED = ("Yu", "Yd", "Ye", "mu")
REQUIRED_FORBIDDEN_SM = ("LQd", "LLe", "udd")

ENTRIES = {
    "Y31_M2": {"kind": "SM", "parity": {"Q": 1, "u": 1, "d": 1, "L": 1, "e": 1, "Hu": 0, "Hd": 0},
               "source": "1807.01320 Table 3.1"},
    "Y32_M1": {"kind": "SM", "parity": {"Q": 0, "u": 1, "d": 1, "L": 0, "e": 1, "Hu": 1, "Hd": 1},
               "source": "1807.01320 Table 4.2"},
    "Z2_lepton_parity": {"kind": "SM", "parity": {"Q": 0, "u": 0, "d": 0, "L": 1, "e": 1, "Hu": 0, "Hd": 0},
                         "source": "1807.01320 Table 2.1 (Z2^L)"},
    "Z2_baryon_parity": {"kind": "SM", "parity": {"Q": 0, "u": 1, "d": 1, "L": 1, "e": 0, "Hu": 1, "Hd": 1},
                         "source": "1807.01320 Table 2.1 (Z2^B)"},
    "QSM_plain": {"kind": "SM", "parity": {"Q": 0, "u": 0, "d": 0, "L": 0, "e": 0, "Hu": 0, "Hd": 0},
                  "source": "1903.00009 (no discrete symmetry)"},
    "SU5xZ2_tau41": {"kind": "SU5", "parity": {"10": 1, "5b": 1, "5H": 0, "5bH": 0},
                     "source": "1408.6831 sec. 4; 1408.6448"},
    "SU5xZ2_tau43_matter5b_odd": {"kind": "SU5", "parity": {"10": 0, "5b": 1, "5H": 0, "5bH": 1},
                                  "source": "1408.6831 sec. 4 (10 at Z2 charge 0); Yukawas force 5barH = 5bar"},
    "SU5xZ2_tau43_matter5b_even": {"kind": "SU5", "parity": {"10": 0, "5b": 0, "5H": 0, "5bH": 0},
                                   "source": "1408.6831 sec. 4 (10 at Z2 charge 0)"},
}
# SU(5) -> SM decomposition: 10 = (Q, u, e), 5bar = (d, L), 5H = Hu (+T), 5barH = Hd (+Tbar)
SU5_TO_SM = {"Q": "10", "u": "10", "e": "10", "d": "5b", "L": "5b", "Hu": "5H", "Hd": "5bH"}


def check(entry):
    par = entry["parity"]
    if entry["kind"] == "SU5":
        sm_par = {f: par[r] for f, r in SU5_TO_SM.items()}
        su5 = {name: sum(par[f] for f in fields) % 2 == 0 for name, fields in SU5_OPS.items()}
    else:
        sm_par = dict(par)
        su5 = None
    allowed = {name: sum(sm_par[f] for f in fields) % 2 == 0 for name, fields in SM_OPS.items()}
    yuk_ok = all(allowed[n] for n in allowed if n.split(":")[0] in REQUIRED_ALLOWED)
    forb_ok = all(not allowed[n] for n in REQUIRED_FORBIDDEN_SM)
    distinguishes = sm_par["Hd"] != sm_par["L"]
    return {"allowed": allowed, "su5_allowed": su5, "yukawas_and_mu_allowed": yuk_ok,
            "dim4_LQd_LLe_udd_forbidden": forb_ok, "Hd_vs_L_distinguished": distinguishes,
            "L_Hu_forbidden": not allowed["L Hu"],
            "S2_pass": yuk_ok and forb_ok and distinguishes}


def run():
    return {name: dict(check(e), source=e["source"]) for name, e in ENTRIES.items()}


if __name__ == "__main__":
    for name, r in run().items():
        print(name, "S2", r["S2_pass"], "yuk", r["yukawas_and_mu_allowed"], "dim4 forb", r["dim4_LQd_LLe_udd_forbidden"],
              "Hd!=L", r["Hd_vs_L_distinguished"], "LHu forb", r["L_Hu_forbidden"],
              "dim5", {k: v for k, v in r["allowed"].items() if "dim5" in k})
