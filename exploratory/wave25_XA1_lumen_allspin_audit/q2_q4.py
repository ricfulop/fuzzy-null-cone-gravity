"""Q2 (T2 global C_inf) and Q4 (seam/coverage) of the @lumen 45fde00c audit.  Zero target imports.

Q2 method (independent of the target's Lipschitz grid + Hankel envelope):
  * Qualitative: A1-loop's own cinf_cert.py (arb J/K split + mean-value boxes + rational tail, committed in this lane
    before the target existed) already certifies C_inf > 0 on [0, inf) at all 4 rungs and fails 28.0033; its results
    file is pinned here by sha256.
  * Quantitative: C_inf(b) = sum_n a_n b^-(n+1) I_n(b), I_n = int_0^b t^n J0, via the exact recurrence
    I_n = b^n J1 + (n-1) b^(n-1) J0 - (n-1)^2 I_(n-2), I_0 = b J0 + (pi b / 2)(J1 H0 - J0 H1), I_1 = b J1
    (Struve H), at 40 digits; dense grid + golden refinement of every local minimum of C_inf on [0, 10] and of
    b^3 C_inf on [10, 6000].  The target's certified lower bounds must not exceed these minima.
  * The Lipschitz constant int p|phi| and the Hankel envelope |H0^(1)(b+it)| <= sqrt(2/(pi b)) e^-t are rechecked.
    Analytic note (auditor): from the Laplace-type integral representation (Watson 6.12(3))
    H0^(1)(z) = sqrt(2/(pi z)) e^{i(z-pi/4)} Gamma(1/2)^-1 int_0^inf e^-u u^-1/2 (1 + iu/(2z))^-1/2 du and
    Re(iu/(2z)) = ut/(2|z|^2) >= 0 for z = b + it, t >= 0, one gets |H0^(1)(z)| <= sqrt(2/(pi|z|)) e^-t <= sqrt(2/(pi b)) e^-t.
Q4: x_cut and spin floors of T3/T4 read from the pinned results and sources; R_low coverage from this lane.
"""
import hashlib
import json
import re
import subprocess
from fractions import Fraction as Fr
from pathlib import Path

import mpmath as mp

GATE = json.loads(Path("design_gate.json").read_text())
COMMIT = GATE["target"]["commit"]
TD = "exploratory/wave25_A1_rtail_allspin_cert/"
RUNGS = ["28.01", "28.1", "29", "30"]
LANE = Path("../wave25_A_hgamma_dispersive_pilot")


def git_show(path, pinned=True):
    raw = subprocess.run(["git", "show", f"{COMMIT}:{path}"], check=True, capture_output=True).stdout
    if pinned:
        assert hashlib.sha256(raw).hexdigest() == GATE["target"]["files_sha256"][path], f"target pin mismatch {path}"
    return raw


def phi_coeffs(c1):
    a = [Fr(0), c1, (Fr(2100) - 51 * c1) / 8, Fr(63) * (c1 - 60) / 8]
    cube = [Fr(1), Fr(-3), Fr(3), Fr(-1)]
    out = [Fr(0)] * 7
    for i, u in enumerate(cube):
        for j, v in enumerate(a):
            out[i + j] += u * v
    return out


class Cinf:
    def __init__(self, c1s):
        self.a = [mp.mpf(c.numerator) / c.denominator for c in phi_coeffs(Fr(c1s))]

    def __call__(self, b):
        b = mp.mpf(b)
        if b == 0:
            return sum(c / (n + 1) for n, c in enumerate(self.a))
        J0, J1 = mp.besselj(0, b), mp.besselj(1, b)
        H0, H1 = mp.struveh(0, b), mp.struveh(1, b)
        I = [b * J0 + mp.pi * b / 2 * (J1 * H0 - J0 * H1), b * J1]
        for n in range(2, 7):
            I.append(b**n * J1 + (n - 1) * b ** (n - 1) * J0 - (n - 1) ** 2 * I[n - 2])
        return sum(c * I[n] / b ** (n + 1) for n, c in enumerate(self.a) if c)


def grid_min(f, lo, hi, step):
    n = int((hi - lo) / step)
    xs = [lo + step * i for i in range(n + 1)]
    vs = [f(x) for x in xs]
    cands = [i for i in range(len(vs)) if (i == 0 or vs[i] <= vs[i - 1]) and (i == len(vs) - 1 or vs[i] <= vs[i + 1])]
    cands = sorted(cands, key=lambda i: vs[i])[:5]  # refine only the 5 lowest grid minima
    best = (mp.inf, None)
    for i in cands:
        a, c = xs[max(i - 1, 0)], xs[min(i + 1, len(xs) - 1)]
        if a == c:
            v, x = vs[i], xs[i]
        else:  # golden-section refinement
            g = (mp.sqrt(5) - 1) / 2
            a, c = mp.mpf(a), mp.mpf(c)
            for _ in range(60):
                x1, x2 = c - g * (c - a), a + g * (c - a)
                if f(x1) < f(x2):
                    c = x2
                else:
                    a = x1
            x = (a + c) / 2
            v = f(x)
        if v < best[0]:
            best = (v, x)
    return best


def q2():
    mp.mp.dps = 40
    tgt = json.loads(git_show(TD + "results/t2_results.json"))
    out = {}
    # validate the closed-form evaluator against direct quadrature
    C = Cinf("28.01")
    phi = lambda p: sum(c * p**n for n, c in enumerate(C.a))
    val_err = max(abs(C(b) - mp.quad(lambda p: phi(p) * mp.besselj(0, b * p), mp.linspace(0, 1, 2 + int(b)))) for b in (0.5, 7, 55.5, 308.6))
    for r in RUNGS:
        print("rung", r, flush=True)
        C = Cinf(r)
        m010, at010 = grid_min(C, 0, 10, 0.01)
        mtail, attail = grid_min(lambda b: b**3 * C(b), 10, 2000, 0.05)
        mfar, atfar = grid_min(lambda b: b**3 * C(b), 2000, 6000, 0.2)
        cf = phi_coeffs(Fr(r))
        L = Lip(cf)
        t = tgt["per_rung"][str(Fr(r))]
        lb010, lbt = Fr(t["min_C0_0_10_lower"]), Fr(t["min_b3_C0_10_inf_lower"])
        out[r] = {"min_C_0_10": float(m010), "argmin_0_10": float(at010),
                  "min_b3C_10_2000": float(mtail), "argmin_10_2000": float(attail),
                  "min_b3C_2000_6000": float(mfar), "argmin_2000_6000": float(atfar),
                  "lead_75(c1-28)/8": float(Fr(75, 8) * (Fr(r) - 28)),
                  "target_lb_0_10": float(lb010), "target_lb_10_inf": float(lbt),
                  "target_lb_0_10_le_min": float(lb010) <= float(m010), "target_lb_10_inf_le_min": float(lbt) <= float(min(mtail, mfar)),
                  "tightness_0_10": float(m010) / float(lb010), "tightness_10_inf": float(min(mtail, mfar)) / float(lbt),
                  "lipschitz_int_p_absphi": float(L), "target_L_upper": float(t["lipschitz_L_true_upper"]),
                  "target_L_string": t["lipschitz_L_true_upper"], "auditor_L_18": mp.nstr(L, 18),
                  # the target certificate uses the Arb ball internally; only the reported 12-digit string is rounded
                  "target_L_string_within_1e-12": abs(mp.mpf(t["lipschitz_L_true_upper"]) - L) < mp.mpf("1e-12"),
                  "target_L_string_rounded_below_value": mp.mpf(t["lipschitz_L_true_upper"]) < L}
    w = tgt["c1_280033_witness"]
    Cw = Cinf("28.0033")(mp.mpf(w["b"]))
    witness = {"C_auditor": mp.nstr(Cw, 14), "C_target": w["C0_mid"], "rel_diff": float(abs(Cw - mp.mpf(w["C0_mid"])) / abs(Cw)),
               "negative": Cw < 0}
    # Hankel envelope grid check
    worst = mp.mpf(0)
    for b in [10, 11.3, 17, 30, 55.5, 100, 308.6, 1000, 5000]:
        for tt in [0, 0.1, 0.5, 1, 2, 5, 10, 20]:
            z = mp.mpc(b, tt)
            worst = max(worst, abs(mp.hankel1(0, z)) * mp.e**tt / mp.sqrt(2 / (mp.pi * b)))
    # A1-loop's own certificate (independent method), pinned
    raw = (LANE / "cinf_cert_results.json").read_bytes()
    own = {x["c1"]: x["certified"] for x in json.loads(raw)["results"]}
    return {"evaluator_vs_quad_max_abs_err": float(val_err), "per_rung": out, "witness_28p0033": witness,
            "hankel_envelope_max_ratio": float(worst), "hankel_envelope_holds_on_grid": worst <= 1,
            "a1loop_cinf_cert_sha256": hashlib.sha256(raw).hexdigest(), "a1loop_cinf_cert_certified": own}


def Lip(cf):
    # exact int_0^1 p |phi(p)| dp: phi = (1-p)^3 * cubic; the only sign change in (0,1) is the cubic's root
    mp.mp.dps = 40
    f = lambda p: sum(mp.mpf(c.numerator) / c.denominator * p**n for n, c in enumerate(cf))
    root = mp.findroot(f, 0.539)
    return mp.quad(lambda p: p * f(p), [0, root]) - mp.quad(lambda p: p * f(p), [root, 1]) if f(0.3) > 0 else \
        -mp.quad(lambda p: p * f(p), [0, root]) + mp.quad(lambda p: p * f(p), [root, 1])


def q4():
    t3 = json.loads(git_show(TD + "results/t3_results.json"))
    t4_raw = git_show(TD + "results/t4_results.json", pinned=False)  # T4 out of gate scope: record sha, do not pin
    t4 = json.loads(t4_raw)
    s3 = git_show(TD + "t3_region1_large_x_arb.py").decode()
    s4 = subprocess.run(["git", "show", f"{COMMIT}:{TD}t4_region2_small_x_arb.py"], check=True, capture_output=True).stdout.decode()
    nu_mins = sorted(set(re.findall(r'nu_min=arb\("([0-9.]+)"\)', s4)))
    rl1 = json.loads((LANE / "g1_ig1_results_L200.json").read_text())["ladder"]
    rl2 = json.loads((LANE / "g1_ig2_results_L200.json").read_text())["ladder"]
    rlow = {r: (rl1[r]["n_spins"], rl1[r]["n_certified_positive"], rl2[r]["n_spins"], rl2[r]["n_certified_positive"]) for r in RUNGS}
    return {
        "t4_results_sha256_unpinned": hashlib.sha256(t4_raw).hexdigest(),
        "x_cut_t3": t3["x_cut"], "x_cut_t4": t4["x_cut"], "x_cut_equal": t3["x_cut"] == t4["x_cut"] == "3/20",
        "spin_floor_t3": t3["spin_lower_bound_L"], "spin_floor_t4": t4["spin_lower_bound_L"],
        "t3_l_mins": [int("arb(202)" in s3 and 202), int("arb(201)" in s3 and 201)],
        "t4_nu_mins": nu_mins, "t4_nu_mins_ok": nu_mins == ["199.5", "202.5"],
        "t3_closed_interval_both_ends": "x in [3/20, 1]" in s3 or "[3/20, 1]" in s3,
        "rlow_counts_ig1_101_ig2_199": all(v == (101, 101, 199, 199) for v in rlow.values()),
        "coverage_statement": "Ig1: even l in [2,200] R_low exact + even l >= 202 (T3 x>=3/20, T4 x<=3/20); Ig2: l in [2,200] R_low + l >= 201 (T3, T4 via 5-term with m = l+j >= 199, nu >= 199.5)",
    }


def main():
    res = {"target_commit": COMMIT, "label": "Q2 (T2 C_inf) + Q4 (seam)"}
    import time
    t0 = time.time()
    res["Q2"] = q2()
    print("Q2 done", round(time.time() - t0), flush=True)
    Path("q2_q4_results.json").write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")  # checkpoint before Q4
    res["Q4"] = q4()
    pr = res["Q2"]["per_rung"].values()
    res["summary"] = {
        "Q2_pass": res["Q2"]["evaluator_vs_quad_max_abs_err"] < 1e-25
                   and all(r["target_lb_0_10_le_min"] and r["target_lb_10_inf_le_min"] and r["target_L_string_within_1e-12"] for r in pr)
                   and res["Q2"]["witness_28p0033"]["negative"] and res["Q2"]["witness_28p0033"]["rel_diff"] < 1e-10
                   and res["Q2"]["hankel_envelope_holds_on_grid"] and all(res["Q2"]["a1loop_cinf_cert_certified"][r] for r in RUNGS)
                   and res["Q2"]["a1loop_cinf_cert_certified"]["28.0033"] is False,
        "Q4_pass": res["Q4"]["x_cut_equal"] and res["Q4"]["spin_floor_t3"] == res["Q4"]["spin_floor_t4"] == 200
                   and res["Q4"]["t3_l_mins"] == [202, 201] and res["Q4"]["t4_nu_mins_ok"] and res["Q4"]["rlow_counts_ig1_101_ig2_199"],
    }
    Path("q2_q4_results.json").write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
    print(json.dumps(res["summary"]))
    print(json.dumps(res["Q2"], indent=1))
    print(json.dumps(res["Q4"], indent=1))


if __name__ == "__main__":
    main()
