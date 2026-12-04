"""Generate and run lean/X16CAudit.lean (pure Init, Lean 4.36.0).

What the Lean file proves (and what it does not):
  L1  Unitarity cell (probe 5), over Rat, for all h, t:
        |1 + 2i(h + i t)|^2 <= 1  <->  h^2 <= t(1 - t),
        h^2 <= t(1 - t)  ->  0 <= t <= 1,   and   0 <= t <= 1 -> h = 0 is a completion.
      So the full-unitarity cell, projected on the absorptive coordinate with the real part
      free, is exactly the linear cap [0, 1]: 16C's 0% shrinkage is an identity.
  L2  Spin extension (probe 1): 16C's own ray-0 outside separator y, paired by Lean itself with
      the exported integer rows of the selected capped explicit rays at 600 < J <= 700, adds
      capped support that exceeds 16C's printed deficit, so the separator no longer excludes
      16C's outside endpoint once those spins are kept. Inputs exported from Python: the
      integer rows, y, scaled caps, an exact LOWER bound on the J <= 600 support and y.rhs(t_out).
  L3  A surrogate-free witness (probe 1): the audit's no-tail exact witness. Lean holds every
      weight (segment chunks, each with its own power scale), checks every scalar box
      0 <= q <= cap and every 2x2 block (lower and capped upper PSD) on those lists, computes
      every partial dot product of the selected moment rows with the same lists, and closes
      each row with one integer identity (exported multipliers K_j = L / (S_j T_j)).
Lean does not formalize the float-to-dyadic export, the quadrature or the physics.

Usage: python lean_build.py [--witness witnesses/notail_<label>.json] [--rows 36,0]
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
from fractions import Fraction
from math import lcm
from pathlib import Path

import numpy as np

import x16c_exact as X

LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
OUT = X.HERE / "lean" / "X16CAudit.lean"
CHUNK = 200

CORE = r'''import Init

set_option warningAsError true
set_option maxRecDepth 200000
set_option maxHeartbeats 40000000

def dot : List Int → List Int → Int
  | a :: as, b :: bs => a * b + dot as bs
  | _, _ => 0

def boxOk : List Int → List Int → Bool
  | q :: qs, c :: cs => decide (0 ≤ q) && decide (q ≤ c) && boxOk qs cs
  | [], [] => true
  | _, _ => false

def blockOk : List Int → List Int → List Int → List Int → Bool
  | a :: as, b :: bs, w :: ws, c :: cs =>
      decide (0 ≤ a) && decide (0 ≤ b) && decide (w * w ≤ a * b) &&
      decide (a ≤ c) && decide (b ≤ c) && decide (w * w ≤ (c - a) * (c - b)) && blockOk as bs ws cs
  | [], [], [], [] => true
  | _, _, _, _ => false

/-! ## L1. Unitarity cell: the projection with a free real part is the linear cap -/

theorem sq_nonneg_rat (h : Rat) : 0 ≤ h * h := by
  rcases (Rat.le_total : (0:Rat) ≤ h ∨ h ≤ 0) with hh | hh
  · exact Rat.mul_nonneg hh hh
  · have h1 : 0 ≤ -h := by grind
    have h2 := Rat.mul_nonneg h1 h1
    grind

theorem contraction_iff (h t : Rat) :
    (1 - 2 * t) * (1 - 2 * t) + 4 * (h * h) ≤ 1 ↔ h * h ≤ t * (1 - t) := by
  constructor <;> intro H <;> grind

theorem cell_forward (h t : Rat) (H : h * h ≤ t * (1 - t)) : 0 ≤ t ∧ t ≤ 1 := by
  have hs := sq_nonneg_rat h
  have hp : 0 ≤ t * (1 - t) := by grind
  constructor
  · apply Classical.byContradiction
    intro hneg
    have a : 0 < -t := by grind
    have b : 0 < 1 - t := by grind
    have c := Rat.mul_pos a b
    grind
  · apply Classical.byContradiction
    intro hbig
    have a : 0 < t := by grind
    have b : 0 < t - 1 := by grind
    have c := Rat.mul_pos a b
    grind

theorem cell_backward (t : Rat) (h0 : 0 ≤ t) (h1 : t ≤ 1) :
    (1 - 2 * t) * (1 - 2 * t) + 4 * ((0 : Rat) * 0) ≤ 1 := by
  have : 0 ≤ 1 - t := by grind
  have := Rat.mul_nonneg h0 this
  exact (contraction_iff 0 t).mpr (by grind)

/-- Sharpness: t = 1 is attained with h = 0, and t = 1 + 1/100 admits no real part. -/
theorem cell_sharp : ¬ ∃ h : Rat, h * h ≤ (101 / 100 : Rat) * (1 - 101 / 100) := by
  intro ⟨h, H⟩
  have := cell_forward h (101 / 100) H
  grind
'''


def lean_list(xs):
    return "[" + ", ".join(str(int(v)) for v in xs) + "]"


def chunks(xs, n=CHUNK):
    return [xs[i:i + n] for i in range(0, len(xs), n)]


def section_l2(n_rays=8):
    """16C ray-0 separator versus capped explicit rays at 600 < J <= 700."""
    import ircore as ic
    details = X.load16c("island_boundary.json")
    case = details["case"]
    model = X.make_model(case)
    ray = details["rays"][0]
    y = [Fraction(v) for v in ray["y"]]
    center = {i: Fraction(v) for i, v in enumerate(details["center"])}
    t_out = Fraction(ray["outside"])
    g_out = {k: center[k] + t_out * ray["direction"][k] for k in center}
    Y = X.pairing(y, X.rhs_vector(model, g_out))
    S = X.capped_support_lower(model["rays"], y)
    s_up = Fraction(ray["cap_support_upper"])
    assert S <= s_up and Y > s_up, "16C certificate holds on its own support"
    sm = ic.Smearing(r=case["r"], p_min=case["p_min"])
    R = ic.heavy_rays(sm, case["q0"], case["factor"], tail=False, spins=list(range(601, 701)))
    idx = [i for i, v in enumerate(y) if v]
    pair = X.dots(R.nn, y)
    cost = [p * X.fr(c) if p > 0 else Fraction(0) for p, c in zip(pair, R.cn)]
    order = sorted(range(len(cost)), key=lambda i: -cost[i])[:n_rays]
    # common scaling
    ys = [y[i] for i in idx]
    Ly = lcm(*[v.denominator for v in ys])
    yint = [int(v * Ly) for v in ys]
    rows = [[X.fr(R.nn[k, i]) for i in idx] for k in order]
    Ln = 1
    for row in rows:
        for v in row:
            Ln = lcm(Ln, v.denominator)
    nint = [[int(v * Ln) for v in row] for row in rows]
    caps = [X.fr(R.cn[k]) / (Ly * Ln) for k in order]  # cost_k = caps_k * dot(yint, nint_k)
    M = lcm(S.denominator, Y.denominator, *[c.denominator for c in caps])
    capint = [int(c * M) for c in caps]
    S_int, Y_int = int(S * M), int(Y * M)
    dots_ = [sum(a * b for a, b in zip(yint, n)) for n in nint]
    total = S_int + sum(c * d for c, d in zip(capint, dots_))
    assert total > Y_int and all(d > 0 for d in dots_)
    meta = [dict(kind=R.meta_n[k][0], J=int(R.meta_n[k][1]), x=float(R.meta_n[k][2]), cost=float(cost[k])) for k in order]
    lines = ["", "/-! ## L2. 16C's ray-0 outside separator fails once spins 601..700 are kept -/", "",
             f"def sepY : List Int := {lean_list(yint)}"]
    names = []
    for j, (n, d) in enumerate(zip(nint, dots_)):
        lines.append(f"def extraRay{j} : List Int := {lean_list(n)}")
        lines.append(f"theorem extraRay{j}_pairing : dot sepY extraRay{j} = ({d}) := by decide")
        names.append(f"extraRay{j}_pairing")
    terms = " + ".join(f"({c}) * dot sepY extraRay{j}" for j, c in enumerate(capint))
    lines.append(f"/-- lower bound of 16C's J <= 600 capped support of y, scaled -/\ndef supportJ600Lower : Int := {S_int}")
    lines.append(f"/-- y . rhs at 16C's outside endpoint t = {t_out}, scaled -/\ndef pairingAtOutside : Int := {Y_int}")
    lines.append(f"theorem separator_fails_with_J700 :\n    supportJ600Lower + ({terms}) > pairingAtOutside := by\n"
                 f"  simp only [{', '.join(names)}]\n  all_goals decide")
    info = dict(rays=meta, deficit_16c=float(Y - s_up), added=float(sum(cost[k] for k in order)),
                lower_support_J600=float(S), y_rhs_outside=float(Y), scale_bits=M.bit_length())
    return "\n".join(lines), ["separator_fails_with_J700", "extraRay0_pairing"], info


def section_l3(wpath, rows_sel):
    """Surrogate-free witness. Weights are held in Lean as segment chunks (scalars, block a, block b,
    block w, free Wilson), each chunk with its own power scale; every cone check and every moment-row
    partial dot product is computed by Lean from these same lists. A final integer identity combines
    the chunk partial sums with exported integer multipliers K_j = L / (S_j T_j)."""
    rec = json.loads((X.HERE / wpath).read_text())
    case = rec["case"]
    model = X.make_model(case, tail=rec.get("tail", True))
    chk = X.check_primal(model, rec)
    assert chk["all_exact"], chk
    R, C, src = model["rays"], np.asarray(model["C"]), np.asarray(model["source"])
    N, B = [int(i) for i in rec["ids"][0]], [int(i) for i in rec["ids"][1]]
    free = [int(i) for i in rec["free"]]
    fixed = {int(k): Fraction(v) for k, v in rec["fixed"].items()}
    q = [Fraction(v) for v in rec["weights"]]
    ns, nb, nf = len(N), len(B), len(free)
    assert all(np.isfinite(R.cp[i]) for i in B), "surrogate-free witness expected"
    caps_s = [X.fr(R.cn[i]) for i in N]
    caps_b = [X.fr(R.cp[i]) for i in B]
    seg = dict(s=(0, ns), a=(ns, ns + nb), b=(ns + nb, ns + 2 * nb), w=(ns + 2 * nb, ns + 3 * nb), g=(ns + 3 * nb, ns + 3 * nb + nf))
    out = ["", f"/-! ## L3. Surrogate-free exact witness {wpath} (no Bessel tail blocks) -/", ""]
    scale = {}   # (segment, chunk) -> S
    wname = {}
    def den_lcm(vals):
        L = 1
        for v in vals:
            L = lcm(L, v.denominator)
        return L
    # scalars: scale per chunk covers weights and caps
    for j, lo in enumerate(range(0, ns, CHUNK)):
        hi = min(lo + CHUNK, ns)
        S = den_lcm(q[lo:hi] + caps_s[lo:hi])
        scale[("s", j)] = S
        wname[("s", j)] = f"ws{j}"
        out.append(f"def ws{j} : List Int := {lean_list(int(v * S) for v in q[lo:hi])}")
        out.append(f"def cs{j} : List Int := {lean_list(int(c * S) for c in caps_s[lo:hi])}")
        out.append(f"theorem box{j}_ok : boxOk ws{j} cs{j} = true := by decide")
    # blocks: one common scale per chunk for a, b, w and the cap
    for j, lo in enumerate(range(0, nb, CHUNK)):
        hi = min(lo + CHUNK, nb)
        av, bv, wv = (q[seg[k][0] + lo:seg[k][0] + hi] for k in "abw")
        S = den_lcm(av + bv + wv + caps_b[lo:hi])
        for k, vals in zip("abw", (av, bv, wv)):
            scale[(k, j)] = S
            wname[(k, j)] = f"w{k}{j}"
            out.append(f"def w{k}{j} : List Int := {lean_list(int(v * S) for v in vals)}")
        out.append(f"def cb{j} : List Int := {lean_list(int(c * S) for c in caps_b[lo:hi])}")
        out.append(f"theorem blk{j}_ok : blockOk wa{j} wb{j} ww{j} cb{j} = true := by decide")
    gv = q[seg["g"][0]:seg["g"][1]]
    Sg = den_lcm(gv)
    scale[("g", 0)] = Sg
    wname[("g", 0)] = "wg0"
    out.append(f"def wg0 : List Int := {lean_list(int(v * Sg) for v in gv)}")
    nn, P = R.nn[N], R.psd[B]
    thm = []
    for r in rows_sel:
        coeff = dict(s=[X.fr(v) for v in nn[:, r]], a=[X.fr(v) for v in P[:, 0, r]], b=[X.fr(v) for v in P[:, 1, r]],
                     w=[X.fr(v) for v in P[:, 2, r]], g=[-X.fr(C[r, f]) for f in free])
        rhs = X.fr(src[r]) + sum((X.fr(C[r, i]) * g for i, g in fixed.items()), Fraction(0))
        terms = []
        for (k, j), S in scale.items():
            lo = j * CHUNK
            cf = coeff[k][lo:lo + CHUNK]
            T = den_lcm(cf)
            ints = [int(v * T) for v in cf]
            wl = wname[(k, j)]
            qs = q[seg[k][0] + lo:seg[k][0] + lo + len(cf)]
            partial = sum(x * int(v * S) for x, v in zip(ints, qs))
            out.append(f"def r{r}{k}{j} : List Int := {lean_list(ints)}")
            out.append(f"theorem r{r}{k}{j}_dot : dot r{r}{k}{j} {wl} = ({partial}) := by decide")
            terms.append((f"r{r}{k}{j}", wl, S * T, partial))
        L = 1
        for _, _, st, _ in terms:
            L = lcm(L, st)
        L = lcm(L, rhs.denominator)
        total = sum(pv * (L // st) for _, _, st, pv in terms)
        assert Fraction(total, L) == rhs and (rhs * L).denominator == 1
        lhs = " + ".join(f"dot {rn} {wl} * ({L // st})" for rn, wl, st, _ in terms)
        out.append(f"theorem moment_row{r} : {lhs} = ({int(rhs * L)}) := by\n"
                   f"  simp only [{', '.join(t[0] + '_dot' for t in terms)}]\n  all_goals decide")
        thm.append(f"moment_row{r}")
    info = dict(witness=wpath, rows=list(rows_sel), n_scalar=ns, n_block=nb, weights=len(q),
                n_chunks=len(scale), wilson=chk["wilson"])
    return "\n".join(out), thm + ["box0_ok", "blk0_ok"], info


def run(path):
    p = subprocess.run([str(LEAN), str(path)], capture_output=True, text=True, env={"ELAN_OFFLINE": "1", "PATH": "/usr/bin:/bin"})
    return p.returncode, p.stdout + p.stderr


MUTATIONS = {
    "cell_forward tightened to t <= 1/2": (r"(theorem cell_forward \(h t : Rat\) \(H : h \* h ≤ t \* \(1 - t\)\) : 0 ≤ t ∧ t ≤ )1", r"\g<1>1/2"),
    "extra ray 0 entry +1": (r"(def extraRay0 : List Int := \[)(-?\d+)", None),
    "witness weight chunk 0 entry +1": (r"(def ws0 : List Int := \[)(-?\d+)", None),
    "16C deficit side raised by 2^40": (r"(def pairingAtOutside : Int := )(-?\d+)", "BIG"),
}


def mutate(code, key):
    pat, rep = MUTATIONS[key]
    if rep is None:
        return re.sub(pat, lambda m: m[1] + str(int(m[2]) + 1), code, count=1)
    if rep == "BIG":
        return re.sub(pat, lambda m: m[1] + str(int(m[2]) * (1 << 40)), code, count=1)
    return re.sub(pat, rep, code, count=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--witness", default=None)
    ap.add_argument("--rows", default="36,0")
    args = ap.parse_args()
    sections, names, info = [CORE], ["sq_nonneg_rat", "contraction_iff", "cell_forward", "cell_backward", "cell_sharp"], {}
    s2, n2, i2 = section_l2()
    sections.append(s2); names += n2; info["L2"] = i2
    if args.witness:
        s3, n3, i3 = section_l3(args.witness, [int(v) for v in args.rows.split(",")])
        sections.append(s3); names += n3; info["L3"] = i3
    code = "\n".join(sections) + "\n" + "\n".join(f"#print axioms {n}" for n in names) + "\n"
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text(code)
    rc, log = run(OUT)
    (X.HERE / "lean" / "lean_log.txt").write_text(log)
    axioms = set()
    for line in log.splitlines():
        m = re.search(r"depends on axioms: \[(.*)\]", line)
        if m:
            axioms.update(a.strip() for a in m[1].split(","))
    muts = []
    for key in MUTATIONS:
        if key.startswith("witness") and not args.witness:
            continue
        mcode = mutate(code, key)
        assert mcode != code, key
        mp_ = OUT.with_name("Mutant.lean")
        mp_.write_text(mcode)
        try:
            mrc, mlog = run(mp_)
        finally:
            mp_.unlink()
        muts.append(dict(mutation=key, exit_code=mrc, rejected=bool(mrc != 0 and "error" in mlog),
                         first_error=next((l[:300] for l in mlog.splitlines() if "error" in l), None)))
        print(json.dumps(muts[-1]), flush=True)
    status = dict(lean=str(LEAN), version=subprocess.check_output([str(LEAN), "--version"], text=True).strip(),
                  exit_code=rc, warnings=log.count("warning"), errors=log.count("error"),
                  sorry=len(re.findall(r"\bsorry\b", code)), native_decide=len(re.findall(r"native_decide", code)),
                  theorems=len(re.findall(r"^theorem ", code, re.M)), axioms=sorted(axioms),
                  file_bytes=len(code.encode()), mutations=muts, sections=info)
    (X.HERE / "results" / "lean_status.json").write_text(json.dumps(status, indent=1, allow_nan=False) + "\n")
    print(json.dumps({k: status[k] for k in ("exit_code", "warnings", "errors", "sorry", "theorems", "axioms")}))


if __name__ == "__main__":
    main()
