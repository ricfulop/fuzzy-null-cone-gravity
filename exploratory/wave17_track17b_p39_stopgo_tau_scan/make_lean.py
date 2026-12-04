"""Generate lean/Track17B.lean (pure Init, Lean 4.36.0) from the exported exact data.

Inputs: results/tau_certificates.json (tau_* certificates), results/p39_stopgo_raw.json
(lattice export).  The generated file is committed; lean_check.py compiles it and
runs live mutations.
"""
from __future__ import annotations

import json
import os
from fractions import Fraction as Fr
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))


def lcm(a, b):
    return a * b // gcd(a, b)


def lin(c, var="y"):
    terms = []
    for j, k in enumerate(c):
        if k == 0:
            continue
        if k == 1:
            terms.append(f"{var}{j}")
        elif k == -1:
            terms.append(f"-{var}{j}")
        else:
            terms.append(f"{k} * {var}{j}")
    if not terms:
        return "0"
    s = terms[0]
    for t in terms[1:]:
        s += (" - " + t[1:]) if t.startswith("-") else (" + " + t)
    return s


def quad(Q, var="y"):
    n = len(Q)
    terms = []
    for a in range(n):
        for b in range(a, n):
            k = Q[a][a] if a == b else 2 * Q[a][b]
            if k:
                terms.append((k, f"{var}{a} * {var}{b}"))
    if not terms:
        return "0"
    s = ""
    for idx, (k, m) in enumerate(terms):
        mag = abs(k)
        piece = m if mag == 1 else f"{mag} * {m}"
        if idx == 0:
            s = ("-" + piece) if k < 0 else piece
        else:
            s += (" - " if k < 0 else " + ") + piece
    return s


def wrap(s, width=110, indent="    "):
    out, line = [], ""
    for tok in s.split(" "):
        if len(line) + len(tok) + 1 > width:
            out.append(line)
            line = indent + tok
        else:
            line = (line + " " + tok) if line else tok
    out.append(line)
    return "\n".join(out)


def lst(v):
    return "[" + ", ".join(str(x) for x in v) + "]"


def mat(M):
    return "[" + ",\n   ".join(lst(r) for r in M) + "]"


def tau_section(c, tag):
    n = len(c["Q"])
    mori = c["mori"]
    m = len(mori)
    tau = Fr(c["tau_star"])
    mu = [Fr(x) for x in c["mu"]]
    p = [(i, j, Fr(v)) for i, j, v in c["p"]]
    D = 1
    for x in mu + [v for _, _, v in p] + [2 * tau]:
        D = lcm(D, x.denominator)
    J = [Fr(x) for x in c["J_basis"]]
    den = 1
    for x in J:
        den = lcm(den, x.denominator)
    Ji = [int(x * den) for x in J]
    ys = " ".join(f"y{j}" for j in range(n))
    used = [any(c["Q"][j][k] for k in range(n)) for j in range(n)]
    ysq = " ".join(f"y{j}" if used[j] else f"_y{j}" for j in range(n))
    pat = ", ".join(f"y{j}" if used[j] else "_" for j in range(n))
    hyps = " ".join(f"(h{i} : 1 ≤ {lin(cv)})" for i, cv in enumerate(mori))
    qexpr = quad(c["Q"])
    L = []
    out = []
    out.append(f"/-! ## tau_* certificate: {c['name']} (Kbar^3 = {c['Kbar3']}, h11 = {c['h11']}, "
               f"{m} Mori generators, tau_* = {tau}) -/\n")
    out.append(f"def mori_{tag} : List (List Int) :=\n  {mat(mori)}\n")
    out.append(f"def MK_{tag} : List (List Int) :=\n  {mat(c['Q'])}\n")
    out.append(f"def J_{tag} : List Int := {lst(Ji)}\n")
    out.append(f"/-- J_* = J_{tag} / {den} meets every Mori generator with J.C >= 1. -/")
    out.append(f"theorem {tag}_feasible : mori_{tag}.all (fun c => decide ({den} ≤ dot c J_{tag})) = true := by decide\n")
    out.append(f"/-- Kbar.J_*.J_* = 2 tau_* exactly (scaled by {den}^2). -/")
    out.append(f"theorem {tag}_value : dot J_{tag} (matVec MK_{tag} J_{tag}) = {int(2 * tau * den * den)} := by decide\n")
    out.append(f"def qInt_{tag} ({ysq} : Int) : Int :=\n  " + wrap(qexpr) + "\n")
    # polarisation check of qInt against MK
    callargs = " ".join(f"y{j}" if used[j] else "0" for j in range(n))
    out.append(f"def qL_{tag} (v : List Int) : Int :=\n  match v with\n  | [{pat}] => "
               f"qInt_{tag} {callargs}\n  | _ => 0\n")
    out.append(f"theorem {tag}_qInt_matches_MK :\n    (List.range {n}).all (fun a => (List.range {n}).all (fun b =>\n"
               f"      qL_{tag} (addV (unitV {n} a) (unitV {n} b)) ==\n"
               f"        dot (addV (unitV {n} a) (unitV {n} b)) (matVec MK_{tag} (addV (unitV {n} a) (unitV {n} b)))))"
               f" = true := by decide\n")
    out.append(f"def q_{tag} ({ysq} : Rat) : Rat :=\n  " + wrap(qexpr) + "\n")
    # psum lemmas
    pk = [(i, j, int(v * D)) for i, j, v in p if v != 0]
    Pvars = " ".join(f"P{k}" for k in range(len(pk)))
    if pk:
        hp = " ".join(f"(hp{k} : 0 ≤ P{k})" for k in range(len(pk)))
        sum_lin = " + ".join(f"{cf} * P{k}" for k, (_, _, cf) in enumerate(pk))
        out.append(f"theorem {tag}_psum_lin ({Pvars} : Rat)\n    " + wrap(hp) + " :\n    0 ≤ " + wrap(sum_lin) + " := by grind\n")
        Lvars = " ".join(f"L{i}" for i in range(m))
        inpair = {i for (i, j, _) in pk} | {j for (i, j, _) in pk}
        gs = " ".join(f"({'g' if i in inpair else '_g'}{i} : 0 ≤ L{i})" for i in range(m))
        sum_prod = " + ".join(f"{cf} * (L{i} * L{j})" for (i, j, cf) in pk)
        args = " ".join(f"(Rat.mul_nonneg g{i} g{j})" for (i, j, _) in pk)
        out.append(f"theorem {tag}_psum ({Lvars} : Rat)\n    " + wrap(gs) + " :\n    0 ≤ " + wrap(sum_prod) + " :=\n  "
                   + f"{tag}_psum_lin " + " ".join("_" for _ in pk) + "\n    " + wrap(args) + "\n")
    S1 = " + ".join(f"{int(mu_i * D)} * L{i}" for i, mu_i in enumerate(mu) if mu_i != 0) or "0"
    S2 = " + ".join(f"{cf} * (L{i} * L{j})" for (i, j, cf) in pk) or "0"
    gen = "\n".join(f"  generalize hL{i} : {lin(cv)} - 1 = L{i}" for i, cv in enumerate(mori))
    gs_have = "\n".join(f"  have g{i} : 0 ≤ L{i} := by grind" for i in range(m))
    substs = " ".join(f"hL{i}" for i in range(m))
    psum_call = (f"{tag}_psum " + " ".join(f"L{i}" for i in range(m)) + " " + " ".join(f"g{i}" for i in range(m))) if pk else "by grind"
    out.append(f"/-- Exact Handelman/copositive certificate, L_i = C_i.y - 1:\n"
               f"    {D} * q = {int(2 * tau * D)} + S1 + S2, S1 = sum mu_i L_i >= 0, S2 = sum p_ij L_i L_j >= 0. -/")
    out.append(f"theorem {tag}_certificate ({ys} : Rat)\n    " + wrap(hyps) + " :\n"
               f"    ∃ S1 S2 : Rat, 0 ≤ S1 ∧ 0 ≤ S2 ∧ {D} * q_{tag} {ys} = {int(2 * tau * D)} + S1 + S2 := by\n"
               + gen + "\n" + gs_have + "\n"
               f"  refine ⟨{wrap(S1)},\n    {wrap(S2)},\n    by grind, {psum_call}, ?_⟩\n"
               f"  subst {substs}\n  unfold q_{tag}\n  grind\n")
    out.append(f"/-- HEADLINE ({c['name']}): every J with J.C >= 1 on all Mori generators has 1/2 Kbar.J.J >= {tau}. -/")
    out.append(f"theorem {tag}_tau_lower ({ys} : Rat)\n    " + wrap(hyps) + " :\n"
               f"    ({tau.numerator} : Rat) / {tau.denominator} ≤ q_{tag} {ys} / 2 := by\n"
               f"  obtain ⟨S1, S2, h1, h2, hk⟩ := {tag}_certificate {ys} "
               + " ".join(f"h{i}" for i in range(m)) + "\n  grind\n")
    names = [f"{tag}_feasible", f"{tag}_value", f"{tag}_qInt_matches_MK", f"{tag}_certificate", f"{tag}_tau_lower"]
    if pk:
        names[3:3] = [f"{tag}_psum_lin", f"{tag}_psum"]
    return "\n".join(out), names


def stopgo_section(lat):
    GL = lat["GL"]
    out = ["/-! ## Stop/go lattice facts on L (P39), integer data exported by p39_stopgo.py\n",
           "GL is the Gram matrix of a Z-basis of L (rank 33).  tx3 = 3 * (coordinates of x = G4 + c2/2),",
           "tSQ and tc2 are the (integral) coordinates of S_Q = (Kbar - e1) e4 and of c2(Y). -/\n"]
    out.append(f"def GL : List (List Int) :=\n  {mat(GL)}\n")
    out.append(f"def tx3 : List Int := {lst(lat['three_tx'])}\n")
    out.append(f"def tSQ : List Int := {lst(lat['t_SQ'])}\n")
    out.append(f"def tc2 : List Int := {lst(lat['t_c2'])}\n")
    out.append("def allMod3 (v : List Int) : Bool := v.all (fun a => a % 3 == 0)\n")
    out.append("theorem GL_dims : GL.length = 33 ∧ GL.all (fun r => r.length == 33) = true ∧ tx3.length = 33 := by decide\n")
    out.append("theorem GL_symmetric :\n    (List.range 33).all (fun a => (List.range 33).all (fun b =>\n"
               "      ((GL.getD a []).getD b 0) == ((GL.getD b []).getD a 0))) = true := by decide\n")
    out.append("/-- x pairs integrally with L: (GL * tx3)_i = 3 (x . b_i) is divisible by 3. -/")
    out.append("theorem x_in_Ldual : allMod3 (matVec GL tx3) = true := by decide\n")
    out.append("/-- x is not in L: some coordinate of 3x is not divisible by 3 (so x has order 3 in L^#/L). -/")
    out.append("theorem x_not_in_L : allMod3 tx3 = false := by decide\n")
    out.append("/-- The reduction x = S_Q/3 mod L: 3x - S_Q is in 3L. -/")
    out.append("theorem x_minus_SQ_third : allMod3 (subV tx3 tSQ) = true := by decide\n")
    out.append("/-- S_Q pairs into 3Z with all of L (S_Q/3 in L^#), and S_Q is not in 3L. -/")
    out.append("theorem SQ_third_dual : allMod3 (matVec GL tSQ) = true ∧ allMod3 tSQ = false := by decide\n")
    out.append("/-- x.x = 148 and x.c2 = 312 (scaled: 9 x.x and 3 x.c2). -/")
    out.append("theorem x_square : dot tx3 (matVec GL tx3) = 9 * 148 := by decide\n")
    out.append("theorem x_c2 : dot tx3 (matVec GL tc2) = 3 * 312 := by decide\n")
    out.append("/-- Necessary conditions decidable in L hold: x.x in Z and the Wu parity x.x = x.c2 mod 2. -/")
    out.append("theorem wu_parity : (148 - 312 : Int) % 2 = 0 := by decide\n")
    names = ["GL_dims", "GL_symmetric", "x_in_Ldual", "x_not_in_L", "x_minus_SQ_third", "SQ_third_dual",
             "x_square", "x_c2", "wu_parity"]
    return "\n".join(out), names


HEADER = '''/-
Wave 17 Track 17B: pure-Init Lean 4.36.0 certificates (generated by make_lean.py; do not edit by hand).

What this file proves, from integer data exported by the Python modules:
  * Stop/go (P39): on the Z-basis of the toric divisor-product lattice L (Gram matrix GL, rank 33),
    x = G4 + c2/2 pairs integrally with L, is not in L, 3x - S_Q is in 3L (so x = S_Q/3 mod L),
    S_Q/3 is in L^# but S_Q is not in 3L, x.x = 148, x.c2 = 312 and the Wu parity holds.
  * tau_*: for the pinned P39 fan and for every base claimed below 24, an exact Handelman certificate
    D * Kbar.J.J = D * 2 tau_* + sum (D mu_i) L_i + sum (D p_ij) L_i L_j  (L_i = C_i.J - 1, mu, p >= 0)
    gives 1/2 Kbar.J.J >= tau_* for every rational J with J.C_i >= 1 on all listed Mori generators C_i,
    and an integer J_* attains it (feasible, value exact).  The expanded polynomial is tied to the
    matrix MK on all polarisation points.

What it does NOT prove: the intersection numbers, the Mori generators, the lattice data and the cycle
pairings themselves (exact Python: localization + FLINT), that the listed generators span the Mori
cone, the determinant/discriminant of GL, and anything about cycles outside L.  The stop/go verdict
(OPEN) is not a theorem here; only the arithmetic facts it rests on are.
-/

namespace Track17B

def dot : List Int → List Int → Int
  | a :: as, b :: bs => a * b + dot as bs
  | _, _ => 0

def addV : List Int → List Int → List Int
  | a :: as, b :: bs => (a + b) :: addV as bs
  | _, _ => []

def subV : List Int → List Int → List Int
  | a :: as, b :: bs => (a - b) :: subV as bs
  | _, _ => []

def matVec (M : List (List Int)) (v : List Int) : List Int := M.map (fun r => dot r v)

def unitV (n a : Nat) : List Int := (List.range n).map (fun i => if i = a then 1 else 0)
'''


def main():
    with open(os.path.join(HERE, "results", "tau_certificates.json")) as fh:
        certs = json.load(fh)
    with open(os.path.join(HERE, "results", "p39_stopgo_raw.json")) as fh:
        lat = json.load(fh)["lattice_export"]
    parts = [HEADER]
    names = []
    s, nm = stopgo_section(lat)
    parts.append(s)
    names += nm
    for c in certs:
        tag = "P39" if c["name"] == "P39_pinned" else c["name"].replace("-", "_")
        s, nm = tau_section(c, tag)
        parts.append(s)
        names += nm
    parts.append("end Track17B\n")
    parts += [f"#print axioms Track17B.{n}" for n in names]
    os.makedirs(os.path.join(HERE, "lean"), exist_ok=True)
    with open(os.path.join(HERE, "lean", "Track17B.lean"), "w") as fh:
        fh.write("\n".join(parts) + "\n")
    print("theorems", len(names))


if __name__ == "__main__":
    main()
