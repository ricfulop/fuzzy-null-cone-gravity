"""Generate and check lean/T17C.lean (Lean 4.36.0, pure Init, no sorry, no native_decide).

What the Lean file proves, and what it does not:
  T1  Tail arithmetic, for all A, n (over Rat, by induction):
        sum_{J=A+1}^{A+n} (2J+1)/(J^2 (J+1)^2) = 1/(A+1)^2 - 1/(A+n+1)^2  <=  1/(A+1)^2,
      the telescoping step of the Parseval spin-tail bound (tail.py). Cauchy-Schwarz, Parseval
      and the integrals N_f(x) are NOT formalized; their rigorous values come from Arb (tailcert.py).
  T2  Tail aggregation for the ray-0 outside certificate: Lean recomputes, from the exported dyadic
      x, dx, lam and the rational lower bound pi_low < pi, every kappa_up(x) = 2 dx/(pi_low lam x^4),
      multiplies by the exported Arb upper bounds sum_f sqrt(2 N_f(x)) and 1/(J_A(x)+1), sums the 73
      nodes and checks the result is <= the tail bound used by the certificate.
  T3  Explicit support on mass node 0 of the ray-0 certificate (cone signs): Lean pairs the exact
      separator with every exported integer row of the 1,000 explicit states at x = 1 (scalars: positive
      part; 2x2 blocks: the exact positive-trace upper bound with an integer square-root witness
      r^2 >= (e-o)^2 + m^2), multiplies by the caps and checks each chunk value; the node-0 total
      is defined in Lean as the sum of the proved chunk values.
  T4  Farkas inequality of the ray-0 certificate: y.b(center) + t_cert y.Cd >= sigma + Tail, with
      sigma the exact explicit support over all 73 nodes (exported; node 0 rechecked by T3, which
      shows node 0 <= sigma). Lean recomputes y.b(center) and y.Cd from the exported integer
      separator, its denominator, the dyadic source, the contact matrix, the centre and the direction.
  T5  A full exact witness at the 16C centre: every scalar box, every lower and capped upper 2x2 PSD
      cone, and all 38 moment rows: Lean multiplies every exported integer row entry by the weights
      and checks the row against src_r + sum_i C_ri g_i, recomputed in Lean from the dyadic data.
      The moment rows use the concatenation of the same weight chunks that the box and PSD checks use.
Lean does not formalize the float-to-dyadic export, the quadrature or the physics.

Mutations are compiled on reduced files: CORE plus the theorems that use the mutated definition and
their definition closure. Each has an unmutated control that must compile, and each is live by
construction (it changes a value that the kept theorem evaluates).

Usage: python lean_build.py --cache DIR
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
from fractions import Fraction as F
from math import lcm
from pathlib import Path

import numpy as np

import certify as cf
import csmodel as cs
import outside as od
import separator as sep

HERE = Path(__file__).resolve().parent
LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
OUT = HERE / "lean" / "T17C.lean"
CHUNK = 60

CORE = r'''import Init

set_option warningAsError true
set_option maxRecDepth 200000
set_option maxHeartbeats 0

/-! ## T1. Telescoping tail weight -/

def tailW (A : Nat) : Nat → Rat
  | 0 => 0
  | n + 1 => tailW A n + (2 * ((A + n + 1 : Nat) : Rat) + 1) /
      ((((A + n + 1 : Nat) : Rat) * ((A + n + 1 : Nat) : Rat)) * ((((A + n + 2 : Nat) : Rat)) * (((A + n + 2 : Nat) : Rat))))

theorem tail_step (J : Rat) (hJ : 0 < J) :
    (2 * J + 1) / ((J * J) * ((J + 1) * (J + 1))) = 1 / (J * J) - 1 / ((J + 1) * (J + 1)) := by
  have h1 : J * J ≠ 0 := by
    have := Rat.mul_pos hJ hJ
    grind
  have h2 : (J + 1) * (J + 1) ≠ 0 := by
    have hp : 0 < J + 1 := by grind
    have := Rat.mul_pos hp hp
    grind
  grind

theorem tail_telescope (A n : Nat) :
    tailW A n = 1 / (((A + 1 : Nat) : Rat) * ((A + 1 : Nat) : Rat)) - 1 / (((A + n + 1 : Nat) : Rat) * ((A + n + 1 : Nat) : Rat)) := by
  induction n with
  | zero => simp only [tailW, Nat.add_zero]; grind
  | succ k ih =>
    rw [tailW, ih]
    have hpos : (0 : Rat) < ((A + k + 1 : Nat) : Rat) := by
      have : (0 : Nat) < A + k + 1 := by omega
      exact_mod_cast this
    have hc : ((A + k + 2 : Nat) : Rat) = ((A + k + 1 : Nat) : Rat) + 1 := by push_cast; grind
    rw [hc, tail_step _ hpos]
    have hc2 : ((A + (k + 1) + 1 : Nat) : Rat) = ((A + k + 1 : Nat) : Rat) + 1 := by push_cast; grind
    rw [hc2]
    grind

theorem one_div_pos' (x : Rat) (hx : 0 < x) : 0 < 1 / x := by
  apply Classical.byContradiction
  intro hn
  have h0 : 0 ≤ -(1 / x) := by grind
  have h1 := Rat.mul_nonneg (Rat.le_of_lt hx) h0
  have h2 : x ≠ 0 := by grind
  have h3 : x * (1 / x) = 1 := by grind
  grind

theorem tail_le (A n : Nat) : tailW A n ≤ 1 / (((A + 1 : Nat) : Rat) * ((A + 1 : Nat) : Rat)) := by
  rw [tail_telescope]
  have hp : (0 : Rat) < ((A + n + 1 : Nat) : Rat) := by
    have : (0 : Nat) < A + n + 1 := by omega
    exact_mod_cast this
  have := one_div_pos' _ (Rat.mul_pos hp hp)
  grind

/-! ## Integer helpers -/

def dot : List Int → List Int → Int
  | a :: as, b :: bs => a * b + dot as bs
  | _, _ => 0

def posPart (v : Int) : Int := if 0 < v then v else 0

def dotQ : List Int → List Rat → Rat
  | a :: as, b :: bs => (a : Rat) * b + dotQ as bs
  | _, _ => 0

def sumQ : List Rat → Rat
  | a :: as => a + sumQ as
  | [] => 0

/-- scalar states: sum of (y.row)_+ * cap_mantissa * 2^shift -/
def suppScalars (Y : List Int) : List (List Int) → List Int → List Nat → Int
  | r :: rs, c :: cs, s :: ss => posPart (dot Y r) * c * 2 ^ s + suppScalars Y rs cs ss
  | _, _, _ => 0

/-- twice the positive-trace upper bound of [[e, m/2], [m/2, o]], given r with r^2 >= (e-o)^2 + m^2 -/
def blockNum (e o m r : Int) : Int :=
  if e + o ≤ 0 ∧ 0 ≤ 4 * e * o - m * m then 0
  else if 0 ≤ 4 * e * o - m * m then 2 * (e + o)
  else (e + o) + r

def blockROk (e o m r : Int) : Bool := decide (0 ≤ r) && decide ((e - o) * (e - o) + m * m ≤ r * r)

def suppBlocks (Y : List Int) : List (List Int) → List (List Int) → List (List Int) → List Int → List Int → List Nat → Int
  | e :: es, o :: os, m :: ms, r :: rs, c :: cs, s :: ss =>
      posPart (blockNum (dot Y e) (dot Y o) (dot Y m) r) * c * 2 ^ s + suppBlocks Y es os ms rs cs ss
  | _, _, _, _, _, _ => 0

def blocksROk (Y : List Int) : List (List Int) → List (List Int) → List (List Int) → List Int → Bool
  | e :: es, o :: os, m :: ms, r :: rs => blockROk (dot Y e) (dot Y o) (dot Y m) r && blocksROk Y es os ms rs
  | [], [], [], [] => true
  | _, _, _, _ => false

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

def tailSum : List Rat → List Rat → List Rat → List Nat → Rat → Rat → Rat
  | x :: xs, dx :: dxs, s :: ss, j :: js, lam, piLow =>
      2 * dx / (piLow * lam * (x * x * x * x)) * s / ((j : Rat) + 1) + tailSum xs dxs ss js lam piLow
  | _, _, _, _, _, _ => 0
'''


def lint(xs):
    return "[" + ", ".join(str(int(v)) for v in xs) + "]"


def lrat(q):
    q = F(q)
    return f"({q.numerator} / {q.denominator} : Rat)" if q.denominator != 1 else f"({q.numerator} : Rat)"


def lrats(xs):
    return "[" + ", ".join(lrat(v) for v in xs) + "]"


def chunks(n, size=CHUNK):
    return [(i, min(i + size, n)) for i in range(0, n, size)]


def node0_data(S, Yint):
    """Integer rows of node-0 states relative to their own minimal exponent, plus exact shifts."""
    x0 = S["nodes"][0][0]
    sc_ids = np.flatnonzero(S["sc_meta"][:, 2] == x0)
    bl_ids = np.flatnonzero(S["bl_meta"][:, 2] == x0)
    M, E = cf._mant_exp(S["sc_rows"][sc_ids])
    sc = []
    for i, gi in enumerate(sc_ids):
        e0 = int(E[i][M[i] != 0].min())
        row = [int(M[i, j]) << int(E[i, j] - e0) if M[i, j] else 0 for j in range(38)]
        mc, ec = cf._dy(S["sc_cap"][gi])
        sc.append((row, mc, e0 + ec))
    bl = []
    for gi in bl_ids:
        rows3 = S["bl_rows"][gi]
        M3, E3 = cf._mant_exp(rows3)
        k = int(E3[M3 != 0].min())
        r3 = [[int(M3[c, j]) << int(E3[c, j] - k) if M3[c, j] else 0 for j in range(38)] for c in range(3)]
        e_, o_, m_ = (sum(a * b for a, b in zip(Yint, r)) for r in r3)
        r = cf._sqrt_up((e_ - o_) ** 2 + m_ * m_)
        mc, ec = cf._dy(S["bl_cap"][gi])
        bl.append((r3, r, mc, k - 1 + ec))
    emin = min([s for _, _, s in sc] + [s for *_, s in bl])
    return sc, bl, emin, sc_ids, bl_ids


def section_ray0(cache):
    cert = json.loads((HERE / "certs" / "outside_b300_j1000_ray00.json").read_text())
    S, _ = od.load(cache, 300.0, 1000)
    y = [F(v) for v in cert["y"]]
    Yint, D = cf.common_den(y)
    assert D == int(cert["D"])
    lines = ["/-! ## T2-T4. Ray-0 outside certificate (complete-spin hybrid model H(300, 1000)) -/",
             f"def sepY : List Int := {lint(Yint)}", f"def sepD : Int := {D}"]
    # T3 node 0
    sc, bl, emin, sc_ids, bl_ids = node0_data(S, Yint)
    total_sc, total_bl = 0, 0
    names, vnames, mut_row = [], [], None
    for k, (a, b) in enumerate(chunks(len(sc))):
        part = sc[a:b]
        val = sum(max(sum(p * q for p, q in zip(Yint, r)), 0) * c * (1 << (s - emin)) for r, c, s in part)
        total_sc += val
        if mut_row is None:  # first support row (positive pairing): the live node-0 mutation target
            for i, (r, c, s) in enumerate(part):
                if sum(p * q for p, q in zip(Yint, r)) > 0 and c > 0:
                    mut_row = dict(chunk=k, row=i, entry=next(j for j, v in enumerate(Yint) if v != 0))
                    break
        lines.append(f"def scR{k} : List (List Int) := [{', '.join(lint(r) for r, _, _ in part)}]")
        lines.append(f"def scC{k} : List Int := {lint(c for _, c, _ in part)}")
        lines.append(f"def scS{k} : List Nat := {lint(s - emin for _, _, s in part)}")
        lines.append(f"def scV{k} : Int := {val}")
        lines.append(f"theorem scSupp{k} : suppScalars sepY scR{k} scC{k} scS{k} = scV{k} := by decide +kernel")
        names.append(f"scSupp{k}")
        vnames.append(f"scV{k}")
    assert mut_row is not None
    for k, (a, b) in enumerate(chunks(len(bl))):
        part = bl[a:b]
        val = 0
        for r3, r, c, s in part:
            e_, o_, m_ = (sum(p * q for p, q in zip(Yint, rr)) for rr in r3)
            if e_ + o_ <= 0 and 4 * e_ * o_ - m_ * m_ >= 0:
                num2 = 0
            elif 4 * e_ * o_ - m_ * m_ >= 0:
                num2 = 2 * (e_ + o_)
            else:
                num2 = e_ + o_ + r
            val += max(num2, 0) * c * (1 << (s - emin))
        total_bl += val
        for c_, nm in ((0, "E"), (1, "O"), (2, "M")):
            lines.append(f"def bl{nm}{k} : List (List Int) := [{', '.join(lint(r3[c_]) for r3, _, _, _ in part)}]")
        lines.append(f"def blR{k} : List Int := {lint(r for _, r, _, _ in part)}")
        lines.append(f"def blC{k} : List Int := {lint(c for _, _, c, _ in part)}")
        lines.append(f"def blS{k} : List Nat := {lint(s - emin for *_, s in part)}")
        lines.append(f"def blV{k} : Int := {val}")
        lines.append(f"theorem blROk{k} : blocksROk sepY blE{k} blO{k} blM{k} blR{k} = true := by decide +kernel")
        lines.append(f"theorem blSupp{k} : suppBlocks sepY blE{k} blO{k} blM{k} blR{k} blC{k} blS{k} = blV{k} := by decide +kernel")
        names += [f"blROk{k}", f"blSupp{k}"]
        vnames.append(f"blV{k}")
    node0 = F(total_sc + total_bl) * (F(2) ** emin) / D
    sig0 = cf.support_upper(Yint, D, S["sc_rows"][sc_ids], S["sc_cap"][sc_ids], S["bl_rows"][bl_ids], S["bl_cap"][bl_ids])
    # Both are exact upper bounds of the same node-0 support; they differ only in the scale at which the
    # upward integer square root of the block discriminant is taken (row scale here, pairing scale in
    # certify.support_upper). The Lean value must not exceed the one the certificate counted.
    assert node0 <= sig0 and sig0 - node0 <= sig0 / 10 ** 9, (float(node0), float(sig0))
    node0_vs_certificate = dict(lean=str(node0), certificate=str(sig0), relative_gap=float((sig0 - node0) / sig0))
    # T2 tail aggregation
    nodes = S["nodes_list"]
    work = Path(cache) / "work_lean"
    work.mkdir(exist_ok=True)
    tc = od.run_tailcert(y, nodes, work)
    svals = [sum((F(t[f]["sqrt2N_upper"]) for f in ("eq", "opp", "mix")), F(0)) for t in tc["nodes"]]
    T, _ = cf.tail_upper(nodes, tc, cs.LAM)
    assert T == F(cert["tail_upper"]), "tail recomputation differs from the certificate"
    lines += [f"def tX : List Rat := {lrats(F(n['x']) for n in nodes)}",
              f"def tDX : List Rat := {lrats(F(n['dx']) for n in nodes)}",
              f"def tS : List Rat := {lrats(svals)}",
              f"def tJ : List Nat := {lint(n['J_A'] for n in nodes)}",
              f"def lam : Rat := {lrat(F(cs.LAM))}",
              f"def piLow : Rat := {lrat(cf.PI_LOW)}",
              f"def tailClaim : Rat := {lrat(T)}",
              "theorem tail_aggregate : tailSum tX tDX tS tJ lam piLow ≤ tailClaim := by decide +kernel"]
    names.append("tail_aggregate")
    # T4 Farkas
    sig = F(cert["sigma_explicit_upper"])
    src, C = sep.source_and_contacts()
    srcq = [F(float(v)) for v in src]
    colq = [[F(float(C[j, i])) for j in range(len(srcq))] for i in range(4)]
    g, d = list(sep.CENTER), [F(v) for v in cert["direction"]]
    yb = (sum((a * b for a, b in zip(Yint, srcq)), F(0)) + sum((gi * sum((a * b for a, b in zip(Yint, col)), F(0))
                                                                for gi, col in zip(g, colq)), F(0))) / D
    ycd = sum((di * sum((a * b for a, b in zip(Yint, col)), F(0)) for di, col in zip(d, colq)), F(0)) / D
    assert yb == F(cert["y_dot_b_center"]) and ycd == F(cert["y_dot_Cd"]), "y.b / y.Cd recomputation differs"
    # live separator mutation target: an entry whose +1 changes D * y.b(center)
    sep_entry = next(j for j in range(len(Yint)) if srcq[j] + sum((gi * col[j] for gi, col in zip(g, colq)), F(0)) != 0)
    lines += [f"def srcV : List Rat := {lrats(srcq)}",
              "def conV : List (List Rat) := [" + ", ".join(lrats(col) for col in colq) + "]",
              f"def gCenter : List Rat := {lrats(g)}",
              f"def dRay : List Rat := {lrats(d)}",
              f"def sigmaAll : Rat := {lrat(sig)}",
              f"def node0Total : Int := {' + '.join(vnames)}",
              f"def node0Scale : Rat := {lrat(F(2) ** emin / D)}",
              f"def yDotBCenter : Rat := {lrat(F(cert['y_dot_b_center']))}",
              f"def yDotCd : Rat := {lrat(F(cert['y_dot_Cd']))}",
              f"def tCert : Rat := {lrat(F(cert['t_out_certified']))}",
              "theorem yb_link : yDotBCenter * (sepD : Rat) =\n"
              "    dotQ sepY srcV + sumQ (List.zipWith (fun g col => g * dotQ sepY col) gCenter conV) := by decide +kernel",
              "theorem ycd_link : yDotCd * (sepD : Rat) =\n"
              "    sumQ (List.zipWith (fun d col => d * dotQ sepY col) dRay conV) := by decide +kernel",
              "theorem node0_le_sigma : (node0Total : Rat) * node0Scale ≤ sigmaAll := by decide +kernel",
              "theorem farkas_ray0 : sigmaAll + tailClaim ≤ yDotBCenter + tCert * yDotCd := by decide +kernel",
              "theorem farkas_ray0_strict (t : Rat) (ht : tCert < t) (hpos : 0 < yDotCd) :\n"
              "    sigmaAll + tailClaim < yDotBCenter + t * yDotCd := by\n"
              "  have h := farkas_ray0\n  have h2 : tCert * yDotCd < t * yDotCd := by\n"
              "    have := Rat.mul_pos (show 0 < t - tCert by grind) hpos\n    grind\n  grind"]
    names += ["yb_link", "ycd_link", "node0_le_sigma", "farkas_ray0", "farkas_ray0_strict"]
    info = dict(node0_scalars=len(sc), node0_blocks=len(bl), node0_total_value=float(node0),
                tail_upper=float(T), sigma=float(sig), t_cert=cert["t_out_certified"],
                node0_vs_certificate=node0_vs_certificate, mutation_row=mut_row, mutation_sep_entry=sep_entry)
    return "\n".join(lines), names, info


def section_witness(cache, wpath):
    rec = json.loads(Path(wpath).read_text())
    S, _ = od.load(cache, 300.0, 1000)
    src, C = sep.source_and_contacts()
    N, B = (np.array(v, dtype=int) for v in rec["ids"])
    q = [F(v) for v in rec["weights"]]
    ns, nb = len(N), len(B)
    assert len(q) == ns + 3 * nb
    g = [F(rec["fixed"][str(i)]) for i in range(4)]
    cn, cp = [F(float(c)) for c in S["sc_cap"][N]], [F(float(c)) for c in S["bl_cap"][B]]
    # common scale for weights and caps
    L = lcm(*(v.denominator for v in q + cn + cp))
    Wq = [int(v * L) for v in q]
    lines = ["/-! ## T5. Exact witness at the 16C centre (all 38 moment rows, every cone) -/",
             f"def wScale : Int := {L}"]
    names = []
    for k, (a, b) in enumerate(chunks(ns, 200)):
        lines.append(f"def ws{k} : List Int := {lint(Wq[a:b])}")
        lines.append(f"def wc{k} : List Int := {lint(int(c * L) for c in cn[a:b])}")
        lines.append(f"theorem box{k} : boxOk ws{k} wc{k} = true := by decide +kernel")
        names.append(f"box{k}")
    wa, wb, ww = Wq[ns:ns + nb], Wq[ns + nb:ns + 2 * nb], Wq[ns + 2 * nb:]
    for k, (a, b) in enumerate(chunks(nb, 200)):
        lines.append(f"def wa{k} : List Int := {lint(wa[a:b])}")
        lines.append(f"def wb{k} : List Int := {lint(wb[a:b])}")
        lines.append(f"def ww{k} : List Int := {lint(ww[a:b])}")
        lines.append(f"def wcb{k} : List Int := {lint(int(c * L) for c in cp[a:b])}")
        lines.append(f"theorem psd{k} : blockOk wa{k} wb{k} ww{k} wcb{k} = true := by decide +kernel")
        names.append(f"psd{k}")
    # one weight vector: the moment rows use exactly the chunks that the box and PSD checks use
    parts = ([(f"ws{k}", Wq[a:b]) for k, (a, b) in enumerate(chunks(ns, 200))] +
             [(f"{p}{k}", v[a:b]) for p, v in (("wa", wa), ("wb", wb), ("ww", ww)) for k, (a, b) in enumerate(chunks(nb, 200))])
    assert [w for _, v in parts for w in v] == Wq
    lines.append("def wAll : List Int := " + " ++ ".join(n for n, _ in parts))
    lines.append(f"def gW : List Rat := {lrats(g)}")
    A = np.column_stack([S["sc_rows"][N].T, S["bl_rows"][B][:, 0, :].T, S["bl_rows"][B][:, 1, :].T, S["bl_rows"][B][:, 2, :].T])
    mut_moment = None
    for r in range(38):
        Mr, Er = cf._mant_exp(A[r])
        e0 = int(Er[Mr != 0].min())
        ints = [int(m) << int(e - e0) if m else 0 for m, e in zip(Mr.tolist(), Er.tolist())]
        if mut_moment is None and ints[0] != 0:  # weight 0 (in ws0) enters this row: live witness mutation
            mut_moment = r
        lhs = sum(a * w for a, w in zip(ints, Wq))
        rhs = F(float(src[r])) + sum((F(float(C[r, i])) * g[i] for i in range(4)), F(0))
        assert F(lhs) * F(2) ** e0 / L == rhs, f"row {r}"
        lines.append(f"def row{r} : List Int := {lint(ints)}")
        lines.append(f"def src{r} : Rat := {lrat(F(float(src[r])))}")
        lines.append(f"def con{r} : List Rat := {lrats(F(float(C[r, i])) for i in range(4))}")
        lines.append(f"theorem moment{r} : ((dot row{r} wAll : Int) : Rat) * {lrat(F(2) ** e0)} / (wScale : Rat) =\n"
                     f"    src{r} + (List.zipWith (fun a b => a * b) con{r} gW).foldl (fun s v => s + v) 0 := by decide +kernel")
        names.append(f"moment{r}")
    assert mut_moment is not None
    info = dict(witness=str(Path(wpath).name), scalars=ns, blocks=nb, rows=38, wilson=[str(v) for v in g],
                weight_vector="wAll = " + " ++ ".join(n for n, _ in parts), mutation_moment_row=mut_moment)
    return "\n".join(lines), names, info


def run(code):
    p = subprocess.run([str(LEAN), "--stdin"], input=code, capture_output=True, text=True,
                       env={"ELAN_OFFLINE": "1", "PATH": "/usr/bin:/bin"})
    return p.returncode, p.stdout + p.stderr


ITEM_START = re.compile(r"^(def|theorem|/-!)\b")
IDENT = re.compile(r"[A-Za-z_][A-Za-z0-9_']*")


def split_items(text):
    """Top-level items of a section (def, theorem, doc header); continuation lines stay with their item."""
    items = []
    for line in text.splitlines():
        if ITEM_START.match(line) or not items:
            items.append([line])
        else:
            items[-1].append(line)
    out = []
    for it in items:
        body = "\n".join(it)
        m = re.match(r"^(def|theorem)\s+([^\s:(]+)", body)
        out.append((m[1] if m else "doc", m[2] if m else None, body))
    return out


def reduced(core, body_sections, keep):
    """CORE + the kept theorems + the closure of the section definitions they use, in file order."""
    items = [it for sec in body_sections for it in split_items(sec)]
    defs = {n: b for kind, n, b in items if kind == "def"}
    frontier = [b for kind, n, b in items if kind == "theorem" and n in keep]
    assert len(frontier) == len(keep), keep
    need = set(keep)
    while frontier:
        for tok in set(IDENT.findall(frontier.pop())):
            if tok in defs and tok not in need:
                need.add(tok)
                frontier.append(defs[tok])
    body = [b for kind, n, b in items if kind != "doc" and n in need]
    return core + "\n\n" + "\n".join(body) + "\n\n" + "".join(f"#print axioms {x}\n" for x in keep)


def _sub_rat(pat, delta):
    def f(code):
        def g(m):
            v = F(int(m[2]), int(m[4]))
            v -= delta(v)
            return f"{m[1]}{v.numerator}{m[3]}{v.denominator}"
        return re.sub(pat, g, code, count=1)
    return f


def _bump_list(name, path):
    """+1 on one entry of the integer list literal `def <name> : ... := [...]` (path = nested indices)."""
    def f(code):
        out = []
        for line in code.split("\n"):
            if line.startswith(f"def {name} : "):
                head, lit = line.split(" := ", 1)
                v = json.loads(lit)
                t = v
                for i in path[:-1]:
                    t = t[i]
                t[path[-1]] += 1
                line = head + " := " + json.dumps(v)
            out.append(line)
        return "\n".join(out)
    return f


TAIL_LE = (r"(theorem tail_le \(A n : Nat\) : tailW A n ≤ 1 / \(\(\(A \+ )1( : Nat\) : Rat\) \* \(\(A \+ )1",
           r"\g<1>2\g<2>2")


def mutation_specs(info):
    """name -> (mutation of the reduced text, kept theorems); each changes a value a kept theorem evaluates."""
    r0, w = info["ray0"], info["witness"]
    mr = r0["mutation_row"]
    return {
        "tail_le weakened to strict bound 1/(A+2)^2": (lambda c: re.sub(*TAIL_LE, c, count=1), []),
        "tail claim lowered by 1/2^40 (relative)": (
            _sub_rat(r"(def tailClaim : Rat := \()(-?\d+)( / )(\d+)", lambda v: abs(v) / (1 << 40)), ["tail_aggregate"]),
        "t_cert lowered by 1": (_sub_rat(r"(def tCert : Rat := \()(-?\d+)( / )(\d+)", lambda v: 1), ["farkas_ray0"]),
        "node-0 support row entry +1": (_bump_list(f"scR{mr['chunk']}", [mr["row"], mr["entry"]]), [f"scSupp{mr['chunk']}"]),
        "separator entry +1": (_bump_list("sepY", [r0["mutation_sep_entry"]]), ["yb_link"]),
        "witness weight 0 (chunk ws0) +1": (_bump_list("ws0", [0]), ["box0", f"moment{w['mutation_moment_row']}"]),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True)
    ap.add_argument("--witness", default=str(HERE / "certs" / "inside_b300_j1000_center.json"))
    a = ap.parse_args()
    names = ["tail_step", "tail_telescope", "one_div_pos'", "tail_le"]
    sections, info = [CORE], {}
    s, n, i = section_ray0(a.cache); sections.append(s); names += n; info["ray0"] = i
    s, n, i = section_witness(a.cache, a.witness); sections.append(s); names += n; info["witness"] = i
    code = "\n\n".join(sections) + "\n\n" + "\n".join(f"#print axioms {x}" for x in names) + "\n"
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text(code)
    muts = []
    for key, (fn, keep) in mutation_specs(info).items():
        rcode = reduced(CORE, sections[1:], keep)
        mcode = fn(rcode)
        assert mcode != rcode, key
        crc, clog = run(rcode)
        mrc, mlog = run(mcode)
        muts.append(dict(mutation=key, kept_theorems=keep, reduced_bytes=len(rcode.encode()),
                         control_exit_code=crc, control_errors=clog.count("error"), control_warnings=clog.count("warning"),
                         exit_code=mrc, rejected=bool(crc == 0 and mrc != 0 and "error" in mlog),
                         first_error=next((l[:200] for l in mlog.splitlines() if "error" in l), None)))
        print(json.dumps(muts[-1]), flush=True)
    rc, log = run(code)
    (HERE / "lean" / "lean_log.txt").write_text(log)
    axioms = set()
    for line in log.splitlines():
        m = re.search(r"depends on axioms: \[(.*)\]", line)
        if m:
            axioms.update(x.strip() for x in m[1].split(","))
    status = dict(lean=str(LEAN), version=subprocess.check_output([str(LEAN), "--version"], text=True).strip(),
                  exit_code=rc, warnings=log.count("warning"), errors=log.count("error"),
                  sorry=len(re.findall(r"\bsorry\b", code)), native_decide=len(re.findall(r"native_decide", code)),
                  theorems=len(re.findall(r"^theorem ", code, re.M)), axioms=sorted(axioms),
                  file_bytes=len(code.encode()), lean_sha256=hashlib.sha256(code.encode()).hexdigest(),
                  mutation_mode="reduced files: CORE + kept theorems + their definition closure; unmutated control must compile",
                  mutations=muts, sections=info)
    (HERE / "results" / "lean_status.json").write_text(json.dumps(status, indent=1, allow_nan=False) + "\n")
    print(json.dumps({k: status[k] for k in ("exit_code", "warnings", "errors", "sorry", "theorems", "axioms")}))


if __name__ == "__main__":
    main()
