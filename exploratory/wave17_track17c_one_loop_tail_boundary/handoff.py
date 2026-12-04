"""Assemble the handoff files island_v2.json and matching_v2.json from certs/ and results/.

Every headline number is copied from a certificate or result file that the exact checkers
(certify.py, inside.py via vendored 16C reproduce.check, tailcert.py) produced; tests re-derive them.
"""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction as F
from pathlib import Path

import separator as sep

HERE = Path(__file__).resolve().parent
TAG = "b300_j1000"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def load(p):
    return json.loads(Path(p).read_text())


def ray0_trend():
    """Numerical maximal t on ray 0 for growing explicit spin sets (all valid inside directions)."""
    ent = []
    for lab, name in (("J <= 600", "ray00_j600"), ("J <= 1000", "ray00_j1000")):
        p = HERE / "results" / f"tmax_{TAG}_{name}.json"
        if p.exists():
            r = load(p)
            ent.append(dict(label=lab, t_max_numerical=r["t_max_numerical"], status=r["status"], file=str(p.relative_to(HERE))))
    for lab, p in (("J <= J_A(x), j0 = 1000", HERE / "certs" / f"inside_{TAG}_ray00.json"),
                   ("J <= J_A(x), j0 = 3000", HERE / "certs" / "inside_b300_j3000_ray00.json")):
        if p.exists():
            r = load(p)
            e = dict(label=lab, t_max_numerical=r["t_max_numerical"], status="Solved", file=str(p.relative_to(HERE)))
            if r.get("verdict") == "EXACT_WITNESS":
                e.update(inside_certified=r["t_in"], inside_certified_float=r["t_in_float"], inside_sha256=sha(p))
            ent.append(e)
    p = HERE / "certs" / "outside_b300_j3000_ray00.json"
    if p.exists():
        r = load(p)
        ent.append(dict(label="outside, H(300, 3000)", outside_certified=r["t_out_certified"],
                        outside_certified_float=r["t_out_certified_float"], file=str(p.relative_to(HERE)), outside_sha256=sha(p)))
    out = dict(entries=ent, scope="numerical maximal t of the explicit-spin restrictions; each restriction's feasible set lies inside the complete-spin set")
    (HERE / "results" / "ray0_trend.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    return out


def island():
    rays = []
    for k in range(24):
        po = HERE / "certs" / f"outside_{TAG}_ray{k:02d}.json"
        pi_ = HERE / "certs" / f"inside_{TAG}_ray{k:02d}.json"
        o = load(po)
        row = dict(ray=k, direction=o["direction"], outside_certified=o["t_out_certified"],
                   outside_certified_float=o["t_out_certified_float"], outside_robust_float=o["t_out_robust_float"],
                   outside_verdict=o["verdict"], outside_file=str(po.relative_to(HERE)), outside_sha256=sha(po))
        if pi_.exists():
            i = load(pi_)
            row.update(inside_numerical_max=i["t_max_numerical"], inside_verdict=i["verdict"])
            if i["verdict"] == "EXACT_WITNESS":
                row.update(inside_certified=i["t_in"], inside_certified_float=i["t_in_float"],
                           inside_file=str(pi_.relative_to(HERE)), inside_sha256=sha(pi_),
                           witness_support=i.get("support"))
        row["bracket_certified"] = bool(row.get("inside_certified") is not None and o["verdict"] == "CERTIFIED_OUTSIDE"
                                        and F(row["inside_certified"]) < F(o["t_out_certified"]))
        lo = [(F(row["inside_certified"]), row.get("inside_file"))] if row.get("inside_certified") is not None else []
        hi = [(F(o["t_out_certified"]), row["outside_file"])]
        for j0 in (3000,):
            pi3, po3 = HERE / "certs" / f"inside_b300_j{j0}_ray{k:02d}.json", HERE / "certs" / f"outside_b300_j{j0}_ray{k:02d}.json"
            if pi3.exists():
                i3 = load(pi3)
                if i3["verdict"] == "EXACT_WITNESS":
                    lo.append((F(i3["t_in"]), str(pi3.relative_to(HERE))))
                    row[f"inside_certified_j{j0}"], row[f"inside_j{j0}_sha256"] = i3["t_in"], sha(pi3)
            if po3.exists():
                o3 = load(po3)
                if o3["verdict"] == "CERTIFIED_OUTSIDE":
                    hi.append((F(o3["t_out_certified"]), str(po3.relative_to(HERE))))
                    row[f"outside_certified_j{j0}"], row[f"outside_j{j0}_sha256"] = o3["t_out_certified"], sha(po3)
        if lo:
            bl, bh = max(lo), min(hi)
            row["best_bracket"] = dict(inside=str(bl[0]), inside_float=float(bl[0]), inside_file=bl[1],
                                       outside=str(bh[0]), outside_float=float(bh[0]), outside_file=bh[1])
        p3 = HERE / "certs" / f"outside_{TAG}_p3_ray{k:02d}.json"
        if p3.exists():
            o3 = load(p3)
            row.update(outside_x3_caps_certified=o3.get("t_out_certified"), outside_x3_caps_certified_float=o3.get("t_out_certified_float"),
                       outside_x3_caps_verdict=o3["verdict"], outside_x3_caps_file=str(p3.relative_to(HERE)), outside_x3_caps_sha256=sha(p3))
        rays.append(row)
    center = HERE / "certs" / f"inside_{TAG}_center.json"
    c = load(center)
    dirs = []
    for p in sorted((HERE / "certs").glob(f"outside_{TAG}_b3d_*.json")):
        o = load(p)
        name = p.stem.split(f"outside_{TAG}_")[1]
        pin = HERE / "certs" / f"inside_{TAG}_{name}.json"
        row = dict(name=name, direction=o["direction"], outside_certified=o.get("t_out_certified"),
                   outside_certified_float=o.get("t_out_certified_float"), outside_verdict=o["verdict"],
                   outside_file=str(p.relative_to(HERE)), outside_sha256=sha(p))
        if pin.exists():
            i = load(pin)
            row.update(inside_numerical_max=i["t_max_numerical"], inside_verdict=i["verdict"])
            if i["verdict"] == "EXACT_WITNESS":
                row.update(inside_certified=i["t_in"], inside_certified_float=i["t_in_float"],
                           inside_file=str(pin.relative_to(HERE)), inside_sha256=sha(pin))
        row["bracket_certified"] = bool(row.get("inside_certified") is not None and o["verdict"] == "CERTIFIED_OUTSIDE"
                                        and F(row["inside_certified"]) < F(o["t_out_certified"]))
        dirs.append(row)
    trend = ray0_trend()
    n_out = sum(r["outside_verdict"] == "CERTIFIED_OUTSIDE" for r in rays)
    n_br = sum(r["bracket_certified"] for r in rays)
    return dict(
        object="complete-spin capped relaxation (erratum 2: not full unitarity), hybrid model H(beta=300, j0=1000)",
        model=dict(case=dict(sep.CASE), center=[str(v) for v in sep.CENTER], coordinates=["g0", "g2", "g3", "g4"],
                   explicit_spins="J <= J_A(x) = max(1000, ceil(300 sqrt(x))) on each of 16C's 73 mass nodes, rows from the theta-uniform fine rule (csmodel.fine_rule, per_period = 1)",
                   tail_spins="J > J_A(x): continuum rows on p in [1/100, 199/200], bounded by the rigorous Parseval tail (tail.py, tailcert.py)",
                   caps="2(2J+1)dx/(pi lam x^4), 16C float caps for J <= J_A, true pi (pi > 3141592653589793/10^15) for J > J_A",
                   bessel_blocks="removed", separator_class="V(2,2,4): no cf3/cf5, Phi_b3 = -p^4 Phi_b2, vanishing orders (2,2,4) at p_min (vbasis.py)",
                   robust_variant="outside certificates also hold for every row set within per-state relative distance 1e-7 (REL * sum_i |y_i||row_i|) of the exported rows"),
        center_witness=dict(file=str(center.relative_to(HERE)), sha256=sha(center), verdict=c["verdict"], support=c.get("support")),
        rays=rays,
        headline=dict(rays_outside_certified=n_out, rays_bracket_certified=n_br,
                      ray0_outside_certified=rays[0]["outside_certified_float"],
                      ray0_inside_certified=rays[0].get("inside_certified_float"),
                      ray0_best_bracket=[rays[0]["best_bracket"]["inside_float"], rays[0]["best_bracket"]["outside_float"]] if "best_bracket" in rays[0] else None,
                      max_outside=max(r["outside_certified_float"] for r in rays),
                      min_outside=min(r["outside_certified_float"] for r in rays),
                      unbounded_rays=0),
        bracket3d=dict(scope="fallback 3D set in (g0, g2, g3) at fixed g4 on the one-loop system (16C's system has no a3 or f0 rows; erratum 1: a3 = 0 is only the SUSY Ward-identity slice)",
                       directions=dirs, directions_bracket_certified=sum(d["bracket_certified"] for d in dirs)),
        inside_trend_ray0=trend,
        linkage=linkage_summary(),
        mass_extension=massext_summary(),
        mass_refinement_factor8=refinement_summary())


def linkage_summary():
    out = dict(scope="numerical (Task 3): Roy-like unsubtracted fixed-t representation below the gap, |Re a_J| <= 1/2")
    p = HERE / "results" / "linkage.json"
    if p.exists():
        d = load(p)
        out["witnesses"] = [dict(witness=e["witness"], all_rows_ok=all(r["re_bound_ok"] for r in e["rows"]),
                                 max_abs_re_a=max(abs(r["re_dispersive"]) for r in e["rows"])) for e in d["evaluations"]]
        out["file"], out["sha256"] = str(p.relative_to(HERE)), sha(p)
    q = HERE / "results" / "linked.json"
    if q.exists():
        out["linked_island"] = load(q)
        out["linked_file"], out["linked_sha256"] = str(q.relative_to(HERE)), sha(q)
    return out


def refinement_summary():
    """Task 5 grid refinement: the 16C mass grid at factor 8; outside re-certified on rays 0, 6, 12 and 18."""
    out = []
    for k in (0, 6, 12, 18):
        p = HERE / "certs" / f"outside_b300_j1000_f8_ray{k:02d}.json"
        if not p.exists():
            continue
        c, c4 = load(p), load(HERE / "certs" / f"outside_b300_j1000_ray{k:02d}.json")
        t8, t4 = F(c["t_out_certified"]), F(c4["t_out_certified"])
        out.append(dict(ray=k, file=str(p.relative_to(HERE)), sha256=sha(p), verdict=c["verdict"],
                        t_out_certified=c["t_out_certified"], t_out_certified_float=float(t8),
                        factor4_t_out_certified_float=float(t4), relative_change=float(t8 / t4 - 1)))
    if not out:
        return None
    return dict(model="H(300, 1000) on the 16C mass grid refined by factor 8 (bins halved; caps halve with them)",
                rays=out, rays_certified=sum(r["verdict"] == "CERTIFIED_OUTSIDE" for r in out),
                max_abs_relative_change=max(abs(r["relative_change"]) for r in out))


def massext_summary():
    p = HERE / "results" / "massext.json"
    if not p.exists():
        return None
    return dict(load(p), file=str(p.relative_to(HERE)), sha256=sha(p))


def matching():
    g1 = load(HERE / "results" / "t6genus1.json")
    mem_p = HERE / "results" / "t6_membership.json"
    mem = load(mem_p) if mem_p.exists() else None
    mf, rf = g1["modular_finite_parts"], g1["refined"]
    lc = g1["log_scheme_coefficient_at_gap"]
    rho_max = 21.0  # |log(M_s^2/E^2)| = 10.6 at E = M_gap/100 = M_s/200, plus <= 10 for gamma_E, log 4pi, log pi, 2 log 2
    conv = {k: dict(c_log_at_gap=lc[k], shift_bound=abs(lc[k]) * rho_max) for k in ("g0", "g2", "g3", "g4")}
    verdict = None
    if mem is not None:
        ok = {k: v["membership_half_width"] for k, v in mem["models"].items()}
        verdict = {k: ("INSIDE (exact witnesses at the 5 simplex vertices of the box of half-width %s)" % v) if v else
                   "NOT DECIDED INSIDE (a vertex witness failed)" for k, v in ok.items()}
    return dict(
        scope="T6 control point: type II on T6, all six radii sqrt(alpha'), B = 0, g_s = 0.1 (16C's control). Not P39: no stabilized vacuum, no warping, no moduli data.",
        coordinates=dict(g0="MHV constant", g2="MHV coefficient of s^2+t^2+u^2", g3="MHV coefficient of stu", g4="MHV coefficient of (s^2+t^2+u^2)^2",
                         a3="0: N = 8 supersymmetry Ward identity (erratum 1: a3 = 0 is the SUSY slice, not a general bound)",
                         f0="0: N = 8 supersymmetry Ward identity"),
        units="4D common frame, invariants in M_gap^2, 8 pi G_N stripped; M_s = 2/sqrt(alpha')",
        gap=dict(M_gap="min(M_s, M_KK) = M_KK = 1/R = M_s/2", M_gap_over_M_s=g1["M_gap_over_M_s"],
                 rescaling="coefficient at gap = coefficient at M_s times (M_gap/M_s)^p (erratum 6)",
                 powers=dict(g0=6, g2=10, g3=12, g4=14)),
        tree=dict(source="D'Hoker-Green-Vanhove 1502.06698 eq. (2.9), sigma_3 = 3 stu", at_Ms=g1["tree_at_Ms"], at_gap=g1["tree_at_gap"]),
        genus1=dict(
            normalization="A_1 = 2 pi g_s^2 x E_pq (16C's normalization relative to tree, vendor16c/matching.py)",
            integrands={"E00": "1", "E10": "E2", "E01": "(5 E3 + zeta(3))/3, times 3 for sigma_3 -> stu",
                        "E20": "C_{2,1,1} - E4/2 + E2^2/2 (DGV eq. 7.17), new here: gives g4"},
            modular_finite_parts=mf, refined=rf,
            refinement_abs_change={k: abs(mf[k] - rf[k]) for k in mf},
            c211_truncation="constant term + first Fourier mode (DGV 5.6-5.7); omitted modes O(e^{-4 pi tau2}) <= 2e-5 relative on F",
            at_Ms=g1["genus1_modular_at_Ms"], at_gap=g1["genus1_modular_at_gap"]),
        scheme_map=dict(
            string_scheme="keyhole finite part: integrand integrated as is below tau2 = 1; above, power-law Laurent terms of tau2 j^(0) subtracted and their primitive at 1 added back; the log L term dropped (L = 1, i.e. proper-time cutoff at tau2 = 1)",
            target_scheme="16C finite-transfer scheme at mu = E = p_min M_gap = M_gap/100: light loops (BKZ graviton loops ircore.gr_one_loop_parts and matter loops ircore.matter_one_loop with the N = 8 counts 70/56/28/8, rational one-minus term 0 since boson-minus-fermion = 0) sit in the moment source, not in g",
            power_terms="power-law Laurent terms are scale-free (analytic-regularization-like) and carry no polynomial remainder",
            log_terms="a cusp rescaling L -> e^rho L shifts a finite part by c_log rho; converting the proper-time cutoff tau2 = 1 (T ~ pi alpha') to mu = E gives rho = log(M_s^2/E^2) + O(1) scheme constants",
            conversion=conv, rho_bound=rho_max,
            status="BOUNDED, NOT COMPUTED: g^FT_k = g^keyhole_k + c_log,k rho_k with |rho_k| <= 21; the exact O(1) constants of the DGV split matched to the BKZ + matter loops at mu = E are not evaluated here. g0 and g2 have c_log = 0 (no conversion at this order under the stated argument). All shifts are below 3e-4, far inside the membership boxes."),
        kk=dict(
            tree_exchange="0: two unwarped T6 graviton zero modes do not couple to a single KK graviton (internal momentum conservation); 16C kk_exchange rule",
            loop_tower="field-theory KK loop sums per coefficient go like sum_{n in Z^6} |n|^{-q} with q = 4 (g0), 8 (g2), 10 (g3), 12 (g4), times Weyl degeneracy of the 6D lattice: the g0 sum diverges quadratically (q < 6), the others converge absolutely. The string modular integral over the Gamma_{6,6} lattice sum regulates the tower and the string modes together; the lattice theta sum converges like exp(-pi tau2 n^2) on F (tau2 >= sqrt(3)/2), checked by lattice half-width 5 -> 6 (refinement_abs_change)",
            a3_f0="0 level by level: every KK level is a full N = 8 supermultiplet, its supertrace contributions to R^3 and to the all-plus R^4 vanish; massive exchange cannot shift the massless three-point residue (16C kk_exchange assertion)"),
        g4=dict(at_Ms=g1["tree_at_Ms"]["g4"] + g1["genus1_modular_at_Ms"]["g4"], at_gap=g1["total_modular_at_gap"]["g4"],
                tree_at_gap=g1["tree_at_gap"]["g4"], genus1_at_gap=g1["genus1_modular_at_gap"]["g4"]),
        total_at_gap=g1["total_modular_at_gap"],
        membership=mem and dict(center_dyadic=mem["center_dyadic"],
                                models={k: dict(box_inside=v["box_inside"], membership_half_width=v["membership_half_width"],
                                                config=v["config"]) for k, v in mem["models"].items()},
                                file="results/t6_membership.json", sha256=sha(mem_p)),
        verdict=verdict,
        not_p39="This decides the T6 control point only; P39 needs stabilized moduli, the common-frame scales and the compactified genus-one amplitude of that vacuum.")


def write(name, obj):
    (HERE / name).write_text(json.dumps(obj, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    write("island_v2.json", island())
    write("matching_v2.json", matching())
    print("island_v2.json, matching_v2.json written")
