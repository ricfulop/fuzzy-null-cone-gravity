"""Custody, adversarial inputs, and live AMD-01 replay."""
from copy import deepcopy
from decimal import Decimal, localcontext
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = Path("exploratory/wave51_unified_desert_cosmo_r3")
SOURCE_MIRROR = Path("artifacts/wave51-unified-desert-cosmo-r3-2026-12-09")
AMD = Path("exploratory/wave43_w26_1r2_uv_gate_patch")
BASE = "190ad10fcc0acbe3b09af3faafd6a1c52921f5c9"
AUTHOR = "4993c3e132b6b0d52fba465067e7ff3b0d578abf"
FREEZE = "71e3d38ad948dd22555c64ec833b4c29a184fe52"
FROZEN = ("design_gate.json", "verdict.py", "tests/test_gate.py")
FULL = "UNIFIED_DESERT_COSMO_R3_FULL_CLOSURE"


def raw_json(value, newline=False):
    result = json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return (result + ("\n" if newline else "")).encode()


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *map(str, args)])


def read(repo, rev, path):
    return git(repo, "show", f"{rev}:{path}")


def custody(repo):
    freeze = {}
    for name in FROZEN:
        live = read(repo, BASE, SOURCE/name)
        assert live == read(repo, FREEZE, SOURCE/name) == read(repo, AUTHOR, SOURCE/name)
        freeze[name] = digest(live)
    def tree(rev, folder):
        return {line.split(b"\t")[1].decode().removeprefix(str(folder)+"/"): line.split()[2].decode()
                for line in git(repo, "ls-tree", "-r", rev, folder).splitlines()}
    lane = tree(BASE, SOURCE)
    mirror = tree(BASE, SOURCE_MIRROR)
    assert lane == mirror == tree(AUTHOR, SOURCE)
    ledger = json.loads(read(repo, BASE, SOURCE/"results/spark_ledger.json"))
    spark = {}
    for name, meta in ledger["files"].items():
        data = read(repo, BASE, SOURCE/"results"/name)
        assert len(data) == meta["bytes"] and digest(data) == meta["sha256"]
        spark[name] = meta
    return {"frozen_sha256": freeze, "lane_and_mirror_blobs": len(lane), "spark_payloads": spark,
            "baseline": BASE, "author_lane": AUTHOR, "author_freeze": FREEZE}


def child(repo, action, directory, data):
    proc = subprocess.run([sys.executable, "-I", "-B", str(HERE/"child.py"),
                           action, str(repo/directory)], input=raw_json(data),
                          capture_output=True, cwd=repo)
    if proc.returncode:
        raise RuntimeError(proc.stderr.decode())
    return json.loads(proc.stdout)


def update_boxes(ev):
    r = ev["rge"]
    payload = raw_json({"parameter_sha256": ev["parameter_sha256"], **r["grids"]}, newline=True)
    ev["spark_manifest"]["files"]["spark_boxes.json"].update(sha256=digest(payload), bytes=len(payload))


def adversarial(repo, evidence, thermal, eft_result):
    out = {}
    def run(group, label, mutate):
        obj = deepcopy(evidence)
        mutate(obj)
        report = child(repo, "reduce", SOURCE, obj)
        out[group][label] = {"input_sha256": digest(raw_json(obj)), "output": report}

    out["tampers"] = {}
    def fingerprints(d):
        for key in ("rge", "eft", "kinetics", "cosmology", "spark_manifest"):
            d[key]["parameter_sha256"] = "f"*64
        d["parameter_sha256"] = "f"*64

    def bad_portal(d):
        row = next(row for row in d["rge"]["grids"]["3"] if row["offsets"] == [3, 3, 3])
        row["min_portals_10"]["H_S"] = -1.
        row["worst_knot_portals_10"]["H_S"] = -1.
        update_boxes(d)

    def vacuum(d):
        reheating = d["cosmology"]["reheating"]
        temp = reheating["T_reh_naive_vacuum_1to2_GeV"]
        reheating["T_reh_GeV"] = d["cosmology"]["wall"]["T_reh"] = temp
        reheating["on_shell_1to2_blocked_at_Treh"] = False
        reheating["on_shell_1to2_rate_at_Treh_GeV"] = 1.

    def invented_coverage(d):
        r = d["rge"]
        r["two_loop_coverage_manifest"]["oracle_max_err"] = 0.
        r["two_loop_coverage_sha256"] = digest(raw_json(r["two_loop_coverage_manifest"]))

    def zero_H(d):
        rh = d["cosmology"]["reheating"]
        for key in ("H_at_Treh_GeV", "landau_damping_rate_at_Treh_GeV",
                    "preheating_rate_at_Treh_GeV", "scattering_2to2_rate_at_Treh_GeV"):
            rh[key] = 0.

    def fabricated_payload(d):
        row = next(r for r in d["eft"]["live_scores"] if r["rung"] == "sub_S")
        row["coefficient_payload"]["g_3"] = "1e100"

    def false_ward(d):
        check = sorted(d["eft"]["exact_ward_and_amplitude_checks"])[0]
        d["eft"]["exact_ward_and_amplitude_checks"][check] = False

    def inconsistent_phi_state(d):
        d["kinetics"]["phi1_state"]["y_nu1"] = 0.

    for label, mutate in {
        "repeated_fingerprints": fingerprints,
        "invented_coverage_digest": lambda d: d["rge"].update(two_loop_coverage_sha256="0"*64),
        "false_ward_entry": false_ward,
        "missing_spark_entry": lambda d: d["spark_manifest"]["files"].pop("spark_boxes.json"),
        "altered_spark_sha": lambda d: d["spark_manifest"]["files"]["spark_boxes.json"].update(sha256="a"*64),
        "noncopositive_with_rehashed_manifest": bad_portal,
        "vacuum_width_unblocked": vacuum,
        "flavor_mismatch": lambda d: d["eft"].update(phi_quark_yukawa_flavor="top_gen3"),
        "dual_phase": lambda d: d["kinetics"]["empty_Phi1"].update(sin_delta=.4),
        "missing_sub_S": lambda d: d["eft"].update(live_scores=[r for r in d["eft"]["live_scores"]
                                                             if r["rung"] != "sub_S"]),
        "self_consistent_invented_oracle_residual": invented_coverage,
        "zero_H_and_zero_dissipation_at_equality": zero_H,
        "altered_AMD_payload_with_stale_scores": fabricated_payload,
        "kinetic_embedded_state_differs_from_hash": inconsistent_phi_state,
    }.items():
        run("tampers", label, mutate)

    def restrict_rge_claim(d):
        # Use the separately measured random-state residual in the coverage record.
        r = d["rge"]
        r["two_loop_coverage_manifest"]["oracle_max_err"] = eft_result["oracle_max"]
        r["two_loop_coverage_sha256"] = digest(raw_json(r["two_loop_coverage_manifest"]))

    def fragment(d):
        # Project the fragmented equality onto the same evidence schema. The
        # high-temperature kinetic record remains fixed as an explicit control
        # on whether the old fitted phase can certify this changed history.
        model = next(row for row in thermal["cases"] if row["case"] == "fragmented throughout")
        rh = d["cosmology"]["reheating"]
        temp = model["T_reh_GeV"]
        rh["T_reh_GeV"] = d["cosmology"]["wall"]["T_reh"] = temp
        rh["H_at_Treh_GeV"] = model["H_GeV"]
        rh["m_H_thermal_at_Treh_GeV"] = thermal["thermal_mH_over_T"] * temp
        rh["two_mH_over_MS_at_Treh"] = 2*rh["m_H_thermal_at_Treh_GeV"]/d["parameters"]["M_S"]
        rh["on_shell_1to2_rate_at_Treh_GeV"] = model["on_shell_width_GeV"]
        rh["preheating_rate_at_Treh_GeV"] = 0.
        rh["landau_damping_rate_at_Treh_GeV"] = 0.
        rh["scattering_2to2_rate_at_Treh_GeV"] = model["Gamma_over_H"]*model["H_GeV"]

    def apply_live_scores(d):
        for archived, live in zip(d["eft"]["live_scores"], eft_result["scores"]["1x"], strict=True):
            archived["coupled_margin"] = live["min_coupled_margin"]
            archived["native_status"] = live["status"]

    out["repair_sets"] = {}
    for label, changes in {"F0": (), "F1": (restrict_rge_claim,), "F2": (fragment,),
                           "F3": (apply_live_scores,),
                           "F123": (restrict_rge_claim, fragment, apply_live_scores)}.items():
        def apply(d):
            for change in changes:
                change(d)
        run("repair_sets", label, apply)
    return out


def moment_checks():
    z, w = np.polynomial.legendre.leggauss(144)
    x, c = ((1+z)/2)[:, None], z[None, :]
    a, b = x*x, c*c
    angular = (1-b)/(1-a*b)**2
    integrate = lambda arr: float((w/2) @ arr @ w)
    sc = integrate(a*(1-a)**2 * angular*(a**3*(1-b)**2+a*(1-a)**2)/512)
    di = integrate(a*(1-a)**2 * angular*(a*a*(1-b)*(2-a+a*b)+a*(1-a)*(1+a))/256)
    den = (1+x-(1-x)*c)**2
    common = x*x*(1-x)/32/den
    hs = integrate(common*(.5*((1-x)*(1-c))**3+2*x*x*(1-c)*(1-x)))
    vl = integrate(common*(.5*((1-c)*(1-x))**2*(1+x+(1-x)*c)+2*x*(1-c)*(1-x)**2))
    calibration = integrate(a*(1-a)*((1-a)**2+a*a*(1-b)**2)/(4*(1-a*b)**2))
    return {label: {"summed": value, "average": float(Fraction(1,2)*expected),
                    "target_rational": str(expected), "relative_error": abs(value/float(expected)-1)}
            for label, value, expected in (("R2F2_scalar", sc, Fraction(1,25200)),
                                            ("R2F2_Dirac", di, Fraction(11,50400)),
                                            ("hpsi_S", hs, Fraction(1,1600)),
                                            ("hpsi_VL", vl, Fraction(13,19200)),
                                            ("g2_calibration", calibration, Fraction(2,45)))}


def eft_checks(repo, evidence):
    e = evidence["eft"]
    p = evidence["parameters"]
    boundary = json.loads((repo/SOURCE/"reference/w47_mech_b_r2.json").read_text())["payload"]
    rows = [r["coefficient_payload"] for r in e["live_scores"]]
    rows2 = []
    sub = []
    for archived, row in zip(e["live_scores"], rows, strict=True):
        mixed_channels = ("c_R2F2", "c_hpsi")
        coeffs = dict(row)
        sc = Decimal(str(archived["scale_GeV"]))
        with localcontext() as ctx:
            ctx.prec = 37
            for coefficient in mixed_channels:
                shift = sum(Decimal(str(item["shift"])) for item in e["matching"][coefficient]["mass_terms"]
                            if item["mass_GeV"] > archived["scale_GeV"])
                if row["units"] == "dimensionless_M":
                    shift *= sc**6 * Decimal(row["M_P_GeV"])**2
                coeffs[coefficient] = str(Decimal(row[coefficient]) + shift)
        rows2.append(coeffs)
        if archived["rung"] == "sub_S":
            sub.append({"scale": float(sc), "unit": archived["unit"], "baseline": archived["baseline"],
                        "has_S": any(r["field"]=="S" and r["mass_GeV"]==p["M_S"]
                                     for r in archived["integrated_masses"])})
    renames = {"g2_M2_MP2":"g_2", "f2_M2_MP2":"f_2", "g3_M4":"g_3", "beta_M2":"beta",
               "c_R2F2_M6_MP2":"c_R2F2", "c_4psi_M2_MP2":"c_4psi", "c_hpsi_M6_MP2":"c_hpsi",
               "c_hh_M2_MP2":"c_hh", "c_R2":"c_R2"}
    nominal = {v: Fraction(str(boundary[k])) for k, v in renames.items()}
    status = {(c["control"], c["unit"]): c["native_status"] for c in e["controls"]}

    def as_decimal(q):
        with localcontext() as ctx:
            ctx.prec = 37
            return str(Decimal(q.numerator)/Decimal(q.denominator))
    requests = []
    labels = []
    for unit in ("dimensionless_M","physical_GeV"):
        for name in ("g_3", "coupled_wall", "M_eff", "missing_coefficient"):
            expected = status[name, unit]
            mp = Fraction("2.43536e18")
            m = mp/2 if name=="M_eff" else Fraction(str(p["SMG"]))
            row = dict(nominal)
            if name=="g_3":
                row["g_3"] = Fraction(10**7)
            if name=="coupled_wall":
                row["c_hpsi"] = Fraction(25_000_000)
            if name=="missing_coefficient":
                row.pop("g_2")
            if unit=="physical_GeV":
                low = m*m*mp*mp
                fac = {"g_2": low, "f_2": low, "beta": m*m, "g_3": m**4, "c_R2F2": m**4*low,
                       "c_4psi": low, "c_hpsi": m**4*low, "c_hh": low, "c_R2": 1}
                row = {key: value/fac[key] for key, value in row.items()}
            labels.append({"name": name, "unit": unit, "expected": expected})
            requests.append({key: as_decimal(value) for key, value in row.items()} |
                            {"M_s": str(m), "M_KK": str(m), "M_P_GeV": str(mp),
                             "m_IR_over_M": "1/1000000", "units": unit})
    a = child(repo,"gate",AMD,rows)
    b = child(repo,"gate",AMD,rows2)
    ct = child(repo,"gate",AMD,requests)
    forged = dict(next(r["coefficient_payload"] for r in e["live_scores"] if r["rung"]=="sub_S"))
    forged["g_3"] = "1e100"
    forged_score = child(repo,"gate",AMD,[forged])[0]
    controls = [label | {"status": score["status"]} for label, score in zip(labels,ct,strict=True)]
    moments = moment_checks()
    zero = [r["shift"] for r in e["matching"]["c_hpsi"]["mass_terms"] if r["field"] in {"Phi1","Phi2"}]
    return {"scores":{"1x":a,"2x":b}, "controls": controls, "sub_S": sub,
            "moments":moments, "direct_Phi_to_top":zero, "forged_payload_live":forged_score,
            "archive_margin_max_diff":max(abs(x["min_coupled_margin"]-y["coupled_margin"])
                                          for x,y in zip(a,e["live_scores"],strict=True)),
            "max_1x_vs_2x_margin_diff":max(abs(x["min_coupled_margin"]-y["min_coupled_margin"])
                                          for x,y in zip(a,b,strict=True))}
