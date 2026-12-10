"""W50-XCINF-EIKONAL Probe 1 (AMD-01 part): live check of the W49 EFT scoring against the accepted AMD-01 gate.

  * SHA-256 of the W43 certified bounds file and of the pinned gate source (worktree, scratch clone, lane commit);
  * acceptance chain: the AMD-01 record's bounds hash, its lane commit (present in git history, carrying the gate and
    the bounds at the pinned hashes) and its ACCEPTED status;
  * the pinned gate is run only in isolated child processes (python -I -B through the pinned toolchain) from a fresh
    clone of the audited merge commit, after its hash is verified there:
      (i)  W49's own eft_live.run() (the W49 inputs exactly as W49 builds them), plus the rejected rungs in
           physical units with the same inputs;
      (ii) the audit inputs from results/p1_rebuild.json (independent Cauchy extraction of g_2, c_4psi and c_hh,
           g0_R4 = 2 zeta(3) m3 from the audit moment) at every rung W49 scored, in both units.
The scores are finite checks of the W49 model inputs against the certified W43 bounds; they establish nothing about
full quantum-gravity consistency.

Usage: local.sh -W error exploratory/wave50_audit_x_cinf_eikonal_3pm/p1_amd01.py [--check]   (after p1_rebuild.py)
"""
from decimal import Decimal
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RESULTS = HERE / "results"
W49_REL = "exploratory/wave49_cinf_eikonal_3pm_bridge"
W47_REL = "exploratory/wave47_fermionscat_r2_clean_sm48_w261r2"
GATE_REL = "exploratory/wave43_w26_1r2_uv_gate_patch/uv_eft_gate.py"
BOUNDS_REL = "exploratory/wave43_w26_1r2_uv_gate_patch/results/gate_bounds.json"
ACCEPT_REL = "exploratory/wave48_unified_eikonal_horizon_bridge/inputs/amd01_acceptance.json"
AUDITED_MERGE = "731667c77a853149b5156509b66de45c74ccb138"
SCRATCH_ROOT = Path(os.environ.get("W50_SCRATCH_ROOT", tempfile.gettempdir()))
BRIEF_BOUNDS_SHA = "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"
BRIEF_GATE_SHA = "613321b880cae4eba0a65f3058fd58dba89dc798af68132b30ba807be01dd646"
MP_GEV = 2435360000000000000
KEYS = ("g_2", "f_2", "g_3", "beta", "c_R2", "c_hpsi", "c_R2F2", "c_hh", "c_4psi")
MASS_EXPONENTS = ((2, 2), (2, 2), (4, 0), (2, 0), (0, 0), (6, 2), (6, 2), (2, 2), (2, 2))
UNITS = ("dimensionless_M", "physical_GeV")

CHILD_SRC = r'''
import hashlib, importlib.util, json, sys
from decimal import Decimal, localcontext
gate_path, lane, out_path, spec_path = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
spec = json.load(open(spec_path))
res = {"part": spec["part"]}

def load_gate():
    raw = open(gate_path, "rb").read()
    sha = hashlib.sha256(raw).hexdigest()
    if sha != spec["gate_sha"]:
        raise SystemExit("gate sha mismatch in child: " + sha)
    s = importlib.util.spec_from_file_location("w50_p1_pinned_gate", gate_path)
    uv = importlib.util.module_from_spec(s)
    s.loader.exec_module(uv)
    return uv, uv.load_certified_bounds(), sha

def summarise(score, params):
    out = {"status": score["status"], "validation_errors": list(score.get("validation_errors", [])), "parameters": params}
    if score["status"] != "FAIL_CLOSED_INVALID":
        out.update({
            "min_single_channel_margin": score["min_single_channel_margin"],
            "min_coupled_margin": score["min_coupled_margin"],
            "min_margin": min(score["min_single_channel_margin"], score["min_coupled_margin"]),
            "single_channel_margins": score["single_channel_margins"],
            "coupled_multichannel_margins": score["coupled_multichannel_margins"],
            "failed_bounds": score["failed_bounds"],
            "undecided_bounds": score["undecided_bounds"],
            "dimensionless_couplings": score["dimensionless_couplings"],
            "gate_bounds_sha256": score["bounds_source"]["gate_bounds_sha256"],
        })
    return out

def params_for(mass, values, unit, keys, exps, mp_gev):
    # The W49 eft_live.score_rung recipe: 44-digit Decimal context, ".35E" strings, physical = val/(M^m M_P^g).
    with localcontext() as ctx:
        ctx.prec = 44
        coeffs = {k: format(Decimal(values[k]) if unit == "dimensionless_M"
                            else Decimal(values[k]) / (Decimal(mass) ** m * Decimal(mp_gev) ** g), ".35E")
                  for k, (m, g) in zip(keys, exps)}
    return dict(**coeffs, units=unit, M_s=str(mass), M_KK=str(mass), M_P_GeV=str(mp_gev), m_IR_over_M="1/1000000")

if spec["part"] == "score":
    uv, cert, sha = load_gate()
    res["gate_sha_in_child"] = sha
    res["bounds_sha_in_child"] = cert["sha256"]
    res["margin_term_keys"] = sorted({t for s in list(cert["single_channel"].values()) + list(cert["coupled_multichannel"].values())
                                      for t in s["terms"]})
    res["c_R2_note"] = uv.HONEST_OPEN_ASSUMPTIONS["c_R2_4d_topological_note"]
    res["jobs"] = []
    for job in spec["jobs"]:
        p = params_for(job["mass_gev"], job["values"], job["unit"], spec["keys"], spec["mass_exponents"], spec["mp_gev"])
        res["jobs"].append({"id": job["id"], **summarise(uv.evaluate_uv_vacuum(p, bounds=cert), p)})

elif spec["part"] == "w49_eft":
    sys.path.insert(0, lane)
    from decimal import Decimal as D
    import eft_live as L
    from cinf_kernel import decimal_moments_and_couplings
    run = L.run(species_ceiling_gev=spec["species_gev"])
    res["run"] = json.loads(json.dumps(run, default=str))
    uv, cert, _ = L.load_live_gate()
    g0 = decimal_moments_and_couplings()["g0_R4"]
    values = [D("2"), D("0"), D("0"), D("0"), D("0"), g0, D("0"), D("0"), D("1")]  # as in eft_live.run
    extra = []
    for row in run["rejected_rungs"]:
        r = L.score_rung(uv, cert, row["mass_gev"], values, ["physical_GeV"])
        r["label"] = row["label"]
        extra.append(r)
    res["rejected_physical"] = json.loads(json.dumps(extra, default=str))
    same = []
    for row in run["admissible_rungs"]:
        r = L.score_rung(uv, cert, row["mass_gev"], values, list(row["units"]))
        same.append(json.loads(json.dumps(r, default=str)) == json.loads(json.dumps({k: row[k] for k in ("mass_gev", "units")}, default=str)))
    res["replicated_values_reproduce_run"] = all(same)
    res["module_keys"] = list(L.KEYS)
    res["module_mass_exponents"] = [list(x) for x in L.MASS_EXPONENTS]
    res["module_pinned_gate_sha"] = L.PINNED_GATE_SHA256

json.dump(res, open(out_path, "w"), indent=1, sort_keys=True)
'''

CHILD_COMMANDS = []


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def git(*args, cwd=REPO, check=False):
    return subprocess.run(["git", *args], cwd=str(cwd), capture_output=True, check=check)


def dump(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")


def acceptance(design_bounds_sha, design_gate_sha):
    acc_bytes = (REPO / ACCEPT_REL).read_bytes()
    acc = json.loads(acc_bytes)
    lane = acc["lane_commit"]
    freeze = acc.get("lane_freeze_commit")
    gate_at_lane = git("show", f"{lane}:{GATE_REL}")
    bounds_at_lane = git("show", f"{lane}:{BOUNDS_REL}")
    rec_at_merge = git("show", f"{AUDITED_MERGE}:{ACCEPT_REL}")
    w43_bounds_sha = sha_bytes((REPO / BOUNDS_REL).read_bytes())
    core = {
        "amendment_id_is_AMD-01": acc.get("amendment_id") == "AMD-01",
        "status_is_ACCEPTED": acc.get("status") == "ACCEPTED",
        "record_bounds_sha_equals_w43_bounds_sha": acc.get("bounds_sha256") == w43_bounds_sha == design_bounds_sha,
        "lane_commit_exists": git("cat-file", "-e", f"{lane}^{{commit}}").returncode == 0,
        "lane_commit_in_history_of_HEAD": git("merge-base", "--is-ancestor", lane, "HEAD").returncode == 0,
        "lane_commit_gate_sha_pinned": gate_at_lane.returncode == 0 and sha_bytes(gate_at_lane.stdout) == design_gate_sha,
    }
    extra = {
        "lane_commit_in_history_of_audited_merge": git("merge-base", "--is-ancestor", lane, AUDITED_MERGE).returncode == 0,
        "lane_commit_bounds_sha_pinned": bounds_at_lane.returncode == 0 and sha_bytes(bounds_at_lane.stdout) == design_bounds_sha,
        "freeze_commit_ancestor_of_lane_commit": bool(freeze) and git("merge-base", "--is-ancestor", freeze, lane).returncode == 0,
        "amendment_source_present_at_lane_commit": git("cat-file", "-e", f"{lane}:{acc.get('amendment_source', '')}").returncode == 0,
        "record_identical_at_audited_merge": rec_at_merge.returncode == 0 and rec_at_merge.stdout == acc_bytes,
    }
    keep = sorted(k for k in acc if isinstance(acc[k], (str, int, float, bool)) and k not in ("accepted_by", "accepted_at_utc"))
    return all(core.values()), {"record": {k: acc[k] for k in keep},
                                "record_fields_omitted": ["accepted_at_utc", "accepted_by"],
                                "core_checks": core, "extra_checks": extra,
                                "git_commands": [f"git cat-file -e {lane}^{{commit}}", f"git merge-base --is-ancestor {lane} HEAD",
                                                 f"git merge-base --is-ancestor {lane} {AUDITED_MERGE}",
                                                 f"git show {lane}:{GATE_REL} | sha256", f"git show {lane}:{BOUNDS_REL} | sha256",
                                                 f"git merge-base --is-ancestor {freeze} {lane}",
                                                 f"git cat-file -e {lane}:{acc.get('amendment_source', '')}",
                                                 f"git show {AUDITED_MERGE}:{ACCEPT_REL}"]}


class Clone:
    def __init__(self):
        root = SCRATCH_ROOT if SCRATCH_ROOT.is_dir() else Path(tempfile.gettempdir())
        self.tmp = Path(tempfile.mkdtemp(prefix="w50p1amd_", dir=str(root)))
        self.clone = self.tmp / "clone"
        subprocess.run(["git", "clone", "-q", "--no-hardlinks", str(REPO), str(self.clone)], check=True)
        subprocess.run(["git", "-C", str(self.clone), "checkout", "-q", AUDITED_MERGE], check=True)
        CHILD_COMMANDS.append("git clone -q --no-hardlinks <worktree> <scratch>/clone")
        CHILD_COMMANDS.append(f"git -C <scratch>/clone checkout -q {AUDITED_MERGE}")
        head = git("rev-parse", "HEAD", cwd=self.clone, check=True).stdout.decode().strip()
        if head != AUDITED_MERGE:
            raise RuntimeError("clone HEAD is not the audited merge commit")
        self.script = self.tmp / "child_amd01.py"
        self.script.write_text(CHILD_SRC)

    def run(self, spec):
        spec_path = self.tmp / f"spec_{spec['part']}.json"
        out_path = self.tmp / f"out_{spec['part']}.json"
        spec_path.write_text(json.dumps(spec, sort_keys=True))
        cmd = ["nice", "-n", "10", str(self.clone / W47_REL / "local.sh"), "-I", "-B", str(self.script),
               str(self.clone / GATE_REL), str(self.clone / W49_REL), str(out_path), str(spec_path)]
        subprocess.run(cmd, check=True, cwd=str(self.clone), stdout=subprocess.DEVNULL)
        shown = {k: v for k, v in spec.items() if k != "jobs"}
        if "jobs" in spec:
            shown["jobs"] = f"{len(spec['jobs'])} jobs: rungs x units x input sets (listed in details.jobs)"
        CHILD_COMMANDS.append(
            f"cd <scratch>/clone && nice -n 10 {W47_REL}/local.sh -I -B <scratch>/child_amd01.py {GATE_REL} {W49_REL} "
            f"<scratch>/out_{spec['part']}.json <scratch>/spec_{spec['part']}.json   # spec: " + json.dumps(shown, sort_keys=True))
        return json.loads(out_path.read_text())

    def close(self):
        shutil.rmtree(self.tmp, ignore_errors=True)


def rel(a, b):
    return abs(a - b) / abs(b)


def main():
    design = json.loads((HERE / "design_gate.json").read_text())["p1"]["amd01"]
    if design["bounds_sha256"] != BRIEF_BOUNDS_SHA or design["gate_source_sha256"] != BRIEF_GATE_SHA:
        raise RuntimeError("design gate hashes differ from the brief")
    eft = json.loads((REPO / W49_REL / "results" / "eft.json").read_text())
    e1 = json.loads((REPO / W49_REL / "results" / "e1.json").read_text())
    p1 = json.loads((RESULTS / "p1_rebuild.json").read_text())
    cpl = p1["details"]["couplings_for_amd01"]

    # ---- hashes ----
    bounds_sha_wt = sha_bytes((REPO / BOUNDS_REL).read_bytes())
    gate_sha_wt = sha_bytes((REPO / GATE_REL).read_bytes())
    acceptance_ok, acc_details = acceptance(design["bounds_sha256"], design["gate_source_sha256"])

    # ---- rungs (exactly the masses W49 scored) ----
    rungs = [(r["label"], int(r["mass_gev"]), "admissible_in_w49") for r in eft["admissible_rungs"]]
    rungs += [(r["label"], int(r["mass_gev"]), "rejected_in_w49") for r in eft["rejected_rungs"]]
    audit_root_gev = int(Decimal(p1["details"]["species"]["horizons"]["100.5"]["root_gev_250_45d"]).to_integral_value())
    w49_inputs = {"g_2": "2", "f_2": "0", "g_3": "0", "beta": "0", "c_R2": "0", "c_hpsi": eft["gamma_hh_quartic_65d"],
                  "c_R2F2": "0", "c_hh": "0", "c_4psi": "1"}
    audit_inputs = {"g_2": cpl["g_2"], "f_2": cpl["f_2"], "g_3": cpl["g_3"], "beta": cpl["beta"], "c_R2": cpl["c_R2"],
                    "c_hpsi": cpl["c_hpsi"], "c_R2F2": cpl["c_R2F2"], "c_hh": cpl["c_hh_input"], "c_4psi": cpl["c_4psi"]}
    sens = {
        "c_R2_plus_1": dict(audit_inputs, c_R2="1"),
        "c_R2_minus_1000": dict(audit_inputs, c_R2="-1000"),
        "c_hh_raw_extraction": dict(audit_inputs, c_hh=cpl["c_hh_raw"]),
    }
    jobs = []
    for label, mass, _ in rungs:
        for unit in UNITS:
            jobs.append({"id": f"audit|{label}|{unit}", "mass_gev": mass, "unit": unit, "values": audit_inputs})
            jobs.append({"id": f"w49|{label}|{unit}", "mass_gev": mass, "unit": unit, "values": w49_inputs})
    for unit in UNITS:
        jobs.append({"id": f"audit|Lambda_sp_audit_root|{unit}", "mass_gev": audit_root_gev, "unit": unit, "values": audit_inputs})
    for name, vals in sens.items():
        jobs.append({"id": f"sens_{name}|M_SMG|dimensionless_M", "mass_gev": rungs[0][1], "unit": "dimensionless_M", "values": vals})

    c = Clone()
    try:
        clone_gate_sha = sha_bytes((c.clone / GATE_REL).read_bytes())
        clone_bounds_sha = sha_bytes((c.clone / BOUNDS_REL).read_bytes())
        if clone_gate_sha != design["gate_source_sha256"] or clone_bounds_sha != design["bounds_sha256"]:
            raise RuntimeError("scratch-clone gate or bounds hash differs from the pinned hashes")
        sc = c.run({"part": "score", "gate_sha": design["gate_source_sha256"], "keys": list(KEYS),
                    "mass_exponents": [list(x) for x in MASS_EXPONENTS], "mp_gev": MP_GEV, "jobs": jobs})
        species_gev = e1["species"]["horizons"]["100.5"]["root_gev_250"]
        we = c.run({"part": "w49_eft", "gate_sha": design["gate_source_sha256"], "species_gev": species_gev})
    finally:
        c.close()
    gate_sha_ok = gate_sha_wt == design["gate_source_sha256"] == clone_gate_sha == sc["gate_sha_in_child"]
    bounds_sha_ok = bounds_sha_wt == design["bounds_sha256"] == clone_bounds_sha == sc["bounds_sha_in_child"]
    got = {j["id"]: j for j in sc["jobs"]}

    # ---- W49 statuses: committed eft.json, its child replay, and the physical-unit extension of the rejected rungs ----
    committed = {}
    for row in eft["admissible_rungs"] + eft["rejected_rungs"]:
        for unit, u in row["units"].items():
            committed[(row["label"], unit)] = u
    replay = {}
    for row in we["run"]["admissible_rungs"] + we["run"]["rejected_rungs"] + we["rejected_physical"]:
        for unit, u in row["units"].items():
            replay[(row["label"], unit)] = u
    replay_matches_committed = all(
        replay.get(key, {}).get("status") == v["status"]
        and all(replay[key].get(m) == v.get(m) for m in ("min_margin", "min_single_channel_margin", "min_coupled_margin"))
        and replay[key].get("parameters") == v.get("parameters")
        for key, v in committed.items())

    units_out = {u: {} for u in UNITS}
    margin_rels, status_ok = {}, True
    for label, mass, kind in rungs:
        for unit in UNITS:
            a = got[f"audit|{label}|{unit}"]
            w = got[f"w49|{label}|{unit}"]
            ref = committed.get((label, unit)) or replay[(label, unit)]
            src = "committed" if (label, unit) in committed else "child_replay_physical_extension"
            row = {"mass_gev": mass, "w49_kind": kind, "w49_status": ref["status"], "w49_status_source": src,
                   "audit_status": a["status"], "audit_scorer_w49_inputs_status": w["status"],
                   "audit_validation_errors": a["validation_errors"],
                   "audit_and_w49_gate_parameters_identical": a["parameters"] == w["parameters"]}
            ok = a["status"] == ref["status"] == w["status"]
            if a["status"] != "FAIL_CLOSED_INVALID":
                rels = {m: rel(a[m], ref[m]) for m in ("min_margin", "min_single_channel_margin", "min_coupled_margin")}
                per_bound = {}
                for grp in ("single_channel_margins", "coupled_multichannel_margins"):
                    for kk, v in w[grp].items():
                        per_bound[kk] = rel(a[grp][kk], v)
                row.update({
                    "w49_min_margin": ref["min_margin"], "audit_min_margin": a["min_margin"],
                    "w49_min_single_channel_margin": ref["min_single_channel_margin"],
                    "audit_min_single_channel_margin": a["min_single_channel_margin"],
                    "w49_min_coupled_margin": ref["min_coupled_margin"], "audit_min_coupled_margin": a["min_coupled_margin"],
                    "rel_diff_min_margins": rels, "rel_diff_per_bound_max": max(per_bound.values()),
                    "audit_failed_bounds": a["failed_bounds"], "audit_undecided_bounds": a["undecided_bounds"],
                    "scorer_reproduces_w49_margins": all(w[m] == ref[m] for m in ("min_margin", "min_single_channel_margin",
                                                                                "min_coupled_margin")),
                    "scorer_reproduces_w49_parameters": w["parameters"] == ref["parameters"],
                })
                margin_rels[f"{label}|{unit}"] = max(max(rels.values()), max(per_bound.values()))
                ok = ok and row["scorer_reproduces_w49_margins"] and row["scorer_reproduces_w49_parameters"]
            else:
                ok = (ok and a["validation_errors"] == ref.get("validation_errors", a["validation_errors"])
                      and w["parameters"] == ref["parameters"])
            row["status_matches"] = ok
            status_ok = status_ok and ok
            units_out[unit][label] = row
    status_matches = bool(status_ok and replay_matches_committed and we["replicated_values_reproduce_run"])
    margin_max_rel = max(margin_rels.values())

    extra_rung = {u: {k: got[f"audit|Lambda_sp_audit_root|{u}"].get(k) for k in ("status", "min_margin", "validation_errors")}
                  for u in UNITS}
    base = got["audit|M_SMG|dimensionless_M"]
    sens_out = {}
    for name in sens:
        s = got[f"sens_{name}|M_SMG|dimensionless_M"]
        sens_out[name] = {"status": s["status"],
                          "max_abs_margin_change": max(abs(s[g][k] - base[g][k]) for g in ("single_channel_margins",
                                                       "coupled_multichannel_margins") for k in base[g])}
    out = {
        "audit_id": "W50-XCINF-EIKONAL",
        "probe": "P1 live AMD-01 scoring",
        "bounds_sha_ok": bool(bounds_sha_ok),
        "gate_sha_ok": bool(gate_sha_ok),
        "acceptance_ok": bool(acceptance_ok),
        "status_matches": status_matches,
        "margin_max_rel": margin_max_rel,
        "units": units_out,
        "details": {
            "hashes": {"bounds_worktree": bounds_sha_wt, "bounds_scratch_clone": clone_bounds_sha,
                       "bounds_in_child": sc["bounds_sha_in_child"], "gate_worktree": gate_sha_wt,
                       "gate_scratch_clone": clone_gate_sha, "gate_in_child": sc["gate_sha_in_child"],
                       "pinned_bounds": design["bounds_sha256"], "pinned_gate": design["gate_source_sha256"],
                       "w49_eft_json_sha256": eft["sha256"]},
            "acceptance": acc_details,
            "inputs": {"w49": w49_inputs, "audit": audit_inputs, "audit_provenance": cpl["provenance"],
                       "audit_c_hh_raw": cpl["c_hh_raw"], "audit_c_hh_abs": cpl["c_hh_abs"],
                       "c_hh_structural_zero_tol": cpl["c_hh_structural_zero_tol"],
                       "gate_input_recipe": "W49 eft_live.score_rung: 44-digit Decimal, '.35E' strings, physical value = "
                                            "dimensionless/(M^m M_P^g), M_s = M_KK = rung mass, m_IR_over_M = 1/1000000"},
            "w49_replay": {"replay_matches_committed": replay_matches_committed,
                           "replicated_values_reproduce_run": we["replicated_values_reproduce_run"],
                           "module_keys_match": we["module_keys"] == list(KEYS),
                           "module_mass_exponents_match": we["module_mass_exponents"] == [list(x) for x in MASS_EXPONENTS],
                           "module_pinned_gate_sha_match": we["module_pinned_gate_sha"] == design["gate_source_sha256"],
                           "run_sha256": we["run"]["sha256"],
                           "rejected_physical": {r["label"]: {u: {"status": v["status"],
                                                                  "validation_errors": v.get("validation_errors", [])}
                                                              for u, v in r["units"].items()}
                                                 for r in we["rejected_physical"]}},
            "c_R2": {"margin_term_keys": sc["margin_term_keys"], "c_R2_in_margin_terms": "c_R2" in sc["margin_term_keys"],
                     "gate_note": sc["c_R2_note"], "sensitivity_at_M_SMG_dimensionless": sens_out,
                     "not_extractable_on_shell": True,
                     "reason": "in 4D the Gauss-Bonnet combination is topological and R^2, Ric^2 are removable by field "
                               "redefinition, so no R^2 coefficient appears in on-shell 4-graviton tree amplitudes; the "
                               "audit's pole-subtracted forward hh_pp amplitude is s + O(s^4), and the gate's margin terms "
                               "contain no c_R2 (sensitivity probes change no margin)"},
            "extra_rung_audit_species_root": {"mass_gev": audit_root_gev, "scores": extra_rung,
                                              "note": "details only; the root rebuilt at alpha = 100.5 in p1_rebuild"},
            "margin_rel_by_rung_unit": margin_rels,
            "margin_max_rel_definition": "max over admissible rungs and both units of |audit - W49|/|W49| for min_margin, "
                                         "min_single_channel_margin, min_coupled_margin (W49 = committed eft.json) and for "
                                         "every individual bound margin (W49 inputs scored by the same child)",
            "jobs": [j["id"] for j in jobs],
        },
        "child_commands": CHILD_COMMANDS,
        "notes": [
            "The audit couplings agree with W49's beyond the 36 significant digits the gate input carries ('.35E'), so "
            "the gate parameter strings are identical at every rung (units.*.audit_and_w49_gate_parameters_identical) "
            "and margin_max_rel is exactly 0; the raw audit-vs-W49 coupling differences are in p1_rebuild.json "
            "(details.taylor).",
            "W49 scored the rejected rungs (M_P/2, 0.63246 M_P) in dimensionless_M only; the physical_GeV scores for "
            "those rungs come from W49's own score_rung in the child with the inputs eft_live.run builds.",
            "c_hh enters the audit scoring as 0 by the frozen structural-zero rule; the raw Cauchy value is recorded and "
            "a sensitivity probe scores it directly.",
            "Scope: finite checks of the W49 model inputs against the certified W43 bounds; the IR ratio m_IR/M = 1e-6 "
            "is the gate's corridor parameter, not a regulator of either paper.",
        ],
    }
    if "--check" in sys.argv[1:]:
        text = json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n"
        if (RESULTS / "p1_amd01.json").read_text() != text:
            raise SystemExit("p1_amd01 --check: differs from committed results/p1_amd01.json")
        print("p1_amd01 --check ok")
        return
    dump(RESULTS / "p1_amd01.json", out)
    print(json.dumps({k: out[k] for k in ("bounds_sha_ok", "gate_sha_ok", "acceptance_ok", "status_matches",
                                           "margin_max_rel")}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
