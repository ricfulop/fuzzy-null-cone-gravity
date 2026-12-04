"""Deterministic build of wave23_handoff.json from this folder's outputs (audit X22E)."""
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
FOLDER = Path(__file__).resolve().parent
sys.path.insert(0, str(FOLDER))
import audit_tables  # noqa: E402

BHOP_RATIO_3TEV = 4.2e-22 / 9.1e-25


def sig(x, n=5):
    return float(f"{x:.{n}g}")


def load(name):
    return json.loads((FOLDER / name).read_text())


def modal_exact():
    cpu, mem, a100 = 0.04716, 0.007992, 2.0988
    het = (64 * cpu + 256 * mem) * 1.55 * 16
    iib = (32 * cpu + 128 * mem) * 2 * 16
    yuk = (12 * a100 + 48 * cpu + 384 * mem) * 1.25 * 8
    return {"HET_exact_usd": sig(het, 7), "IIB_exact_usd": sig(iib, 7), "YUK_exact_usd": sig(yuk, 7),
            "total_exact_usd": sig(het + iib + yuk, 7), "total_22e_usd": 511.76,
            "peak_job_22e_usd": 38.15, "within_user_limits": True}


def build():
    full = load("rge/rge_spotcheck_results.json")
    rge = full["results"]
    resc = load("rescore_results.json")
    lean = load("lean_status.json")
    c = rge["tanb1_central"]
    var = rge["X22E_two_loop_variants"]
    s1 = rge["X22E_two_loop_one_sigma"]
    uni = rge["unification_tanb1"]
    d6 = rge["d6_proton_illustration"]
    glu = rge["gluino_lifetime"]
    hss, spl = c["X22E_loops2"]["high"][0], c["X22E_loops2"]["split"][0]
    return {
        "audit": "X22E",
        "auditor_model": "claude-opus-5.5",
        "audited_track": "22E",
        "audited_commit": "3cbcee38af8f54159252ccf9cab969f2c3227d5f",
        "audited_rubric_freeze": "0f00834",
        "base_sha": "35f67a9beda43ede9f3e26620517ffbb4a975e1b",
        "brief_sha256": "afc99746ae1449214b8a85d3dc386625a0d7601f8462f44854aa1ad9e217582c",
        "verdict_line": "AMENDED: 22E's arithmetic and Pillar 1 physics reproduce, but rank 1 (CICY-GS) repeats 22B, "
                        "rank 2 (asymmetric-Het) is graded inconsistently with 22E's own dilaton no-go, and a "
                        "heterotic Z4^R orbifold route was missed; only IIB dP5 goes ahead, with corrections",
        "blueprint_verdict": "AMENDED",
        "severity_tally": audit_tables.tally(),
        "per_22e_finding": {v[0]: v[2] for v in audit_tables.VERDICTS_22E},
        "track_verdicts": {
            "CICY-GS": "NO-GO",
            "asymmetric-Het": "NO-GO",
            "IIB-dP5-global": "GO WITH CORRECTIONS",
        },
        "track_notes": {
            "CICY-GS": "Fold into the 22B/X22B continuation (instanton-Pfaffian test); no independent Wave 23 track.",
            "asymmetric-Het": "At most a <= 2 core-hour CFT control; X23B already covers Table 14.",
            "IIB-dP5-global": "Pre-flight order: E3-D7 zero modes, then a small-W0 flux search, then the Sp(1) fallback.",
        },
        "dp5_corrections": [
            "Target exponentially small W0: Table 4 needs |W0|/|A| from 3.6e-6 to 2.9e-9 at g_s = 0.1, volume 116-189",
            "Replace the first-1e5 small-coefficient flux window by a perturbatively-flat-vacuum search; the window cannot certify STOP",
            "Settle E3-D7 non-chiral zero modes on D3, D4 before any W_np use (paper footnote 21 versus 23C Ext1 = Ext2 = 8)",
            "Keep the Sp(1) branch (Q_D3 = -(176 - 16 m2^2) or -(272 - 16 m2^2)) as the tadpole fallback",
            "State two-loop unification of the left-right quiver as an open C4 requirement",
            "Budget 32-100 core-hours as construction-side, under a separate authorization with a STOP rule",
        ],
        "ranking_check": {
            "rows": resc["rows_22e"],
            "mismatches": resc["mismatches_vs_22e_architectures_tsv"],
            "top6_22e": resc["top6_22e"],
            "reachability_extrema": [resc["synthetic_first_score"], resc["synthetic_last_score"]],
            "sort_test_isolates_eligibility": not resc["synthetic_order_unchanged_without_eligibility_key"],
        },
        "amended_ranking_audit_minimum": resc["scenarios"]["audit_minimum"]["top6"],
        "amended_ranking_if_X22B_confirms": resc["scenarios"]["audit_if_X22B_confirms_22B_M1_M3"]["top6"],
        "asymmetric_het_score_if_C1_open": resc["scenarios"]["audit_minimum_asym_C1_open"]["scores"]["asymmetric-Het"],
        "missed_architectures": [{
            "id": "Het-orbifold-Z4R",
            "sources": ["1009.0905", "1012.4574", "0708.2691", "1110.5229"],
            "conservative_score": resc["scenarios"]["audit_minimum"]["scores"]["Het-orbifold-Z4R"],
            "first_stage": "<= 8 core-hour replay of the 1012.4574 shifts and Wilson lines: spectrum, Z4^R charges, "
                           "mu and QQQL/LQD forbidden; requires a logged post-freeze amendment",
        }],
        "missed_falsifiers": [
            {"id": "split-gluino-lifetime", "sources": ["hep-ph/0506214", "2502.06694"],
             "status": "conditional on m_gluino; 1 TeV benchmark already excluded"},
            {"id": "all-heavy-4D-GUT-d6", "sources": ["1407.4081"],
             "status": "derived negative: excluded by Super-K by about 7 orders"},
            {"id": "split-d6-at-M12", "sources": ["1805.04163"],
             "status": "beyond Hyper-K design reach; not a 2026-2035 falsifier"},
            {"id": "LVS-dark-radiation", "sources": ["1208.3562", "2106.11964"],
             "status": "conditional; needs computed visible-sector couplings"},
        ],
        "pillar1": {
            "inputs_22e": full["inputs"]["X22E"],
            "high_tb1_2loop_GeV": sig(hss),
            "split_tb1_2loop_GeV": sig(spl),
            "high_tb1_3loop_GeV": sig(c["X22E_loops3"]["high"][0]),
            "split_tb1_3loop_GeV": sig(c["X22E_loops3"]["split"][0]),
            "high_PDG2024_2loop_GeV": sig(c["PDG2024_loops2"]["high"][0]),
            "high_PDG2024_3loop_GeV": sig(c["PDG2024_loops3"]["high"][0]),
            "high_BGSS2014_3loop_GeV": sig(c["BGSS2014_loops3"]["high"][0]),
            "split_BGSS2014_3loop_GeV": sig(c["BGSS2014_loops3"]["split"][0]),
            "SM_lambda_zero_GeV": sig(c["X22E_loops2"]["SM_lambda_zero_GeV"][0]),
            "split_without_two_loop_stop_GeV": sig(var["split_without_two_loop_stop_term"][0]),
            "split_all_inos_2p3TeV_GeV": sig(var["split_all_inos_2p3TeV"][0]),
            "split_one_loop_above_1TeV_GeV": sig(var["split_one_loop_quartic_top_above_1TeV"][0]),
            "high_without_ino_finite_terms_GeV": sig(var["high_without_ino_finite_terms"][0]),
            "high_mt_band_GeV": [sig(s1["mt_22E"]["1"]["high"][0]), sig(s1["mt_22E"]["-1"]["high"][0])],
            "split_mt_band_GeV": [sig(s1["mt_22E"]["1"]["split"][0]), sig(s1["mt_22E"]["-1"]["split"][0])],
            "high_alphas_band_GeV": [sig(s1["alphas"]["-1"]["high"][0]), sig(s1["alphas"]["1"]["high"][0])],
            "dlog10MS_dmt_2loop": {k: sig(v) for k, v in rge["dlog10MS_dmt_per_GeV"]["2"].items()},
            "high_M12_GeV": sig(uni["high_at_crossing"]["M12_GeV"]),
            "high_delta3": sig(uni["high_at_crossing"]["delta3"]),
            "split_M12_GeV": sig(uni["split_at_crossing"]["M12_GeV"]),
            "split_delta3": sig(uni["split_at_crossing"]["delta3"]),
            "d6_tau_high_M12_yr": [sig(d6["high_at_crossing"]["tau_years_A3p5"]), sig(d6["high_at_crossing"]["tau_years_A2"])],
            "d6_tau_split_M12_yr": [sig(d6["split_at_crossing"]["tau_years_A3p5"]), sig(d6["split_at_crossing"]["tau_years_A2"])],
            "MX_min_SuperK_GeV": sig(d6["MX_min_GeV_SuperK_2p4e34_alpha_1over25_A2p5"]),
            "gluino_tau_s_1TeV": sig(glu["split_1TeV_inos"]["tau_seconds_N1"]),
            "gluino_ctau_m_2p3TeV": sig(glu["split_2p3TeV_inos"]["c_tau_metres_N1"]),
            "bhop_ratio_at_high": sig(BHOP_RATIO_3TEV * (3000.0 / hss) ** 2, 3),
            "bhop_ratio_at_split": sig(BHOP_RATIO_3TEV * (3000.0 / spl) ** 2, 3),
            "bhop_unity_TeV": sig(3.0 * BHOP_RATIO_3TEV ** 0.5, 4),
        },
        "modal": modal_exact(),
        "lean": {"file": lean["file"], "theorems": lean["theorems"], "warnings": lean["warnings"],
                 "sorry": lean["sorry"], "axioms": lean["axioms"], "live_mutations": lean["mutations_total"]},
        "core_links": {
            "link3": "No PASS movement; Wave 23 construction compute is redirected to IIB dP5 (native C1 handle) "
                     "and a Z4^R orbifold replay (native tier A matter parity).",
            "link4": "No PASS movement; adds derived negative results (all-heavy 4D GUT excluded, split d = 6 "
                     "beyond Hyper-K, 1 TeV split gluino excluded) and two conditional channels.",
        },
        "pending_audits": ["X22B", "X23B", "X23C"],
        "user_decisions": [
            "Whether to admit Het-orbifold-Z4R by a logged post-freeze amendment",
            "Whether the EFT-based C4 option (22E M02) replaces strict C4",
            "Authorization of any dP5 work beyond the 8 core-hour pre-flight",
        ],
        "remote_spend_usd": 0,
        "push": False,
        "pull_request": False,
    }


if __name__ == "__main__":
    (FOLDER / "wave23_handoff.json").write_text(json.dumps(build(), indent=2, sort_keys=True, allow_nan=False) + "\n")
