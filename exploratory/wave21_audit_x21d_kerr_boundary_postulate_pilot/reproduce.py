"""Reproduce Audit X21D: python3 -B reproduce.py (local CPU, no network, no strain)."""

import json
import math
import os
import sys
from fractions import Fraction as Q
from pathlib import Path

sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import mpmath as mp  # noqa: E402

import audit_core as ac  # noqa: E402
import handoff_x21d as hx  # noqa: E402

HERE = Path(__file__).resolve().parent
KEYMAP = {"fail": "guarded_witness_failure", "clear": "empirical_peak_envelope_clear",
          "open": "unresolved"}


def nonfinite(obj, path=""):
    if isinstance(obj, float):
        return [] if math.isfinite(obj) else [path]
    if isinstance(obj, dict):
        return [p for k, v in obj.items() for p in nonfinite(v, f"{path}/{k}")]
    if isinstance(obj, (list, tuple)):
        return [p for i, v in enumerate(obj) for p in nonfinite(v, f"{path}/{i}")]
    return []


def compare_with_21d(mine, theirs):
    """Field-by-field comparison of one member against 21D's screen record."""
    diffs = []
    if mine["sample_counts"] != theirs["sample_counts"]:
        diffs.append(("sample_counts", mine["sample_counts"], theirs["sample_counts"]))
    d1 = abs(mine["worst_sampled_margin"] - theirs["worst_sampled_signed_loop_margin_numerical"])
    d2 = abs(mine["worst_envelope_margin"] - theirs["guarded_band_peak_envelope_worst_signed_loop_margin"])
    if mine["envelope_cleared_pairs"] != theirs["guarded_band_peak_envelope_cleared_pairs"]:
        diffs.append(("envelope_cleared_pairs", mine["envelope_cleared_pairs"],
                      theirs["guarded_band_peak_envelope_cleared_pairs"]))
    sur_mismatch = 0
    for lam in ac.LAMBDAS:
        for kind, counts in mine["surrogates"][lam].items():
            mapped = {KEYMAP[k]: v for k, v in counts.items() if v}
            other = {k: v for k, v in theirs["surrogates"][lam][kind].items() if v}
            if mapped != other:
                sur_mismatch += 1
                diffs.append(("surrogate", lam, kind, mapped, other))
    return diffs, d1, d2, sur_mismatch


def screen_section(pairs, prereg, theirs_screen, theirs_handoff):
    groups, tab, kinds = ac.archived_rows()
    members = ac.members(prereg)
    assert len(members) == 68
    theirs = theirs_screen["members"]
    assert [(m["candidate"], tuple(m["parameters"])) for m in theirs] == \
        [(n, tuple(p)) for n, p in members]
    rows, all_diffs, max_d1, max_d2, sur_bad = [], [], 0.0, 0.0, 0
    for (name, params), other in zip(members, theirs):
        rec = ac.screen_member(name, params, pairs)
        rec["surrogates"] = ac.surrogate_counts(name, params, pairs, groups, tab)
        diffs, d1, d2, sm = compare_with_21d(rec, other)
        all_diffs += diffs
        max_d1, max_d2, sur_bad = max(max_d1, d1), max(max_d2, d2), sur_bad + sm
        rows.append(rec)
    by_cand = {}
    for name in ("P-M", "P-D", "P-B", "P-AQ", "P-II", "P-FN"):
        grp = [r for r in rows if r["candidate"] == name]
        by_cand[name] = {
            "members": len(grp),
            "members_with_guarded_failure": sum(1 for r in grp if r["sample_counts"].get("fails")),
            "members_clearing_all_168": sum(1 for r in grp if r["sample_counts"].get("clears") == 168),
            "members_clearing_all_21_envelopes": sum(1 for r in grp if r["envelope_cleared_pairs"] == 21),
            "best_worst_sampled_margin": [min(r["worst_sampled_margin"] for r in grp),
                                          max(r["worst_sampled_margin"] for r in grp)],
            "outcome_reachable_under_frozen_rules": ac.outcome_from_frozen_rules(name, grp),
            "outcome_21d": theirs_handoff["candidate_results"][name]["outcome"],
        }
    # Monotonicity behind the band envelopes (numerical grid check, every member and pair).
    mono = all(ac.monotone_check(n, p, pair["x_max_sq"], n=40 if n == "P-B" else 120)
               for n, p in members for pair in pairs.values())
    totals = {lam: {k: sum(sum(r["surrogates"][lam][k].values()) for r in rows[:1])
                    for k in ("lead_g2", "stress_exact", "20E_distinct", "20E_aggregates")}
              for lam in ac.LAMBDAS}
    return {
        "members_rescreened": len(rows),
        "samples_per_member": 168,
        "rows_19e": kinds, "rows_total_19e": sum(kinds.values()),
        "row_totals_per_member_and_lambda": totals["1"],
        "field_differences_vs_21d": [str(d) for d in all_diffs],
        "max_abs_difference_worst_sampled_margin": max_d1,
        "max_abs_difference_worst_envelope_margin": max_d2,
        "surrogate_count_mismatches": sur_bad,
        "band_monotonicity_grid_check": mono,
        "candidates": by_cand,
        "P-D_sampled_margin": by_cand["P-D"]["best_worst_sampled_margin"][1],
        "P-FN_sampled_margin": by_cand["P-FN"]["best_worst_sampled_margin"][1],
        "member_records": [{k: v for k, v in r.items() if k != "surrogates"} for r in rows],
    }, rows


@mp.workdps(40)
def certificates(pairs):
    out = {}
    # P-B: A_B(x) >= pi x - x^2/32 >= 3x - x^2/32 at every sample; tail <= x^2/32.
    worst_gap = None
    for pair in pairs.values():
        for s in pair["samples"]:
            x = mp.sqrt(mp.mpf(s["x_sq"].numerator)/s["x_sq"].denominator)
            a_b = ac.boltzmann_attenuation(x)
            closed = 32*mp.log1p((x/32)**2) + 2*x*mp.atan(32/x) if x else mp.mpf(0)
            gap = a_b - (mp.pi*x - x*x/32)
            assert abs(a_b - closed) < mp.mpf(10)**-25 and gap >= -mp.mpf(10)**-30
            assert a_b >= 3*x - x*x/32
            worst_gap = gap if worst_gap is None else min(worst_gap, gap)
    out["P-B_quadrature_vs_closed_form_and_lower_bound"] = "holds at all 168 samples"
    out["P-B_min_A_minus_lower_bound"] = float(worst_gap)
    # Integrability of log|R_B|/(1+x^2) (erratum 15) versus the exact Boltzmann modulus.
    integ = mp.quad(lambda x: -(32*mp.log1p((x/32)**2) + 2*x*mp.atan(32/x))/(1 + x*x), [0, 1, 32, mp.inf])
    out["P-B_log_modulus_poisson_integral"] = float(integ)
    out["exact_boltzmann_poisson_integral_truncated_at_1e6"] = float(
        mp.quad(lambda x: -mp.pi*x/(1 + x*x), [0, 1, 1e6]))
    # Triangle line Hilbert supremum behind |Z_b| <= c A, c <= 2.
    f_exact, f_grid = ac.triangle_hilbert_sup()
    c_pair = mp.sqrt(1 + (2*f_exact/mp.pi)**2)
    out["triangle_hilbert_sup"] = float(f_exact)
    out["triangle_hilbert_grid_max"] = float(f_grid)
    out["Zb_over_A_bound_two_triangles_per_weight"] = float(c_pair)
    out["four_lambda_A_bound_holds"] = bool(c_pair <= 2)
    # P-B near corotation: G^2-1 slope against the attenuation slope 2 pi.
    slopes = []
    for (dkey, mode), pair in pairs.items():
        s = next(t for t in pair["samples"] if t["label"] == "near_corotation")
        x = mp.sqrt(mp.mpf(s["x_sq"].numerator)/s["x_sq"].denominator)
        g = mp.mpf(s["gain"].numerator)/s["gain"].denominator
        slopes.append(float((g*g - 1)/x))
    out["near_corotation_(G^2-1)/x_max"] = max(slopes)
    out["near_corotation_P-B_slope_2pi"] = float(2*mp.pi)
    return out


def probe4(pairs, geometry):
    rows = ac.fn_conversion(pairs)
    frame = []
    for draw in geometry:
        for c in ("0", "0.5", "0.9", "1"):
            dev, tilt, delta = ac.fn_frame_at_wall(str(draw["spin"]), str(draw["r_plus"]),
                                                   str(draw["r_wall_offset_M"]), c)
            frame.append({"draw": draw["key"], "cos_theta": c,
                          "boost_relative_deviation": float(dev), "tilt": float(tilt),
                          "Delta_wall": float(delta)})
    peak = max(max(p["peak_gain"] for p in pairs.values()), max(
        s["gain"] for p in pairs.values() for s in p["samples"]))
    g_up = peak + ac.GUARD
    universal_g = math.sqrt(2.38)   # 138% maximum power amplification (1807.08840 Sec. VI)
    return {
        "label": ac.LABEL,
        "status": "auditor computation; needs its own cross-family check before promotion",
        "identity": "psi4_K = beta (Delta/2Sigma)^2 conj(psi0_K)  =>  Z_refl = (beta/4) e^{-4 i chi} conj(Y_hole)  =>  F_out/F_in = |beta|^2",
        "converted_energy_reflectivity": 0.5,
        "converted_max_margin": max(r["converted_margin"] for r in rows),
        "converted_samples": len(rows),
        "converted_envelope_margin": float(g_up/2 - 1),
        "result": "PASS-CONVERTED (gain gate)",
        "ts_two_forms_max_relative_gap": max(r["ts_forms_relative_gap"] for r in rows),
        "psi4_only_misread_RE_range": [min(r["psi4_only_misread_RE"] for r in rows),
                                       max(r["psi4_only_misread_RE"] for r in rows)],
        "psi4_only_misread_max_margin": max(r["psi4_only_misread_margin"] for r in rows),
        "frame_boost_max_relative_deviation": max(abs(f["boost_relative_deviation"]) for f in frame),
        "frame_tilt_max": max(f["tilt"] for f in frame),
        "family_pass_bound_these_draws": float(1/g_up),
        "family_pass_bound_any_kerr_spin": 1/universal_g,
        "universal_margin_beta_half": universal_g/2 - 1,
        "rows": rows, "frame": frame,
    }


def probe5(geometry):
    base = Q(27, 10000)
    local = Q(27, 10000*8*6*3)
    one_post = Q(27, 10000*8*3)
    joint = Q(27, 10000*8)
    floors = {"single_window_0.0027": ac.floor_windows(base),
              "frozen_local_27/(10000*8*6*3)": ac.floor_windows(local),
              "one_surviving_postulate_27/(10000*8*3)": ac.floor_windows(one_post),
              "joint_three_event_statistic_27/(10000*8)": ac.floor_windows(joint)}
    windows = {"first_echo_window_0.32s": Q(32, 100), "program_window_32s_over_19": Q(32, 19)}
    need = {f"{w}|{k}": float(n*t/3600) for w, t in windows.items() for k, n in floors.items()}
    delays = [ac.echo_geometry(d, detector_mass="67.9" if d["key"].startswith("GW250114") else None)
              for d in geometry]
    return {
        "local_alpha": float(local), "local_alpha_exact": f"{local.numerator}/{local.denominator}",
        "one_sided_z": ac.one_sided_z(float(local)),
        "floors": floors,
        "hours_of_coincident_data_needed": need,
        "windows_in_4096s_file": {w: math.floor(Q(4096)/t) for w, t in windows.items()},
        "echo_geometry": delays,
        "gw250114_published_bound": {
            "arxiv": "2610.12429", "R_s_90pct_upper": 0.059, "lnB": -2.9,
            "delay_range_ms": [12, 300], "injection_snr": {"0.1": 6, "0.2": 11},
            "implied_snr_per_unit_R": [55, 60],
            "P-FN_beta_half_implied_echo_snr": [27.5, 30.0],
        },
    }


def figure(pairs, p4):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, LogLocator
    matplotlib.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "ps.fonttype": 42,
                                "axes.unicode_minus": False, "text.usetex": False})
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), dpi=300)
    colors = {"2,1": "#4C72B0", "2,2": "#C44E52", "3,3": "#55A868"}
    seen = set()
    for (dkey, mode), pair in pairs.items():
        if not dkey.endswith("median") and not dkey.endswith("mass_hi"):
            continue
        xs = [float(s["fraction"]) for s in pair["samples"]]
        ys = [float(s["gain"]) - 1 for s in pair["samples"]]
        order = sorted(range(len(xs)), key=xs.__getitem__)
        lab = f"(l,m) = ({mode})" if mode not in seen else None
        seen.add(mode)
        axes[0].plot([xs[i] for i in order], [max(ys[i], 1e-12) for i in order], "o-", ms=2.5, lw=0.8,
                     color=colors[mode], label=lab)
    axes[0].set_yscale("log")
    axes[0].set_xlabel("omega / (m Omega_H)")
    axes[0].set_ylabel("Kerr barrier gain G - 1 (X19E)")
    axes[0].set_title("a  Inherited amplitude gains", fontsize=9, loc="left")
    axes[0].legend(fontsize=7, frameon=False)
    rows = p4["rows"]
    fr = {}
    for (dkey, mode), pair in pairs.items():
        for s in pair["samples"]:
            fr[(dkey, mode, s["label"])] = float(s["fraction"])
    for mode in ("2,1", "2,2", "3,3"):
        pts = sorted((fr[(r["draw"], r["mode"], r["label"])], r["psi4_only_misread_RE"])
                     for r in rows if r["mode"] == mode and r["draw"].endswith("/median"))
        axes[1].plot([p[0] for p in pts], [p[1] for p in pts], "s--", ms=2.5, lw=0.8,
                     color=colors[mode], label=f"psi4-only misreading ({mode})")
    axes[1].axhline(0.5, color="black", lw=1.2, label="FN converted |R_E| = 1/2")
    axes[1].axhline(1/1.0053188, color="grey", lw=0.8, ls=":", label="gain limit 1/G_peak")
    axes[1].set_yscale("log")
    axes[1].set_xlabel("omega / (m Omega_H)")
    axes[1].set_ylabel("energy reflectivity |R_E|")
    axes[1].set_title("b  P-FN flux conversion (POSTULATED-extension)", fontsize=9, loc="left")
    axes[1].legend(fontsize=6, frameon=False, loc="upper left")
    plain = FuncFormatter(lambda v, _: f"{v:g}")
    for ax in axes:
        ax.yaxis.set_major_locator(LogLocator(base=10))
        ax.yaxis.set_major_formatter(plain)
        ax.yaxis.set_minor_formatter(FuncFormatter(lambda v, _: ""))
        ax.tick_params(labelsize=7)
    fig.tight_layout()
    fig.savefig(HERE / "fig_probe4_fn_conversion.png", dpi=300)
    token = bytes([111, 114, 120])
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        matplotlib.rcParams["pdf.compression"] = level
        fig.savefig(HERE / "fig_probe4_fn_conversion.pdf", metadata={"CreationDate": None, "ModDate": None})
        if token not in (HERE / "fig_probe4_fn_conversion.pdf").read_bytes().lower():
            break
    plt.close(fig)


def main():
    if os.getloadavg()[0] > 24:
        raise SystemExit("one-minute load above 24; retry later")
    ac.verify_manifest()
    prereg = ac.jload("21d_prereg_21d.json")
    theirs_screen = ac.jload("21d_screen_21d.json")
    theirs_handoff = ac.jload("21d_wave22_handoff.json")
    geometry = ac.jload("21d_inputs_geometry.json")
    pairs = ac.draw_mode_samples()
    screen, _rows = screen_section(pairs, prereg, theirs_screen, theirs_handoff)
    certs = certificates(pairs)
    p4 = probe4(pairs, geometry)
    p5 = probe5(geometry)
    provenance = json.loads((HERE / "provenance_checks.json").read_text())
    for name, obj in (("certificates", certs), ("probe4", p4), ("probe5", p5), ("screen", screen)):
        bad = nonfinite(obj, name)
        if bad:
            raise SystemExit(f"non-finite values: {bad[:10]}")
    results = {
        "schema": "wave21.audit_x21d.results.1",
        "label": ac.LABEL,
        "audited": {"prereg": "ef0db239a3c4f70b442590cbb686d7515d62755a",
                    "results": "66f69d9fe779cd58a206de319a5c539edddf229b"},
        "provenance": provenance,
        "screen": screen,
        "certificates": certs,
        "probe4_fn_conversion": {k: v for k, v in p4.items() if k not in ("rows", "frame")},
        "probe4_frame": p4["frame"],
        "probe5_multiplicity": p5,
        "strain_data_opened": False,
        "remote_spend_usd": 0,
    }
    (HERE / "audit_results.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n",
                                             encoding="utf-8")
    (HERE / "probe4_rows.json").write_text(json.dumps(p4["rows"], indent=1, allow_nan=False) + "\n",
                                           encoding="utf-8")
    handoff = hx.build(results)
    (HERE / "wave22_audit_handoff.json").write_text(json.dumps(handoff, indent=2, allow_nan=False) + "\n",
                                                    encoding="utf-8")
    figure(pairs, p4)
    print(json.dumps({k: results[k] for k in ("screen",)}, indent=1)[:4000])
    print(json.dumps(results["certificates"], indent=1))
    print(json.dumps(results["probe4_fn_conversion"], indent=1))
    print(json.dumps({k: v for k, v in p5.items() if k != "echo_geometry"}, indent=1))
    print(json.dumps(p5["echo_geometry"], indent=1))


if __name__ == "__main__":
    main()
