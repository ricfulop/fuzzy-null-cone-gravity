"""Recompute the SU(5) projection's SNR figures with the 24I unit-modulus sd bound.

The frozen projection (results.json, commit d959b63) used sd = 0.751, the measured
SU(4) spread value (decision D01). Review #321 (P3) pointed out that
sd = sqrt(1 - phi^2), the bound 24I's predicted-SNR formula uses (24I stats.py,
line 124), is the conservative choice while the SU(5) per-sample sd is unmeasured.

This script leaves results.json untouched. It recomputes every SNR-based figure
under that bound and writes sd_correction.json.

    SNR           = phi * sqrt(n_post / (2 tau)) / sd     (design_gate.json, SNR rule)
    tau_star_snr5 = n_post * phi^2 / (50 sd^2)            (design_gate.json, tau_star_snr5)
    band          FAIL < 2 <= MARGINAL < 5 <= PASS        (24I analysis.py, line 156)

Block qualification, the block-rule boundaries and the pilot's frozen verdict do not
depend on sd, so they are not recomputed here.
"""
import hashlib
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_PATH = os.path.join(HERE, "results.json")
OUT_PATH = os.path.join(HERE, "sd_correction.json")
ADVERSARIAL_PHI = 0.3397  # photon #321, P3: 1-SE adversarial phi5, quoted SNR 6.04


def snr(phi, n_post, tau, sd):
    return phi * math.sqrt(n_post / (2.0 * tau)) / sd


def tau_star_snr5(n_post, phi, sd):
    return n_post * phi * phi / (50.0 * sd * sd)


def band(value):
    if value < 2.0:
        return "FAIL"
    if value < 5.0:
        return "MARGINAL"
    return "PASS"


def sd_bound(phi):
    """Var(X) <= E[X^2] - phi^2 <= 1 - phi^2 for any X with |X| <= 1 and E[X] = phi."""
    return math.sqrt(1.0 - phi * phi)


def sha256_of(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


def _strict_constant(name):
    raise ValueError("non-standard JSON constant in results: " + name)


def load_results(path=RESULTS_PATH):
    with open(path, encoding="utf-8") as handle:
        return json.load(handle, parse_constant=_strict_constant)


def _find(rows, cost_law, scenario):
    matches = [r for r in rows if r["cost_law"] == cost_law and r["tau_scenario"] == scenario]
    if len(matches) != 1:
        raise ValueError("expected one row for %s / %s, found %d" % (cost_law, scenario, len(matches)))
    return matches[0]


def _snr_row(phi, sd_old, sd_new, stored, n_post, tau, extra):
    snr_new = snr(phi, n_post, tau, sd_new)
    row = dict(extra)
    row.update({
        "n_post_burn": n_post,
        "tau_max": tau,
        "snr_stored_old": stored,
        "snr_recomputed_old": snr(phi, n_post, tau, sd_old),
        "snr_new": snr_new,
        "band_old": band(stored),
        "band_new": band(snr_new),
        "flipped": band(stored) != band(snr_new),
    })
    return row


def build(results, results_sha256):
    phi = results["phi"]["phi5_min_spread"]
    sd_old = results["sd"]["sd_conservative"]
    sd_new = sd_bound(phi)
    sd_adv = sd_bound(ADVERSARIAL_PHI)
    tau_meas = results["tau"]["phase_real_su4_spread"]

    pilot_rows = []
    for row in results["pilot_rows_7_15"]:
        pilot_rows.append(_snr_row(
            phi, sd_old, sd_new, row["snr_min_phi_sd_conservative"], row["n_post_burn"], row["tau_max"],
            {"cost_law": row["cost_law"], "block_size": row["block_size"],
             "tau_scenario": row["tau_scenario"], "qualifies_on_blocks": row["qualifies_on_blocks"],
             "verdict_stored": row["verdict"]}))

    production_rows = []
    for row in results["production_rows"]:
        production_rows.append(_snr_row(
            phi, sd_old, sd_new, row["snr_min_phi_sd_conservative"], row["n_post_burn"], row["tau_max"],
            {"block_size": row["block_size"], "tau_scenario": row["tau_scenario"],
             "qualifies_on_blocks": row["qualifies_on_blocks"], "verdict_stored": row["verdict"]}))

    tau_rows = []

    def add_tau(name, n_post, stored, tau_qualify):
        tau_rows.append({
            "name": name,
            "n_post_burn": n_post,
            "tau_star_qualify_block_rule": tau_qualify,
            "tau_star_snr5_stored": stored,
            "tau_star_recomputed_old": tau_star_snr5(n_post, phi, sd_old),
            "tau_star_snr5_new": tau_star_snr5(n_post, phi, sd_new),
        })

    bd = results["boundaries"]
    add_tau("7-15 dense boundary, 20 min", bd["D_law_dense_cubic"]["n_post_burn_7_15"],
            bd["D_law_dense_cubic"]["tau_star_snr5"], bd["D_law_dense_cubic"]["tau_star_qualify"])
    add_tau("7-15 central boundary, 20 min", bd["D_law_q34_spread_central"]["n_post_burn_7_15"],
            bd["D_law_q34_spread_central"]["tau_star_snr5"], bd["D_law_q34_spread_central"]["tau_star_qualify"])
    alt = results["alternatives"]
    for setting, label in (("pilot_14_30_setting", "14-30"), ("pilot_single_setting_40min", "single 40-min 7-15")):
        for law, lname in (("D_law_dense_cubic", "dense"), ("D_law_q34_spread_central", "central")):
            entry = alt[setting][law]
            add_tau("%s %s" % (label, lname), entry["n_post_burn"], entry["tau_star_snr5"], entry["tau_star_qualify"])

    def tau_new(name):
        matches = [r for r in tau_rows if r["name"] == name]
        if len(matches) != 1:
            raise ValueError("missing boundary row: " + name)
        return matches[0]

    dense20 = _find(pilot_rows, "D_law_dense_cubic", "measured_su4_spread")
    single_dense_n = alt["pilot_single_setting_40min"]["D_law_dense_cubic"]["n_post_burn"]
    single_central_n = alt["pilot_single_setting_40min"]["D_law_q34_spread_central"]["n_post_burn"]
    headline = {
        "pilot_20min_dense_7_15_at_measured_tau": {
            "snr_old": dense20["snr_stored_old"], "snr_new": dense20["snr_new"],
            "band_new": dense20["band_new"], "flipped": dense20["flipped"],
        },
        "pilot_20min_dense_tau_star_snr5": {
            "old": tau_new("7-15 dense boundary, 20 min")["tau_star_snr5_stored"],
            "new": tau_new("7-15 dense boundary, 20 min")["tau_star_snr5_new"],
        },
        "single_40min_dense_at_measured_tau": {
            "n_post_burn": single_dense_n, "snr_new": snr(phi, single_dense_n, tau_meas, sd_new),
        },
        "single_40min_central_at_measured_tau": {
            "n_post_burn": single_central_n, "snr_new": snr(phi, single_central_n, tau_meas, sd_new),
        },
        "single_40min_dense_tau_star_snr5": {
            "old": tau_new("single 40-min 7-15 dense")["tau_star_snr5_stored"],
            "new": tau_new("single 40-min 7-15 dense")["tau_star_snr5_new"],
        },
        "single_40min_central_tau_star_snr5": {
            "old": tau_new("single 40-min 7-15 central")["tau_star_snr5_stored"],
            "new": tau_new("single 40-min 7-15 central")["tau_star_snr5_new"],
        },
    }

    return {
        "lane": "wave25_D_su5_readiness",
        "correction": "SNR standard deviation = sqrt(1 - phi5_min^2), the unit-modulus bound of 24I stats.py (line 124)",
        "review": "photon #321, P3",
        "supersedes": "decision D01 sd choice (0.751) for SNR purposes only; results.json and design_gate.json are frozen and unchanged",
        "input_sha256_results_json": results_sha256,
        "phi5_min_spread": phi,
        "sd_old": sd_old,
        "sd_new": sd_new,
        "sd_ratio_old_over_new": sd_old / sd_new,
        "pilot_rows_7_15": pilot_rows,
        "production_rows": production_rows,
        "boundaries_and_alternatives": tau_rows,
        "headline": headline,
        "adversarial_check": [{
            "source": "photon #321, P3",
            "quantity": "SNR at 1-SE adversarial phi5 = 0.3397, single 40-min 7-15 setting, dense cubic law, tau = measured SU(4) spread",
            "photon_quoted": 6.04,
            "phi": ADVERSARIAL_PHI,
            "sd": sd_adv,
            "recomputed": snr(ADVERSARIAL_PHI, single_dense_n, tau_meas, sd_adv),
            "status": "REPRODUCED to two decimals (6.044) under the scenario's own bound sd_bound(0.3397). The earlier build paired phi = 0.3397 with sd_bound(phi5_min_spread) and printed 6.18; that mixed value is superseded. Photon to confirm the definition.",
        }],
        "unchanged": [
            "qualifies_on_blocks and the block-rule boundaries 8.25, 11.8, 20.3, 27.4: functions of n_post, tau and the block rule, not of sd",
            "pilot frozen gate bedd0ae: verdicts use measured blocked SEs; its freeze note quotes the old prior 0.751 as documentation only",
            "top-line verdict CONDITIONAL: rests on unmeasured SU(5) mixing",
        ],
    }


def main():
    results = load_results()
    payload = build(results, sha256_of(RESULTS_PATH))
    text = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"
    with open(OUT_PATH, "w", encoding="utf-8") as handle:
        handle.write(text)
    print(json.dumps(payload["headline"], indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
