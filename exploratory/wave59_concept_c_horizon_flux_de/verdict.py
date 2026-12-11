"""Deterministic classifier of parsed results/evidence.json and design_gate.json."""

FULL = "CONCEPT_C_VIABLE_NO_FIFTH_FORCE"
PARTIAL = "CONCEPT_C_PARTIALLY_VIABLE"
BLOCKED = "CONCEPT_C_OBSTRUCTED"
MODELS = ("LCDM", "CPL", "C-I", "C-II", "C-III")
SAMPLES = ("DESY5", "PantheonPlus", "Union3")
MODES = ("background", "joint")
SCOPES = ("full_rsd_window_likelihood", "cmb_compression_validated",
          "local_completion", "radiation_hierarchy", "cpl_crossing_closure")


def require(condition):
    if not condition:
        raise ValueError("invalid or incomplete evidence")


def mapping(value, names):
    require(type(value) is dict and set(value) == set(names))
    return value


def number(value):
    require(type(value) in (int, float) and -1e100 < value < 1e100)
    return value


def integer(value, lower):
    require(type(value) is int and value >= lower)
    return value


def boolean(value):
    require(type(value) is bool)
    return value


def frozen_design(design):
    require(type(design["schema"]) is int and design["schema"] == 1)
    require(tuple(design["models"]) == MODELS and tuple(design["samples"]) == SAMPLES)
    require(tuple(design["modes"]) == MODES and tuple(design["scopes"]) == SCOPES)
    thresholds = {
        "beta_abs_min": .0001, "beta_abs_max": .5, "transition_z": [.3, 1.0],
        "gsl_floor": 0., "density_min": 0., "constraint_max": .0001,
        "refinement_max": .003, "growth_ratio_max": 20.,
        "doom_min_positive_exponent": 20., "doom_min_log_gain": 20.,
        "doom_exponent_relative_error_max": .05, "competitive_delta_chi2_max": 6.,
        "full_delta_aic_vs_lcdm_max": -2., "full_delta_bic_vs_lcdm_max": 0.,
    }
    require(design["thresholds"] == thresholds)
    return thresholds


def row_check(row, model, mode):
    mapping(row, ("chi2", "aic", "bic", "n", "k", "parameters", "converged", "components"))
    score, aic, bic = (number(row[key]) for key in ("chi2", "aic", "bic"))
    n = integer(row["n"], 25)
    k = 4 + (mode == "joint") + (2 if model == "CPL" else int(model != "LCDM"))
    require(type(row["k"]) is int and row["k"] == k and k < n)
    params = ["omega_c", "h", "rd" if mode == "background" else "omega_b"]
    if mode == "joint":
        params.append("sigma8")
    params.extend(["w0", "wa"] if model == "CPL" else ([] if model == "LCDM" else ["beta"]))
    for value in mapping(row["parameters"], params).values():
        number(value)
    parts = mapping(row["components"], ("bao", "sn") if mode == "background" else
                    ("bao", "sn", "cmb", "rsd"))
    require(all(number(value) >= 0 for value in parts.values()))
    require(score >= 0 and abs(sum(parts.values()) - score) < 1e-7)
    require(abs(aic - score - 2 * k) < 1e-7)
    # Exponentiate the reported penalty to verify k*log(n) without imports.
    require(abs(2.718281828459045 ** ((bic - score) / k) / n - 1) < 1e-8)
    return boolean(row["converged"])


def physical_check(physics, beta, model, t):
    mapping(physics, ("beta", "gamma", "ppn_beta", "gdot", "baryon_coupling",
                      "conformal_coupling", "gsl_min", "density_min", "w_vacuum",
                      "vacuum_momentum", "vacuum_pressure_rest", "cs2_min",
                      "constraint", "refinement", "growth_ratio", "k_min", "k_max",
                      "a_min", "a_max", "modes", "z_gsl_max", "crossings"))
    for key in physics:
        if key != "crossings":
            number(physics[key])
    crossings = physics["crossings"]
    require(type(crossings) is list)
    for z in crossings:
        require(number(z) >= 0)
    require(physics["beta"] == beta)
    return all((
        t["beta_abs_min"] <= abs(beta) <= t["beta_abs_max"],
        physics["gamma"] == physics["ppn_beta"] == 1,
        physics["gdot"] == physics["baryon_coupling"] == physics["conformal_coupling"] == 0,
        physics["w_vacuum"] == -1,
        physics["vacuum_momentum"] == physics["vacuum_pressure_rest"] == 0,
        physics["cs2_min"] >= 0,
        physics["gsl_min"] >= t["gsl_floor"], physics["density_min"] > t["density_min"],
        0 <= physics["constraint"] <= t["constraint_max"],
        0 <= physics["refinement"] <= t["refinement_max"],
        0 < physics["growth_ratio"] <= t["growth_ratio_max"],
        physics["k_min"] == 1e-4, physics["k_max"] == .2,
        physics["a_min"] == 1e-4, physics["a_max"] == 1.,
        integer(physics["modes"], 2) >= 9, physics["z_gsl_max"] == 1100,
        (len(crossings) == 1 and t["transition_z"][0] <= crossings[0] <= t["transition_z"][1])
        if model == "C-III" else len(crossings) == 0,
    ))


def classify(evidence, design):
    try:
        t = frozen_design(design)
        e = mapping(evidence, ("schema", "panel", "physics", "doom", "integrity", "scope"))
        require(type(e["schema"]) is int and e["schema"] == 1)
        doom = mapping(e["doom"], ("w", "doom_factor", "analytic_exponent", "measured_exponent",
                                   "log_gain", "stable_sign_log_gain", "integrated"))
        for key in doom:
            if key != "integrated":
                number(doom[key])
        require(boolean(doom["integrated"]) and doom["w"] == -.99 and doom["doom_factor"] > 0)
        exponent = doom["analytic_exponent"]
        require(exponent >= t["doom_min_positive_exponent"])
        require(abs(doom["measured_exponent"]/exponent-1) <= t["doom_exponent_relative_error_max"])
        require(doom["log_gain"] >= t["doom_min_log_gain"] and doom["stable_sign_log_gain"] < 10)
        integrity = mapping(e["integrity"], ("lean_theorems", "lean_mutations", "live_pins", "input_hashes",
                                             "counterfactuals", "figures"))
        require(integer(integrity["lean_theorems"], 24) == integer(integrity["lean_mutations"], 24))
        require(integer(integrity["live_pins"], 4) >= 4 and boolean(integrity["input_hashes"]))
        require(integer(integrity["counterfactuals"], 4) >= 4 and integer(integrity["figures"], 2) >= 2)
        full_scope = all([boolean(value) for value in mapping(e["scope"], SCOPES).values()])
        mapping(e["panel"], SAMPLES)
        mapping(e["physics"], SAMPLES)
        all_controls = True
        physical = {model: True for model in MODELS[2:]}
        partial = physical.copy()
        full = physical.copy()
        for sample in SAMPLES:
            panel = mapping(e["panel"][sample], MODES)
            mapping(e["physics"][sample], MODELS[2:])
            for mode, rows in panel.items():
                mapping(rows, MODELS)
                converged = {model: row_check(rows[model], model, mode) for model in MODELS}
                require(len({row["n"] for row in rows.values()}) == 1)
                all_controls = all_controls and converged["LCDM"] and converged["CPL"]
                for model in MODELS[2:]:
                    row, lcdm, cpl = (rows[name] for name in (model, "LCDM", "CPL"))
                    beta = row["parameters"]["beta"]
                    require(t["beta_abs_min"] <= abs(beta) <= t["beta_abs_max"])
                    lcdm_ok = row["chi2"] - lcdm["chi2"] <= t["competitive_delta_chi2_max"]
                    cpl_ok = row["chi2"] - cpl["chi2"] <= t["competitive_delta_chi2_max"]
                    full[model] &= converged[model] and lcdm_ok and cpl_ok
                    if mode == "joint":
                        physical[model] &= physical_check(e["physics"][sample][model], beta, model, t)
                        partial[model] &= converged[model] and lcdm_ok
                        full[model] &= (
                            row["aic"] - lcdm["aic"] <= t["full_delta_aic_vs_lcdm_max"] and
                            row["bic"] - lcdm["bic"] <= t["full_delta_bic_vs_lcdm_max"]
                        )
        if all_controls and full_scope and any(physical[m] and full[m] for m in physical):
            return FULL
        if all_controls and any(physical[m] and partial[m] for m in physical):
            return PARTIAL
    except (KeyError, ValueError, TypeError, OverflowError, ZeroDivisionError, AttributeError):
        return BLOCKED
    return BLOCKED
