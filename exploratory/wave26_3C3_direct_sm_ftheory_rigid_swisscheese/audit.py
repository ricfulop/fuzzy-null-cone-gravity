"""Evidence assembly for the frozen audit."""
from fractions import Fraction

from geometry import bases
from intersection import parity_row
from matter_parity import ROWS, ambient_component_checks, coefficient_lifts
from verdict import REQUIRED, grade


def gates(**evidence):
    return dict.fromkeys(REQUIRED) | evidence


def sen_control(base_data):
    k = base_data["c1_cubed"]
    b_euler = base_data["euler_base"]
    c1c2 = base_data["c1_c2"]
    double_cover = 2*(b_euler-c1c2-2*k)
    return {
        "generic_smooth_double_cover_euler": double_cover,
        "minasian_pugh_savelli_effective_euler": double_cover+4*k,
        "actual_top_sen_limit_and_correction_established": None,
    }


def f11(base, base_data):
    k = base_data["c1_cubed"]
    d3 = 12+Fraction(5*k, 8)-Fraction(45, 2*k)
    instantons = []
    for D, divisor in zip(base.exceptional(), base_data["exceptional"], strict=True):
        # (K|D)^2>0 and K nef implies positive K|D and intersection
        # with a generic effective representative of K.
        visible_square = int(base.integral(base.k**2*D))
        instantons.append({
            "divisor": str(D), "index": divisor["vertical_index"],
            "visible_restriction_square": visible_square, "visible_disjoint": False,
            "restriction_g4": None,
        })
        assert visible_square > 0
    return {
        "model": "F11 anticanonical",
        "S7": str(base.k), "S9": str(base.k),
        "W2": str(base.k), "W3": str(base.k),
        "intrinsic_matter_parity": False,
        "generic_anticanonical_nef_and_big": base_data["weak_fano"],
        "a": str(Fraction(-15,k)), "omega_over_K": str(Fraction(3,k)),
        "euler_fourfold_published_formula": 288+15*k,
        "flux_norm_published_formula": str(Fraction(45,k)),
        "d3": str(d3), "three_gen_published_formula": 3,
        "quantization": "vetoed_by_tadpole_integrality",
        "m5": instantons,
        "gates": gates(exact_chirality=True, positive_integer_d3=d3.denominator == 1 and d3 > 0,
                       full_shifted_quantization=False, rigid_index_one=bool(instantons),
                       visible_disjoint=False, complex_structure_flux=False),
    }


def anomaly_sums():
    # Left-handed Q, uc, dc, L, ec. A3(fund)=+1, 2T(fund)=1.
    reps = [(3,2,1,1), (3,1,-4,-1), (3,1,2,-1), (1,2,-3,0), (1,1,6,0)]
    return {
        "continuous": [
            3*sum(d2*a3 for _,d2,_,a3 in reps),
            3*sum(d2*y for d3,d2,y,_ in reps if d3 == 3),
            3*sum(d3*y for d3,d2,y,_ in reps if d2 == 2),
            3*sum(d3*d2*y**3 for d3,d2,y,_ in reps),
            3*sum(d3*d2*y for d3,d2,y,_ in reps),
        ],
        "su2_mod2_count": 3*sum(d3 for d3,d2,_,_ in reps if d2 == 2),
        "odd_mixed_su3_su2": [
            3*sum(d2 for d3,d2,_,_ in reps if d3 == 3),
            3*sum(d3 for d3,d2,_,_ in reps if d2 == 2),
        ],
        "odd_mixed_abelian_charge_sums": [
            3*sum(d3*d2*y**2 for d3,d2,y,_ in reps),
            3*sum(d3*d2*y for d3,d2,y,_ in reps),
        ],
        "full_discrete_global_anomaly_analysis": None,
    }


def vectorlike_bounds(base, W, U, S, V, top):
    K = base.k
    if top == 32:
        V = 2*K-W-V
    complete_intersections = {
        "Higgs": (W, 6*K-2*V-2*W-2*U),
        "triplet_exotic_2": (U, S+V-U),
        "triplet_exotic_4": (U, 3*K-S+V),
    }
    result = {}
    for name, (a,b) in complete_intersections.items():
        genus = int(1+base.integral(a*b*(a+b-K))/2)
        result[name] = {"genus_if_smooth_connected": genus, "pairs_if_smooth_connected": [0, (genus+1)//2]}
    return result


def parity(base):
    for top, rows in ROWS.items():
        for row in rows:
            options, walls = coefficient_lifts(base, top, row)
            entry = {
                "top": top,
                "pushdown_degrees": row,
                "negative_sum_wall_witnesses": walls,
                "lifts": [],
            }
            if not options:
                entry["gates"] = gates(smooth_allowed_geometry=False)
            for W, U, S, V, coefficients in options:
                data = parity_row(base, top, (W,U,S,V))
                d3 = Fraction(data["d3"])
                integral_d3 = d3 > 0 and d3.denominator == 1
                controls = ambient_component_checks(base, top, W, U, coefficients)
                no_component_jump = not any(item["generic_whole_ambient_component"] for item in controls)
                data.update({
                    "coefficient_classes": dict(zip(
                        (1,2,3,5,6,7,8,9,10), map(str, coefficients), strict=True
                    )),
                    "component_checks": controls,
                    "generic_fiber_component_flatness_prescreen": no_component_jump,
                    "full_smoothness_and_nonminimality": None,
                    "conditional_vectorlike_bounds": vectorlike_bounds(base,W,U,S,V,top),
                    "gates": gates(
                        smooth_allowed_geometry=False if not no_component_jump else None,
                        exact_chirality=True,
                        full_shifted_quantization=None if integral_d3 and data["wu_shift"] else False,
                        positive_integer_d3=integral_d3,
                        rigid_index_one=bool(data["m5"]),
                        visible_disjoint=bool(data["m5"]),
                        complex_structure_flux=False,
                    ),
                })
                entry["lifts"].append(data)
            yield entry


def results():
    data = []
    grading = []
    for base in bases():
        record = base.describe()
        record["sen_topological_control"] = sen_control(record)
        record["F11"] = f11(base, record)
        record["paired_tops"] = list(parity(base))
        record["stabilization"] = {
            "visible_flux_w0": "0",
            "standard_lvs_admissible_balance": False,
            "exceptional_only_susy_kklt_ads": False,
            "conditional_truncated_axion_hessian_nullity_lower_bound": (
                2 if base.exceptional() else len(base.basis)
            ),
            "full_real_mass_squared_hessian": None,
            "d3_available_for_same_base_physical_flux": None,
            "ads_or_ds_vacuum": None,
        }
        if base.exceptional():
            grading.append(record["F11"]["gates"])
            for entry in record["paired_tops"]:
                variants = [lift["gates"] for lift in entry["lifts"]] or [entry["gates"]]
                grading.extend(variants)
        data.append(record)
    return {
        "track": "W26-3C3",
        "bases": data,
        "anomaly_charge_sums": anomaly_sums(),
        "graded_row_count": len(grading),
        "tracked_cloud_runs": 0,
        "remote_spend_usd": 0,
        **grade(grading, fabricated_proxy_spectrum_used=False),
    }
