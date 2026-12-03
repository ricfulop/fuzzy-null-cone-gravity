"""Assemble the audit handoff from independently replayable evidence."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE/name).read_text())


def build():
    intersection = read("intersection.json")
    r43, r33 = (intersection[k] for k in ("row43", "row33"))
    witness = read("e1s_certificate.json")
    generic = read("gen_certificate.json")
    r33_sample = read("row33_certificate.json")
    replay = read("upstream_replay.json")
    return {
        "audited_commit": replay["upstream"],
        "verdict": {"row43_divisor_product_flux": "CONFIRMED_OBSTRUCTED",
                    "row43_general_escape": "OPEN",
                    "row33": "OPEN",
                    "p3_hot_backup_recommendation": "HOLD"},
        "row43": {
            **{k: r43[k] for k in ("row", "chi", "rank_L", "smith", "discriminant_order", "conditions_rank",
                                   "G_squared", "N_D3", "x_order", "corrected_flux_agrees", "family_checks")},
            "witness": {k: r43["surfaces"]["sec_e1|s"][k] for k in ("G", "c2", "x", "perp_square")},
            "residual": {k: r43["surfaces"]["E1s_residual"][k] for k in ("G", "c2", "x")},
            "smooth_witness_charts": len(witness["smoothness"]["charts"]),
            "smooth_reference_charts": len(generic["smoothness"]["charts"]),
            "prime": witness["smoothness"]["prime"],
            "surface_charts_over_Q": witness["surfaces_QQ"]["e1"]["nonempty_charts"],
            "escape": r43["escape"],
        },
        "row33": {
            **{k: r33[k] for k in ("row", "chi", "smith", "G_squared", "N_D3", "x_order", "K_order", "K_perp_order",
                                   "six_family", "sec_e1_y_projects_to_x_mod_L", "four_section_gram",
                                   "g32_split_classes", "K_perp_order_with_g32")},
            "paired_classes": len(r33["surfaces"]),
            "smooth_charts": len(r33_sample["smoothness"]["charts"]),
            "prime": r33_sample["smoothness"]["prime"],
            "surface_checks": r33_sample["surfaces_mod_p"],
        },
        "replay": {k: replay[k] for k in ("mirror_byte_identical", "pytest", "lean",
                                        "changed_json_after_excluding_timing")},
        "wave19_decisive": "Test the marked class 4x in (H^4(Y,Z)/torsion)/4 on the certified row-33 member.",
    }


if __name__ == "__main__":
    (HERE/"audit_handoff.json").write_text(json.dumps(build(), indent=2, allow_nan=False)+"\n")
