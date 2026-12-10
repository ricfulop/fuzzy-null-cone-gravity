"""Keep the canonical finite-horizon calibration and the high-energy SM48 ceiling distinct."""
import json
import math
from pathlib import Path

INPUTS = Path(__file__).resolve().parent / "inputs"


def scale():
    card = json.loads((INPUTS / "toe_parameter_card.json").read_text())
    prior = json.loads((INPUTS / "prior_scale.json").read_text())
    scan = json.loads((INPUTS / "species_scan.json").read_text())
    rows = scan["rows"] if isinstance(scan, dict) else scan
    row, = (r["result"] for r in rows if r["result"]["alpha"] == 1000.5)
    m_smg = 3.29e15
    lam = card["Lambda_sp"]
    old = prior["rows"]["W_411"]["values"]["lambda_sp_GeV"]
    scale_gev = {"292": lam*math.sqrt(411/292), "411": lam, "SMG": m_smg}
    cells = {w: 8*math.pi*(2.43536e18/value)**2 for w,value in scale_gev.items()}
    return {"W": card["W"], "g_uv": card["g*_UV"], "canonical": lam, "prior": old,
            "M_SMG": m_smg, "shift_relative": (old-lam)/lam, "A_min": {w:4*math.pi*a for w,a in cells.items()},
            "cell_area": cells, "lambda_GeV": scale_gev, "alpha": row["alpha"],
            "high_alpha_ceiling": row["roots"][-1]["root"], "high_alpha_sector": 292,
            "high_alpha_levels": row["levels"]}
