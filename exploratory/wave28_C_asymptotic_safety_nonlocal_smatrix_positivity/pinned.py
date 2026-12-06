"""Read-only replay of the pinned bounds and source-backed partial model packets."""
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from fractions import Fraction as Q

REPLAY = """
import json
import sys
from fractions import Fraction
import uv_eft_gate as gate

bounds = gate.load_certified_bounds()
request = json.load(sys.stdin)
model_results = {}
for name, partial in request.items():
    model_results[name] = gate.evaluate_uv_vacuum(partial, bounds=bounds)
print(json.dumps({"bounds": bounds, "model_results": model_results},
                 sort_keys=True, allow_nan=False,
                 default=lambda q: str(q) if isinstance(q, Fraction) else float(q)))
"""


def build_packets():
    # Use the published Anselmi–Piva benchmark m_2=10^11 GeV (PDF p. 17)
    # with the pinned reduced Planck convention. The packet contains only the
    # minimal local tree derivative-order increments. No physical cutoff is supplied.
    mp = Q("2.43536e18")
    mass = Q(10**11)
    beta_c = -mp**2 / (2*mass**2)  # action coefficient of C² is beta_c/2
    tree = {"g_2": str(4*beta_c/mp**4), "f_2": 0, "beta": 0, "g_3": 0}
    return {
        "stelle_minimal_tree_at_published_mass_benchmark": tree,
        "fakeon_minimal_tree_at_published_mass_benchmark": tree,
        "stelle_plus_SM": {},
        "lee_wick_plus_SM": {},
        "fakeon_GSF_plus_SM": {},
        "draper_tanh_scalar": {},
        "draper_exponential_scalar": {},
        "glaviano_background_FRG": {},
        "knorr_fluctuation_FRG": {},
        "eichhorn_held_SM_flow": {},
    }


def replay(directory, design):
    directory = Path(directory).resolve(strict=True)
    for relative, expected in design["w26_1_sha256"].items():
        actual = hashlib.sha256((directory / relative).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"pinned SHA-256 mismatch: {relative}")
    proc = subprocess.run([sys.executable, "-B", "-E", "-s", "-c", REPLAY],
                          cwd=directory, input=json.dumps(build_packets()),
                          capture_output=True, text=True, check=True)
    return json.loads(proc.stdout)


def exact_witness_offsets(bounds):
    """Certified lower offsets at L=ln(10^6)>12, before any UV input."""
    single = bounds["single_channel"]
    coupled = bounds["coupled_multichannel"]
    pairs = {
        "A5_single_g2": (single["a5_c1_g2"], 0),
        "A1c_pure_g2": (single["a1c_pure_g2_c1"], single["a1c_pure_g2_c0"]),
        "A1c_lin_beta": (single["a1c_lin_beta_c1"], single["a1c_lin_beta_c0"]),
        "A5_cartesian_rn_wgc": (single["a5_cartesian_rn_wgc_c1"], 0),
        "A1c_gg_2x2_rn_wgc": (single["a1c_rn_wgc_c1"], single["a1c_rn_wgc_c0"]),
        "W1_hgamma_beta2_phi84": (single["w1_hgamma_beta2_c1"], single["w1_hgamma_beta2_c0"]),
        "W2_coupled_pure_g2": (coupled["pure_g2_c1"], coupled["pure_g2_c0"]),
        "W2_pure_hgamma_beta2_univ": (coupled["hgamma_univ_beta2_c1"],
                                     coupled["hgamma_univ_beta2_c0"]),
        "W2_witness1_gg_hgamma_2x2": (coupled["w1"]["c1"], coupled["w1"]["c0"]),
        "W2_witness2_gg_hh_4x4": (coupled["w2"]["c1"], coupled["w2"]["c0"]),
        "W2_witness3_4sector_5x5": (coupled["w3"]["c1"], coupled["w3"]["c0"]),
    }
    offsets = {}
    for name, (c1, c0) in pairs.items():
        c1, c0 = Q(c1), Q(c0)
        if c1 <= 0 or 12*c1+c0 <= 0:
            raise ValueError(f"nonpositive witness lower bound: {name}")
        offsets[name] = {"log_coefficient": str(c1), "constant": str(c0),
                         "strict_lower_offset": str(12*c1+c0)}
    return offsets
