"""A validation gate for future solver receipts, not a physics solver."""
from enum import Enum


class Receipt(Enum):
    CERTIFIED_PASS = "certified_pass"
    CERTIFIED_FAIL = "certified_fail"
    UNKNOWN = "unknown"


REQUIRED = {
    "HET": ("geometry", "equivariance", "bianchi", "stability", "spectrum", "charge_lattice",
            "proton", "unification", "yukawa", "stabilized_hessian"),
    "IIB": ("geometry", "involution", "brane_k_fw", "quantized_flux_and_tadpole", "instanton",
            "higgs_branch", "spectrum", "charge_lattice", "proton", "unification",
            "yukawa", "stabilized_hessian"),
    "YUK": ("smooth_admission", "anomaly_and_stability_admission", "c2_admission",
            "c4_admission", "exact_rank_admission", "metric_and_harmonic_error",
            "physical_rank", "mass_ckm"),
}


def classify(pipeline, receipts):
    """Check already independently verified certificates on a single row."""
    required = set(REQUIRED[pipeline])
    if set(receipts) != required or any(type(status) is not Receipt for status in receipts.values()):
        raise ValueError("Expected one typed receipt per required predicate")
    if Receipt.CERTIFIED_FAIL in receipts.values():
        return "STOP"
    if Receipt.UNKNOWN in receipts.values():
        return "HOLD"
    return "GO"
