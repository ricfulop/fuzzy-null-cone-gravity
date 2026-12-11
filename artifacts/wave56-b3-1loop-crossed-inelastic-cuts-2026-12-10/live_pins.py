"""Refresh declaration pins using HTTPS GET only."""
import json
import re
from concurrent.futures import ThreadPoolExecutor
import subprocess

PINS = (
    ("leanprover-community/mathlib4", "Mathlib/Algebra/Order/Ring/Defs.lean", "ordered positivity"),
    ("ricfulop/fuzzy-null-cone-gravity", "exploratory/wave49_cinf_eikonal_3pm_bridge/lean/Wave49.lean", "PM scaling"),
    ("ricfulop/fuzzy-null-cone-gravity", "exploratory/wave25_X_U2_T1_photon_control_audit/lean/PhotonControlAudit.lean", "optical flux"),
)


def get(endpoint, **params):
    args = ["curl", "-fsSL", "--max-time", "25", "--get", "https://api.gigalean.org/api/v1/" + endpoint]
    for key, value in params.items():
        args.extend(("--data-urlencode", f"{key}={value}"))
    return json.loads(subprocess.check_output(args))


def declaration(item):
    repo, path, scope = item
    doc = get("decls", repo=repo, path=path)
    url = doc["url"]
    sha = re.search(r"/blob/([0-9a-f]{40})/", url).group(1)
    names = [d["name"] for d in doc["declarations"]]
    if not names or doc["sorry_count"] != 0 or doc["axiom_count"] != 0:
        raise ValueError(f"declaration audit failed for {path}")
    return dict(repo=repo, path=path, scope=scope, sha=sha, url=url, names=names,
                sorry_count=doc["sorry_count"], axiom_count=doc["axiom_count"])


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=3) as pool:
        pins = list(pool.map(declaration, PINS))
    print(json.dumps(pins, indent=2))
