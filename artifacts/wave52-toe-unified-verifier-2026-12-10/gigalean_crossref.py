"""Retrieve declaration slices through read-only API requests."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
from urllib.parse import urlencode
from urllib.request import urlopen

BASE = "https://api.gigalean.org/api/v1/"
OUT = Path(__file__).with_name("results") / "gigalean_crossref.json"
PHYSLIB = "leanprover-community/physlib"
TAU = "TauCetiProject/TauCeti"
OWN = "ricfulop/fuzzy-null-cone-gravity"
PINS = {
    PHYSLIB:"7e0bd142f6b8a8cb93a262a176659e99affa052e",
    TAU:"ba0390d8fd9facf55f1932147519a0b3d99fe411",
    OWN:"b2ac9714176dbbc3a8415a0509b8a2edc3650be9",
}
TARGETS = [
    (PHYSLIB, "Physlib/Particles/StandardModel/Representations.lean"),
    (PHYSLIB, "Physlib/Particles/StandardModel/AnomalyCancellation/Basic.lean"),
    (PHYSLIB, "Physlib/Particles/StandardModel/Fermions/DownSinglet.lean"),
    (PHYSLIB, "Physlib/Particles/StandardModel/Fermions/LeptonDoublet.lean"),
    (TAU, "TauCeti/Analysis/PositiveDefinite/SemigroupGroup/FourierLaplace/PositiveDefinite.lean"),
    (OWN, "paper1/lean4/lean4_path2_uv_completion.lean"),
    (OWN, "exploratory/unified_cavity_ii1/unified_cavity_ii1.lean"),
    (OWN, "exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/lean/SM48.lean"),
    (OWN, "exploratory/wave51_horizon_page_5pt_r3/lean/Wave51R3.lean"),
]


def get(endpoint, **args):
    with urlopen(BASE + endpoint + "?" + urlencode(args), timeout=20) as response:
        return json.load(response)


def record(target):
    repo, path = target
    data = get("decls", repo=repo, path=path)
    declarations = [{"name": d["name"], "kind": d["kind"],
                     "signature_sha256": sha256(d["signature"].encode()).hexdigest()}
                    for d in data["declarations"]]
    return {
        "repo": repo, "path": path, "module": path.removesuffix(".lean").replace("/", "."),
        "sha": data["head_sha"], "url": data["url"],
        "declarations": declarations,
        "theorem_names": [d["name"] for d in declarations if d["kind"] in ("lemma", "theorem")],
    }


def check(data):
    assert data["endpoint"] == BASE + "decls"
    assert [(r["repo"], r["path"]) for r in data["records"]] == TARGETS
    for row in data["records"]:
        assert row["sha"] == PINS[row["repo"]]
        assert row["url"] == f"https://github.com/{row['repo']}/blob/{row['sha']}/{row['path']}"
        assert row["module"] == row["path"].removesuffix(".lean").replace("/", ".")
        assert row["declarations"] and all(d["name"] and re.fullmatch(r"[a-f0-9]{64}", d["signature_sha256"]) for d in row["declarations"])
        assert row["theorem_names"] == [d["name"] for d in row["declarations"]
                                        if d["kind"] in ("lemma", "theorem")]
    return len(data["records"])


if __name__ == "__main__":
    if sys.argv[1:] == ["--check"]:
        print(f"{check(json.loads(OUT.read_bytes()))} saved declaration references")
    else:
        get("stats")
        with ThreadPoolExecutor(max_workers=5) as pool:
            data = {"endpoint": BASE + "decls", "records": list(pool.map(record, TARGETS))}
        check(data)
        OUT.write_text(json.dumps(data, indent=2, sort_keys=True, ensure_ascii=False)+"\n")
