"""Cross-check archived aligned controls before evaluating non-aligned strata."""
import json
from pathlib import Path
from exact import rank_q
from fixed import restricted
from mass import matching
from model24 import HIGGS, TRIPLETS

ROOT = Path(__file__).parent


def aligned_controls(model, mass):
    import couplings as prior
    from search import Searcher, verify_witness

    search = Searcher("z4r")
    fields = model.fields
    published = prior.published_components(fields, model.data)
    bare = [(n.split("[")[0], w) for n, w in published]
    control = prior.stabilizer_rank_bound(fields, bare)
    published_report = {
        "abelian_rank": prior.abelian_rank_published(fields, model.data)["abelian_rank"],
        "higgs_bound": control["higgs_rank_bound"],
        "triplet_bound": control["triplet_rank_bound"],
        "unbroken_U1": search.unbroken_u1(bare),
    }
    assert list(published_report.values()) == [7, 5, 3, 2]
    archived = json.loads((ROOT / "x23f/aligned_strata.json").read_text())
    checks = []
    for row in archived:
        components = [(n, sorted(fields[n]["weights"])[i]) for n, i in row["support"]]
        positions = {n: (model.weights.get(n, fields[n]["weights"]).index(w),) for n, w in components}
        active = restricted(model, positions, range(len(model.invariants)))
        edges = mass.upper(active)
        upper = [len(matching(b, edges)) for b in (HIGGS, TRIPLETS)]
        a = search.exact_positive(components)
        assert a is not None
        assert all(sum(x * w[i] for x, (_, w) in zip(a, components)) == -search.T[i]
                   for i in range(16))
        assert any(t != 0 for t in search.T)
        assert rank_q([model.invariants[i].q for i in active]) == 8
        exact = verify_witness(search, components, a)
        assert exact["all_phases_exact"] and exact["dflat_exact"] and exact["theta_ok"]
        assert exact["unbroken_u1"] == 1
        assert not all(sum(x * w[i] for x, (_, w) in zip(a, components)) == search.T[i]
                       for i in range(16))
        assert upper == [4, 2]
        checks.append({"seed": row["seeds"], "upper": upper, "rank": 8, "active": active,
                       "coefficients": [str(x) for x in a]})
    return {"published": published_report, "aligned_strata": checks}
