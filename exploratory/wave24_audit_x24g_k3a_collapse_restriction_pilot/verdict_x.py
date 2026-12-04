"""Audit verdicts computed from grades (erratum 51). No verdict is hard-wired.

Grades are PASS / FAIL / OPEN unless stated. Every verdict class is reachable
(tests flip single grades and check the verdict moves).
"""

SEVERITIES = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")


def exclusion_verdict(g):
    """Strict disjoint-stencil exclusion on the 24G inventory.

    g keys: rank_recompute (my exact ranks >= 2 on every recomputed irreducible
    mark), explicit_minors (a nonzero 2x2 minor exhibited for each), kernel_lemma
    (disjoint classes lie in the restriction kernel; checked as d_all <= toric
    kernel on every mark), scope_limits ('PRESENT' or 'NONE').
    """
    core = (g["rank_recompute"], g["explicit_minors"], g["kernel_lemma"])
    if "FAIL" in core:
        return "REFUTED"
    if "OPEN" in core:
        return "UNDETERMINED"
    return "CONFIRMED-WITH-SCOPE" if g["scope_limits"] == "PRESENT" else "CONFIRMED"


VARIANTS = (
    ("generalized_variant", "K3a-rho=r (r quiver D-terms; published disjoint support spans the restriction kernel)"),
    ("other_phase_p2", "K3a-P2-other-phase (2-face-interior P^2 in a different fine triangulation)"),
)


def generalized_grade(marks):
    """Grade the rho = r variant from per-mark facts (each a dict with keys
    deficit_generalized, weak_dP, contraction, margin_ok, isolated_obstructed).

    A candidate has zero generalized deficit, passes the weak-dP filter and is
    not certified to drag other curves of X with it (isolated_obstructed: some
    curve outside S has its class in the span of S's curve classes, so no
    Kaehler-cone face shrinks S alone).
    PASS: a candidate with a certified toric point contraction and a nonnegative
    literal charge margin. OPEN: a candidate exists but its contraction is not
    certified or its literal margin is negative. FAIL: no candidate.
    """
    cands = [m for m in marks if m["deficit_generalized"] <= 0 and m["weak_dP"]
             and not m["isolated_obstructed"]]
    if any(m["contraction"] == "CERTIFIED" and m["margin_ok"] for m in cands):
        return "PASS"
    return "OPEN" if cands else "FAIL"


def k3a_verdict(g):
    """K3a route on the audited seeds.

    g keys: exclusion (from exclusion_verdict), generalized_variant and
    other_phase_p2 (PASS / OPEN / FAIL each). The strict stencil itself is
    struck whenever the exclusion is confirmed; a named variant that passes its
    geometric screen keeps the route alive as GO on that variant.
    Returns (verdict, named variant or None).
    """
    passing = [name for key, name in VARIANTS if g[key] == "PASS"]
    if passing:
        return "GO on named variant", passing[0]
    if g["exclusion"] in ("CONFIRMED", "CONFIRMED-WITH-SCOPE"):
        return "STRIKE-ONE (scoped)", None
    return "INCOMPLETE", None


def strike_count(entries):
    """Strikes for one narrow sub-family under erratum 36 rule 3.

    entries: ordered list of {"track", "outcome"} with outcome in
    CERTIFIED_STRUCTURAL, LITERAL_FLUX_SPECIFIC, NARROWED, OPEN.
    Returns (strict, inclusive, stop_strict, stop_inclusive): strict counts
    certified structural obstructions only; inclusive also counts literal
    flux-specific obstructions. A stop needs two consecutive counted tracks.
    """
    def count(kinds):
        tracks = []
        for e in entries:
            if e["outcome"] in kinds and e["track"] not in tracks:
                tracks.append(e["track"])
        return len(tracks)

    def stop(kinds):
        seq = []
        for e in entries:
            if not seq or seq[-1][0] != e["track"]:
                seq.append([e["track"], False])
            seq[-1][1] = seq[-1][1] or e["outcome"] in kinds
        run = best = 0
        for _, hit in seq:
            run = run + 1 if hit else 0
            best = max(best, run)
        return best >= 2

    strict = {"CERTIFIED_STRUCTURAL"}
    inclusive = strict | {"LITERAL_FLUX_SPECIFIC"}
    return count(strict), count(inclusive), stop(strict), stop(inclusive)


def rank_routes(routes):
    """Order C1 routes by labelled judgment inputs.

    Each route: id, cost_core_h (> 0), p_kill (judgment, 0..1), reach (how many
    of C1, C2-path, C4-tier-path a success advances, 0..3), blocked (bool: waits
    on another track). Score = (1 - p_kill) * reach / cost; blocked routes sort
    after unblocked ones. Ties break on id.
    """
    def key(r):
        score = (1 - r["p_kill"]) * r["reach"] / r["cost_core_h"]
        return (r["blocked"], -score, r["id"])
    ordered = sorted(routes, key=key)
    return [{**r, "score": round((1 - r["p_kill"]) * r["reach"] / r["cost_core_h"], 6)} for r in ordered]


def finding_tally(findings):
    tally = {s: 0 for s in SEVERITIES}
    for f in findings:
        tally[f["severity"]] += 1
    return tally


def recommendation(k3a, exclusion, top_route):
    """Section E recommendation (PASS / HOLD / KILL) for the strict-stencil K3a pilot.

    KILL only for a refuted 24G exclusion (its evidence fails); PASS never, since
    no C1 witness exists here; otherwise HOLD, naming the single next computation.
    """
    verdict, variant = k3a
    if exclusion == "REFUTED":
        return "KILL 24G exclusion record; rerun the inventory"
    if verdict == "GO on named variant":
        return f"HOLD strict stencil (strike one); next C1 computation: route {top_route} ({variant})"
    if verdict == "STRIKE-ONE (scoped)":
        return f"HOLD strict stencil (strike one); next C1 computation: route {top_route}"
    return f"HOLD pending data; next C1 computation: route {top_route}"
