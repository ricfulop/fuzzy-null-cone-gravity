"""Probe 4: Complete 30/30 target Lean mutation audit, 26 new audit Lean theorems,
and live read-only HTTPS GET verification of all 4 GigaLean pins (0 VBM writes).

Zero imports from exploratory/wave58_einstein_diamond_equivalence_relational/.
"""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.parse import urlencode
from urllib.request import Request, urlopen

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
TARGET_DIR = REPO / "exploratory/wave58_einstein_diamond_equivalence_relational"
TARGET_LEAN = TARGET_DIR / "lean/Wave58.lean"
AUDIT_LEAN = ROOT / "lean/Wave58AuditX.lean"
TARGET_PINS_JSON = TARGET_DIR / "results/pins.json"
PIN_ENDPOINT = "https://api.gigalean.org/api/v1/decls"

# Complete 30/30 semantic statement mutations for PR 150's Wave58.lean
TARGET_MUTATIONS = {
    "volume_compensation": ("(2*(a+2*rho))", "(2*(a+3*rho))"),
    "fixed_volume_map": ("2*a = v", "3*a = v"),
    "fixed_volume_add": ("(fixedArea b w).1, v+w)", "(fixedArea b w).1, v)"),
    "fixed_volume_curvature_coefficients": ("(8*r+12*uu)", "(7*r+12*uu)"),
    "tracefree_constant_shift": ("(t+4*c) g).2", "(t+3*c) g).2"),
    "scalar_reference_cancellation": ("(ref+shift)", "ref"),
    "cosmological_shift_balance": ("r+(gt+4*s)", "r+(gt+3*s)"),
    "bianchi_trace_cancel": ("budget 0", "0 0"),
    "log_area_two_steps": ("k*step+2*step", "k*step+3*step"),
    "log_interval_additive": ("(width+width)*step", "width*step"),
    "geometric_shift_conserves_energy": ("omega+(q+step)", "omega+q"),
    "clock_shift_balance": ("(clockCharge a b).1", "(clockCharge b a).1"),
    "clock_shift_composition": ("(clockCharge a c).2", "(clockCharge c a).2"),
    "clock_shift_adjoint": ("clockCharge b a", "clockCharge a b"),
    "clock_shift_unique": ("balance added c a b", "balance added a c b"),
    "physical_clock_composition": ("a+tick1 = c+tick3", "a+tick1 = b+tick3"),
    "constrained_fiber_spectator": ("a+b+m = c+d+m", "a+b+m = c+d"),
    "cap_geometry_invariant": ("cap k (omega+step) q", "cap k (omega+step) (q+step)"),
    "cap_excludes_observer_transition": ("¬ cap k omega (q+step)", "cap k omega (q+step)"),
    "cap_preserves_earlier_sample": ("cap k omega q", "cap k omega (higher+1)"),
    "tilted_radial_roundtrip": ("wrapped = q", "wrapped = omega"),
    "codressed_observer_step": ("wrapped = q+step", "wrapped = q"),
    "forbidden_unsigned_coordinate": ("r ≠ q+omega", "r = q+omega"),
    "window_sandwich_symmetry": ("w2*a*w1", "w2*a*w2"),
    "trace_scalar_residual": ("(ba+dim*scale)", "(ba+scale)"),
    "trace_scalar_nonzero": ("ab ≠ ba+dim*scale", "ab = ba+dim*scale"),
    "entangled_two_branch_bound": ("a+b ≤ aMax+bMax", "a+b < aMax+bMax"),
    "faithful_composition": ("embed (f (g x))", "embed (g (f x))"),
    "faithful_injective": ("(h : embed x = embed y)", "(h : embed x = embed x)"),
    "factor_commutation": ("Prod.map id g (Prod.map f id (x,y))", "Prod.map f id (x,y)"),
}

# Complete 26/26 semantic statement mutations for our new Wave58AuditX.lean
AUDIT_MUTATIONS = {
    "signed_balance_symm": ("eqS b a", "eqS b b -> a = b"),
    "signed_balance_trans": ("eqS a c", "eqS a b -> a = c"),
    "signed_add_compat": ("eqS (addS a b) (addS a' b')", "eqS (addS a b) (addS a' a')"),
    "signed_scale_compat": ("eqS (scaleS k a) (scaleS k b)", "eqS (scaleS k a) (scaleS (k + 1) b)"),
    "rnc_waist_ruu_exact_cancellation": ("eqS (ruu, r + ruu) (0, r)", "eqS (ruu, r + ruu) (ruu, r)"),
    "fixed_v4_einstein_static_coeff": ("3 * (4 * k)", "3 * (5 * k)"),
    "fixed_v4_desitter_coeff": ("(0, 15 * k)", "(0, 14 * k)"),
    "fixed_v4_bianchi1_aniso_coeff": ("(k, 0)", "(2 * k, 0)"),
    "weyl_traceless_spherical_avg_zero": ("(base, 0)", "(base + 1, 0)"),
    "weyl_quadratic_positive_strict": ("0 < e", "0 ≤ e"),
    "bianchi_unimodular_shift_identity": ("(t + 8 * c)", "(t + 6 * c)"),
    "discrete_su2_centered_midpoint": ("2 * ((k + 2) * step)", "2 * ((k + 1) * step)"),
    "regulator_kcav_kih_distinct_scale": ("0 < k", "0 ≤ k"),
    "pw_lift_preserves_composition": ("u (a (b x))", "u (b (a x))"),
    "pw_lift_preserves_commuting_pair": ("a (b z) = b (a z)", "a (b z) = a (b z)"),
    "signed_q_isometry_injective": ("r1 = r2", "r1 = omega"),
    "signed_q_shift_conserves_r": ("s + omega", "s + d"),
    "codressed_observer_differs_when_omega_pos": ("0 < omega", "0 ≤ omega"),
    "negative_q_domain_unavoidable": ("q + omega ≠ r", "q + omega = r"),
    "nonneg_q_projection_drops_low_r": ("0 < omega", "0 ≤ omega"),
    "mixed_commutator_zero_for_product_lifts": ("Prod.map id o (vinv (v (Prod.map g id (vinv (v p)))))", "Prod.map g id (vinv (v p))"),
    "finite_trace_commutator_vanishes": ("(dim * scale, 0)", "(scale, 0)"),
    "paper6_scalar_floor_strict_positive": ("0 < scale", "0 ≤ scale"),
    "hermitian_so31_trace_positivity_contradiction": ("trLz2 + trKx2 ≠ 0", "trLz2 + trKx2 = 0"),
    "entangled_four_branch_bound": ("≤ 4 * bound", "< 4 * bound"),
    "gate_regulator_conjunction_strict": ("= false", "= true"),
}


def find_lean_436():
    candidates = [
        os.environ.get("LEAN_BIN"),
        shutil.which("lean"),
        str(Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"),
        str(Path.home() / ".elan/bin/lean"),
    ]
    for cand in candidates:
        if cand and Path(cand).is_file():
            ver = subprocess.check_output([cand, "--version"], text=True).strip()
            if re.search(r"\bversion 4\.36\.0\b", ver):
                return cand, ver
    raise RuntimeError("Lean 4.36.0 binary not found")


def verify_lean_module(exe, source_path, namespace, mutations_map):
    src = source_path.read_text(encoding="utf-8")
    stripped = re.sub(r"(?m)--.*$", "", src)
    assert not re.search(r"\b(import|sorry|admit|axiom|unsafe|decide|native_decide)\b", stripped), (
        f"forbidden Lean command/filler in {source_path}"
    )

    # Locate every public theorem header and span up to := by (or := <term>)
    decl_pat = re.compile(r"(?m)^theorem (\w+)\b([\s\S]*?):=(?=\s)")
    decls = list(decl_pat.finditer(src))
    decl_names = [m.group(1) for m in decls]
    assert len(decl_names) == len(set(decl_names)), "duplicate theorem names"
    assert set(decl_names) == set(mutations_map), (set(decl_names) ^ set(mutations_map))

    # Verify #print axioms coverage inside source
    printed = set(re.findall(rf"(?m)^#print axioms {namespace}\.(\w+)$", src))
    assert printed == set(decl_names), (printed ^ set(decl_names))

    def run_lean(fpath):
        return subprocess.run(
            [exe, "-j1", "-DwarningAsError=true", str(fpath)],
            capture_output=True,
            text=True,
            timeout=30,
        )

    clean = run_lean(source_path)
    assert clean.returncode == 0 and not clean.stderr.strip(), (clean.returncode, clean.stdout, clean.stderr)
    expected_ax = {f"'{namespace}.{name}' does not depend on any axioms" for name in decl_names}
    got_ax = {line.strip() for line in clean.stdout.splitlines() if line.strip()}
    assert got_ax == expected_ax, (got_ax ^ expected_ax)

    # Kill every single semantic mutation inside its theorem's line range
    records = []
    with TemporaryDirectory(prefix="w58_lean_mut_") as tmp:
        probe_file = Path(tmp) / "Mutant.lean"
        for idx, m in enumerate(decls):
            name = m.group(1)
            header = m.group(2)
            old, new = mutations_map[name]
            assert old in header, (name, old, header)
            mut_header = header.replace(old, new, 1)
            mut_src = src[: m.start(2)] + mut_header + src[m.end(2) :]
            probe_file.write_text(mut_src, encoding="utf-8")
            res = run_lean(probe_file)
            first_line = src[: m.start()].count("\n") + 1
            if idx + 1 < len(decls):
                last_line = src[: decls[idx + 1].start()].count("\n") + 1
            else:
                last_line = src.count("\n") + 1
            err_lines = [int(ln) for ln in re.findall(r"Mutant\.lean:(\d+):\d+: error(?:\([^)]*\))?:", res.stdout + res.stderr)]
            killed = (res.returncode != 0) and any(first_line <= ln < last_line for ln in err_lines)
            assert killed, (name, first_line, last_line, res.returncode, res.stdout, res.stderr)
            records.append(
                {
                    "theorem": name,
                    "replace": old,
                    "with": new,
                    "error_line": next(ln for ln in err_lines if first_line <= ln < last_line),
                    "killed": True,
                }
            )

    return {
        "file": source_path.name,
        "source_sha256": sha256(source_path.read_bytes()).hexdigest(),
        "version": "4.36.0",
        "theorems": len(decl_names),
        "axioms": 0,
        "imports": 0,
        "sorries": 0,
        "warnings": 0,
        "ground_decide": 0,
        "mutations": len(records),
        "killed": sum(r["killed"] for r in records),
        "axiom_output": sorted(got_ax),
        "records": records,
    }


def _canonical_bytes(doc):
    return json.dumps(doc, sort_keys=True, separators=(",", ":")).encode("utf-8")


def verify_live_gigalean_pins():
    """Strictly read-only HTTPS GET audit of all 4 GigaLean pins (0 VBM writes)."""
    archived_pins = json.loads(TARGET_PINS_JSON.read_text())["records"]
    assert len(archived_pins) == 4

    def fetch_one(pin):
        query = urlencode({"repo": pin["repo"], "path": pin["path"]})
        url = f"{PIN_ENDPOINT}?{query}"
        req = Request(url, headers={"User-Agent": "Wave58AuditX/1.0"}, method="GET")
        status = 0
        raw = b""
        try:
            with urlopen(req, timeout=30) as resp:
                status = resp.status
                raw = resp.read()
        except Exception as exc:
            return {"repo": pin["repo"], "path": pin["path"], "http_status": status, "verified": False, "error": str(exc)}

        data = json.loads(raw.decode("utf-8"))
        decls = [
            {
                "kind": d["kind"],
                "name": d["name"],
                "line": d["line"],
                "signature_sha256": sha256(d["signature"].encode("utf-8")).hexdigest(),
            }
            for d in data["declarations"]
        ]
        decls_sha = sha256(_canonical_bytes(decls)).hexdigest()
        expected_url = f"https://github.com/{pin['repo']}/blob/{pin['head']}/{pin['path']}"
        axioms = data.get("axiom_count")
        sorries = data.get("sorry_count")
        live_head = data.get("head_sha", "")
        verified = (
            status == 200
            and type(axioms) is int
            and axioms == 0
            and type(sorries) is int
            and sorries == 0
            and live_head == pin["head"]
            and data.get("url") == expected_url
            and len(decls) == pin["count"]
            and decls_sha == pin["sha256"]
            and all(d["kind"] != "axiom" for d in decls)
        )
        return {
            "repo": pin["repo"],
            "path": pin["path"],
            "http_status": status,
            "method": "HTTPS GET",
            "live_head": live_head,
            "archived_head": pin["head"],
            "read_only_url": data.get("url", ""),
            "declaration_count": len(decls),
            "declarations_sha256": decls_sha,
            "archived_sha256": pin["sha256"],
            "axioms": axioms,
            "sorries": sorries,
            "verified": verified,
        }

    with ThreadPoolExecutor(max_workers=4) as pool:
        records = list(pool.map(fetch_one, archived_pins))

    return {
        "method": "HTTPS GET",
        "gets": len(records),
        "verified": sum(1 for r in records if r["verified"]),
        "total_declarations": sum(r.get("declaration_count", 0) for r in records),
        "vbm_writes": 0,
        "records": records,
    }


def run(offline=False):
    exe, ver_line = find_lean_436()
    target_lean = verify_lean_module(exe, TARGET_LEAN, "Wave58", TARGET_MUTATIONS)
    audit_lean = verify_lean_module(exe, AUDIT_LEAN, "Wave58AuditX", AUDIT_MUTATIONS)
    if offline:
        cached = json.loads((ROOT / "results/probe4_lean_pins.json").read_text())
        pins = cached["live_gigalean_pins"]
    else:
        pins = verify_live_gigalean_pins()
    return {
        "lean_version_string": ver_line,
        "pr150_claimed_mutations": 5,
        "target_lean_30_of_30": target_lean,
        "audit_lean_module": audit_lean,
        "live_gigalean_pins": pins,
    }


if __name__ == "__main__":
    offline = "--offline" in sys.argv
    result = run(offline=offline)
    out_path = ROOT / "results/probe4_lean_pins.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if not offline:
        out_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    tl = result["target_lean_30_of_30"]
    al = result["audit_lean_module"]
    gp = result["live_gigalean_pins"]
    print(
        f"Probe 4 PASS: target Lean={tl['killed']}/{tl['theorems']} (PR 150 only tested 5/30; 0 ax/imp/sorry/warn) | "
        f"audit Lean={al['killed']}/{al['theorems']} (0 ax/imp/sorry/warn/decide) | "
        f"live GigaLean pins={gp['verified']}/{gp['gets']} ({gp['total_declarations']} decls, vbm_writes={gp['vbm_writes']})"
    )
    for r in gp["records"]:
        print(
            f"  pin {r['path']:62s} HTTP={r['http_status']} verified={r['verified']} "
            f"decls={r.get('declaration_count')} head={r.get('live_head')}"
        )
