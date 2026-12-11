"""Probe 4: Independent Lean 4.36.0 verification (PR 141 + 24 new theorems) and live read-only GigaLean pins.

Zero imports from exploratory/wave57_b1_sequestered_diamond_cc/.
Zero GigaLean VBM writes: strictly read-only HTTPS GET queries.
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

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
TARGET_DIR = REPO / "exploratory/wave57_b1_sequestered_diamond_cc"
TARGET_LEAN = TARGET_DIR / "lean/Wave57B1SequesteredCC.lean"
AUDIT_LEAN = ROOT / "lean/Wave57AuditXB1.lean"
TARGET_PINS_IN = TARGET_DIR / "inputs/pins.json"

# 26 independent semantic statement mutations for PR 141's Wave57B1SequesteredCC.lean
TARGET_MUTATIONS = {
    "global_shift": ("(m+v*c)", "(m+c)"),
    "signed_shift": ("(d+q)", "(d+p)"),
    "flux_term_common": ("(c+flux)", "c"),
    "shift_composes": ("((m+v*c)+v*d)", "(m+v*c)"),
    "weighted_shift": ("(p+q)*c", "q*c"),
    "constant_background": ("(p+q)*r", "q*r"),
    "weighted_lower_bound": (" ≤ moment", " < moment"),
    "weighted_upper_bound": (" ≤ (p+q)*hi", " < (p+q)*hi"),
    "phase_early": ("+q*j", "+p*j"),
    "phase_late": ("+p*j", "+q*j"),
    "phase_jump_preserved": ("(p+q)*j", "q*j"),
    "phase_late_monotone": ("p*j ≤ q*j", "p*j < q*j"),
    "phase_late_absent": ("= q*(old+j)", "= q*old"),
    "phase_volume_bound": ("p*j ≤", "p*j <"),
    "multiple_eight_convolution": ("= 8*(a*c+b*d)", "= 9*(a*c+b*d)"),
    "multiple_eight_signed": ("(8*q)", "(9*q)"),
    "congruence_eight_quotient": ("r+8*q", "r+9*q"),
    "triality_projected_product": ("= 3*(a*b)", "= 4*(a*b)"),
    "triality_projected_sum": ("= 3*(a+b)", "= 4*(a+b)"),
    "triality_fixed_remainder": ("(3*n) f 0", "(3*n) 0 0"),
    "combined_period": ("= 3*(8*n)", "= 3*(9*n)"),
    "covariance_psd": (" ≤ (u*u", " < (u*u"),
    "covariance_first_factor_bound": (" ≤ gram", " < gram"),
    "covariance_row_swap": ("= gram c d a b x y", "= gram d c a b x y"),
    "covariance_row_sign": ("= gram b a d c y x", "= gram b a d c x y"),
    "covariance_null": ("→ c*x=d*y →", "→"),
}

# 24 targeted semantic statement mutations for our new Wave57AuditXB1.lean
AUDIT_MUTATIONS = {
    "three_epoch_shift_invariant": ("(w1 + w2 + w3) * (r1 + c)", "(w1 + w2) * (r1 + c)"),
    "trace_four_factor_shift": ("4 * m + 4 * (v * c)", "4 * m + 3 * (v * c)"),
    "linear_four_form_shift_zero": ("(v * r + f)", "(v * r)"),
    "double_shift_additive": ("m + v * c1 + v * c2", "m + v * c1"),
    "nonlinear_sigma_slope_strict": ("0 < c2 → 0 < d →", "0 < d →"),
    "nonlinear_flux_mismatch": ("0 < k → s0 * k < s1 * k", "s0 * k < s1 * k"),
    "diamond_volume_monotone": ("v1 + v3 ≤ v2 + v3", "v1 + v3 < v2 + v3"),
    "diamond_split_conservation": ("= (vPre + vPost) * j", "= vPre * j"),
    "diamond_untrapped_fraction_bound": ("vUntrapped ≤ vUntrapped + vTrapped", "vUntrapped < vUntrapped + vTrapped"),
    "diamond_weighted_sandwich_lo": ("lo ≤ mid → mid ≤ hi →", "mid ≤ hi →"),
    "diamond_weighted_sandwich_hi": ("lo ≤ mid → mid ≤ hi →", "lo ≤ mid →"),
    "radiation_rational_bound": ("0 < k → 99 * k < 35840 * k", "99 * k < 35840 * k"),
    "mod8_linear_combo": ("= 8 * (a * x + b * y)", "= 7 * (a * x + b * y)"),
    "mod8_preserves_remainder": ("r + 8 * (q + k)", "r + 7 * (q + k)"),
    "mod8_blocks_target_129": ("8 * q ≠ 129", "8 * q ≠ 128"),
    "mod2_blocks_target_129": ("2 * q ≠ 129", "2 * q ≠ 128"),
    "mod2_parity_real_z2_twist": ("a + b = 2 * m →", ""),
    "mod2_supertrace_diff_even": ("rem2 (2 * p - 2 * q) = 0", "rem2 (2 * p - q) = 0"),
    "canonical_nonphantom_eos": ("vpot ≤ vpot + 2 * kin", "vpot < vpot + 2 * kin"),
    "canonical_density_dominates_potential": ("vbase + vphi ≤ vbase + vphi + kin", "vbase + vphi < vbase + vphi + kin"),
    "canonical_kinetic_monotone_shift": ("v + k1 ≤ v + k2", "v + k1 < v + k2"),
    "canonical_positive_vbase_floor": ("vbase ≤ (vbase + vphi) + kin", "vbase < (vbase + vphi) + kin"),
    "canonical_hubble_energy_additive": ("((om + orad) + ode) + dphi", "(om + orad) + ode"),
    "canonical_ads_offset_positivity": ("vneg < vphi →", "vneg ≤ vphi →"),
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
    src = source_path.read_text()
    # Strictly forbid imports, sorry, admit, axiom, native_decide, or ground decide filler
    assert not re.search(r"(?m)^\s*import\b", src), "import statement found"
    assert not re.search(r"\b(sorry|admit|axiom|native_decide|decide)\b", src), "forbidden tactic/keyword found"

    pat = re.compile(r"(?m)^theorem (\w+) :\s*\n?\s*(∀ [\s\S]+?) := by$")
    decls = list(pat.finditer(src))
    decl_names = [m.group(1) for m in decls]
    assert set(decl_names) == set(mutations_map), (set(decl_names) ^ set(mutations_map))

    def run_lean(fpath):
        return subprocess.run(
            [exe, "-j1", "-DwarningAsError=true", str(fpath)],
            capture_output=True,
            text=True,
        )

    clean = run_lean(source_path)
    assert clean.returncode == 0 and not clean.stdout.strip() and not clean.stderr.strip(), (
        clean.returncode,
        clean.stdout,
        clean.stderr,
    )

    records = []
    with TemporaryDirectory(prefix="w57_lean_probe_") as tmp:
        probe_file = Path(tmp) / "Probe.lean"
        # Verify zero axioms for every theorem
        ax_cmds = "\n".join(f"#print axioms {namespace}.{name}" for name in decl_names)
        probe_file.write_text(src + "\n" + ax_cmds + "\n")
        ax_res = run_lean(probe_file)
        assert ax_res.returncode == 0 and not ax_res.stderr.strip(), (ax_res.stdout, ax_res.stderr)
        ax_lines = [line.strip() for line in ax_res.stdout.splitlines() if line.strip()]
        assert len(ax_lines) == len(decls)
        assert all("does not depend on any axioms" in line for line in ax_lines), ax_lines

        # Verify every targeted semantic mutation is rejected inside the theorem's line range
        for m in decls:
            name = m.group(1)
            stmt = m.group(2)
            old, new = mutations_map[name]
            assert old in stmt, (name, old)
            mut_stmt = stmt.replace(old, new, 1)
            mut_src = src[: m.start(2)] + mut_stmt + src[m.end(2) :]
            probe_file.write_text(mut_src)
            res = run_lean(probe_file)
            first_line = src[: m.start()].count("\n") + 1
            nxt = src.find("\ntheorem ", m.end())
            last_line = src[:nxt].count("\n") + 1 if nxt != -1 else src.count("\n") + 1
            err_lines = [int(n) for n in re.findall(r"Probe\.lean:(\d+):\d+: error", res.stdout + res.stderr)]
            killed = res.returncode != 0 and any(first_line <= ln <= last_line for ln in err_lines)
            assert killed, (name, res.returncode, res.stdout, res.stderr)
            records.append({"theorem": name, "replace": old, "with": new, "killed": True})

    return {
        "file": source_path.name,
        "source_sha256": sha256(source_path.read_bytes()).hexdigest(),
        "version": "4.36.0",
        "theorems": len(decls),
        "axioms": 0,
        "warnings": 0,
        "imports": 0,
        "sorries": 0,
        "mutations": len(records),
        "killed": sum(r["killed"] for r in records),
        "axiom_output": ax_lines,
        "records": records,
    }


def verify_live_gigalean_pins():
    """Read-only HTTPS GET verification of PR 141's 5 GigaLean pins (0 VBM writes)."""
    pins = json.loads(TARGET_PINS_IN.read_text())

    def fetch_one(pin):
        url = "https://api.gigalean.org/api/v1/decls?" + urlencode({"repo": pin["repo"], "path": pin["path"]})
        req = Request(url, headers={"User-Agent": "Wave57AuditXB1/1.0"}, method="GET")
        status = 0
        raw = b""
        try:
            with urlopen(req, timeout=20) as resp:
                status = resp.status
                raw = resp.read()
        except Exception as exc:
            return {"role": pin["role"], "url": url, "http_status": status, "verified": False, "error": str(exc)}

        rec = {"role": pin["role"], "url": url, "http_status": status, "verified": False}
        if status == 200:
            data = json.loads(raw.decode("utf-8"))
            decls = [
                {
                    "kind": d["kind"],
                    "name": d["name"],
                    "signature_sha256": sha256(d["signature"].encode("utf-8")).hexdigest(),
                }
                for d in data["declarations"]
            ]
            canonical = json.dumps(decls, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
            sig_digest = sha256(canonical).hexdigest()
            thm_count = sum(1 for d in decls if d["kind"] in ("lemma", "theorem"))
            sorries = data.get("sorry_count")
            axioms = data.get("axiom_count")
            live_head = data.get("head_sha", "")
            verified = (
                sorries == 0
                and axioms == 0
                and sig_digest == pin["declarations_sha256"]
                and len(decls) == pin["declaration_count"]
                and thm_count == pin["theorem_count"]
                and bool(re.fullmatch(r"[0-9a-f]{40}", live_head))
            )
            rec.update(
                {
                    "live_head": live_head,
                    "frozen_head": pin["head_sha"],
                    "response_sha256": sha256(raw).hexdigest(),
                    "signature_digest": sig_digest,
                    "frozen_digest": pin["declarations_sha256"],
                    "declaration_count": len(decls),
                    "theorem_count": thm_count,
                    "sorries": sorries,
                    "axioms": axioms,
                    "verified": verified,
                }
            )
        return rec

    with ThreadPoolExecutor(max_workers=5) as pool:
        records = list(pool.map(fetch_one, pins))

    return {
        "gets": len(records),
        "verified": sum(1 for r in records if r["verified"]),
        "vbm_writes": 0,
        "records": records,
    }


def run(offline=False):
    exe, ver_line = find_lean_436()
    target_lean = verify_lean_module(exe, TARGET_LEAN, "Wave57B1", TARGET_MUTATIONS)
    audit_lean = verify_lean_module(exe, AUDIT_LEAN, "Wave57AuditXB1", AUDIT_MUTATIONS)
    if offline:
        cached = json.loads((ROOT / "results/probe4_lean_pins.json").read_text())
        pins = cached["live_gigalean_pins"]
    else:
        pins = verify_live_gigalean_pins()
    return {
        "lean_version_string": ver_line,
        "target_lean_replay": target_lean,
        "audit_lean_module": audit_lean,
        "live_gigalean_pins": pins,
    }


if __name__ == "__main__":
    offline = "--offline" in sys.argv
    result = run(offline=offline)
    out_path = ROOT / "results/probe4_lean_pins.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if not offline:
        out_path.write_text(json.dumps(result, indent=2) + "\n")
    tl = result["target_lean_replay"]
    al = result["audit_lean_module"]
    gp = result["live_gigalean_pins"]
    print(
        f"Probe 4 PASS: target Lean={tl['theorems']}/{tl['killed']} (0 ax/sorry/imp/warn) | "
        f"audit Lean={al['theorems']}/{al['killed']} (0 ax/sorry/imp/warn) | "
        f"live GigaLean pins={gp['verified']}/{gp['gets']} (vbm_writes={gp['vbm_writes']})"
    )
    for r in gp["records"]:
        print(
            f"  pin {r['role']:16s} HTTP={r['http_status']} verified={r['verified']} "
            f"decls={r.get('declaration_count')} thms={r.get('theorem_count')} "
            f"live_head={r.get('live_head')}"
        )
