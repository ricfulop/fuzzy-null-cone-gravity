"""Probe 3: Independent continuous Hahn Jacobi seed measure & read-only GigaLean pins."""

from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import urllib.parse
import urllib.request

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh_tridiagonal
from scipy.special import loggamma

from independent_sl2cq import PROFILES, SPINS, gn_link_coeff, taper_weights

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
TARGET_DIR = REPO / "exploratory/wave54_b2_sl2cq_decoupling_dynamical"
RESOLVENT_Z = (0.5j, 1.0j, 2.0j, 1.0 + 1.0j, -1.0 + 1.0j)
DEPTHS_ALL = (4, 8, 12, 16, 24, 32)


def exact_rational_moments(species, max_k=4):
    """Exact rational moments <e_0 | J^k | e_0> for the infinite GN seed Jacobi operator."""
    s = Fraction(2, 1) if species == "g" else Fraction(1, 2)
    # Moments up to order 4 only reach shell index 2 (3 shells).
    size = max_k + 1
    b = [s * s / ((s + n) * (s + n + 1)) for n in range(size)]
    # Store squared off-diagonal weights a_n^2 between n-1 and n; keep states weighted by prod a_r^2.
    a2 = []
    for n in range(1, size):
        j = s + n
        c_j = (j * j - s * s) * (j * j + 1) / (j * j * (4 * j * j - 1))
        a2.append((j * j - s * s) * c_j)

    # DP over non-normalized basis |v_n> = (prod_{r=1}^n a_r) |e_n> so J has purely rational entries:
    # J |v_n> = b_n |v_n> + |v_{n+1}> + a_n^2 |v_{n-1}>, and <e_0 | v_0> = 1.
    vec = [Fraction(0)] * size
    vec[0] = Fraction(1)
    moments = [vec[0]]
    for _ in range(max_k):
        nxt = [Fraction(0)] * size
        for n in range(size):
            if vec[n] == 0:
                continue
            nxt[n] += b[n] * vec[n]
            if n + 1 < size:
                nxt[n + 1] += vec[n]
            if n > 0:
                nxt[n - 1] += a2[n - 1] * vec[n]
        vec = nxt
        moments.append(vec[0])
    return moments


def continuous_hahn_density(species, lam):
    """Fourier pushforward density of the normalized radial seed wavefunction."""
    s = SPINS[species]
    a = s + 0.5
    b = 0.5
    log_num = 2.0 * (
        loggamma(a - 0.5j * (lam + 1.0)) + loggamma(b + 0.5j * (lam - 1.0))
    ).real
    log_den = (
        2.0 * loggamma(a + b - 1.0j).real
        + (loggamma(2.0 * a) + loggamma(2.0 * b) - loggamma(2.0 * (a + b))).real
        + math.log(4.0 * math.pi)
    )
    return math.exp(log_num - log_den)


def integrate_infinite_tan_transform(species, func):
    """Independent integration over (-inf, inf) via lam = L * tan(theta) on (-pi/2, pi/2)."""
    scale = 4.0

    def integrand_real(theta):
        c = math.cos(theta)
        lam = scale * math.tan(theta)
        jac = scale / (c * c)
        val = continuous_hahn_density(species, lam) * func(lam)
        return float(np.real(val)) * jac

    def integrand_imag(theta):
        c = math.cos(theta)
        lam = scale * math.tan(theta)
        jac = scale / (c * c)
        val = continuous_hahn_density(species, lam) * func(lam)
        return float(np.imag(val)) * jac

    eps = 1e-12
    # Avoid exact +-pi/2 where tan overflows; density decays exponentially ~ exp(-pi|lam|/2).
    limit = math.pi / 2.0 - 1e-3
    re_val, _ = quad(integrand_real, -limit, limit, epsabs=1e-13, epsrel=1e-13, limit=200)
    im_val, _ = quad(integrand_imag, -limit, limit, epsabs=1e-13, epsrel=1e-13, limit=200)
    return complex(re_val, im_val)


def finite_jacobi_resolvent(species, depth, profile):
    s = SPINS[species]
    j = s + np.arange(depth, dtype=np.float64)
    diag = (s * s) / (j * (j + 1.0))
    j_hi = j[1:]
    off = np.sqrt((j_hi * j_hi - s * s) * gn_link_coeff(j_hi, s)) * taper_weights(depth, profile)
    eigvals, eigvecs = eigh_tridiagonal(diag, off)
    weights = eigvecs[0] ** 2
    return [complex(np.dot(weights, 1.0 / (eigvals - z))) for z in RESOLVENT_Z]


def compute_jacobi_audit():
    target_sweep = json.loads((TARGET_DIR / "results" / "sweep.json").read_text())
    target_spec = {
        (r["particle"], r["depth"], r["profile"]): r["resolvent_error"]
        for r in target_sweep["spectral"]
    }

    species_summary = {}
    rows = []
    max_target_diff = 0.0

    for sp in ("g", "f"):
        exact_m = exact_rational_moments(sp, 4)
        cont_m = [integrate_infinite_tan_transform(sp, lambda e, k=k: e ** k).real for k in range(5)]
        moment_diffs = [abs(cm - float(em)) for cm, em in zip(cont_m, exact_m)]
        refs = [integrate_infinite_tan_transform(sp, lambda e, z=z: 1.0 / (e - z)) for z in RESOLVENT_Z]

        species_summary[sp] = {
            "exact_rational_moments": [str(m) for m in exact_m],
            "exact_float_moments": [float(m) for m in exact_m],
            "continuous_hahn_moments": cont_m,
            "moment_abs_errors": moment_diffs,
            "max_moment_abs_error": max(moment_diffs),
            "target_moment_error_reported": target_sweep["seed_measure_moment_error"][sp],
            "resolvent_targets": [[c.real, c.imag] for c in refs],
        }

        for depth in DEPTHS_ALL:
            for profile in PROFILES:
                vals = finite_jacobi_resolvent(sp, depth, profile)
                per_z = [float(abs(v - ref)) for v, ref in zip(vals, refs)]
                err = max(per_z)
                t_err = target_spec.get((sp, depth, profile))
                diff = abs(err - t_err) if t_err is not None else None
                if diff is not None:
                    max_target_diff = max(max_target_diff, diff)
                rows.append({
                    "particle": sp,
                    "depth": depth,
                    "profile": profile,
                    "resolvent_error": err,
                    "per_z_errors": per_z,
                    "target_resolvent_error": t_err,
                    "abs_diff_vs_target": diff,
                })

    return {
        "species": species_summary,
        "rows": rows,
        "max_abs_diff_vs_target_n4_to_n24": max_target_diff,
        "n32_summary": {
            f"{r['particle']}/{r['profile']}": r["resolvent_error"]
            for r in rows
            if r["depth"] == 32
        },
    }


def verify_gigalean_pins():
    """Read-only GET verification of PR #112's 3 GigaLean pins (0 VBM writes)."""
    pins_doc = json.loads((TARGET_DIR / "results" / "lean_reference_pins.json").read_text())
    assert pins_doc["service"] == "https://api.gigalean.org"
    assert pins_doc["vbm_writes"] == 0

    verified_rows = []
    all_match = True
    for pin in pins_doc["pins"]:
        qs = urllib.parse.urlencode({"repo": pin["repo"], "path": pin["path"]})
        url = f"https://api.gigalean.org/api/v1/decls?{qs}"
        req = urllib.request.Request(url, method="GET", headers={"User-Agent": "W55-Audit-ReadOnly/1.0"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            status = resp.status
            body = json.loads(resp.read().decode("utf-8"))

        live_sha = body.get("head_sha") or body.get("sha") or body.get("commit_sha") or body.get("git_sha")
        live_url = body.get("url")
        live_decls = body.get("declarations", [])
        decl_index = {d.get("name"): d for d in live_decls if isinstance(d, dict)}
        # Also match suffix if declarations are namespace-qualified
        decl_checks = []
        for expected in pin["declarations"]:
            ename = expected["name"]
            hit = decl_index.get(ename)
            if hit is None:
                for k, v in decl_index.items():
                    if k.endswith("." + ename):
                        hit = v
                        break
            found = hit is not None
            live_line = hit.get("line") if hit else None
            line_match = (live_line == expected["line"]) if found else False
            decl_checks.append({
                "expected_name": ename,
                "expected_line": expected["line"],
                "found": found,
                "live_name": hit.get("name") if hit else None,
                "live_line": live_line,
                "line_match": line_match,
            })

        sorry_count = int(body.get("sorry_count", -1))
        axiom_count = int(body.get("axiom_count", -1))
        canonical_decls = json.dumps(live_decls, sort_keys=True, separators=(",", ":")).encode()
        decls_sha256 = hashlib.sha256(canonical_decls).hexdigest()

        sha_match = (live_sha == pin["sha"])
        url_match = (live_url == pin["url"])
        zero_sorry_axiom = (sorry_count == 0 and axiom_count == 0)
        decls_found = all(c["found"] and c["line_match"] for c in decl_checks)
        pin_ok = (status == 200 and decls_found and zero_sorry_axiom and sha_match and url_match)
        if not pin_ok:
            all_match = False

        verified_rows.append({
            "repo": pin["repo"],
            "path": pin["path"],
            "http_status": status,
            "pinned_sha": pin["sha"],
            "live_sha": live_sha,
            "sha_match": sha_match,
            "url_match": url_match,
            "live_declaration_count": len(live_decls),
            "declarations_sha256": decls_sha256,
            "sorry_count": sorry_count,
            "axiom_count": axiom_count,
            "declaration_checks": decl_checks,
            "verified": pin_ok,
        })

    return {
        "service": "https://api.gigalean.org",
        "mode": "read_only_http_get",
        "vbm_writes_performed": 0,
        "pins_checked": len(verified_rows),
        "all_verified": all_match,
        "rows": verified_rows,
    }


def run_probe3(live_pins=True):
    jacobi = compute_jacobi_audit()
    out = {"jacobi_seed_measure": jacobi}
    if live_pins:
        out["gigalean_pins"] = verify_gigalean_pins()
    return out


if __name__ == "__main__":
    result = run_probe3(live_pins=True)
    res_dir = HERE / "results"
    res_dir.mkdir(exist_ok=True)
    (res_dir / "probe3_jacobi_and_pins.json").write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
    j = result["jacobi_seed_measure"]
    p = result["gigalean_pins"]
    print(
        f"Probe 3 complete | moment_err g={j['species']['g']['max_moment_abs_error']:.2e}, "
        f"f={j['species']['f']['max_moment_abs_error']:.2e} | "
        f"max_diff_vs_target(N=4..24)={j['max_abs_diff_vs_target_n4_to_n24']:.2e} | "
        f"N=32 sharp g={j['n32_summary']['g/sharp']:.5f}, f={j['n32_summary']['f/sharp']:.5f} | "
        f"pins={p['pins_checked']}/3 all_verified={p['all_verified']} vbm_writes={p['vbm_writes_performed']}"
    )
