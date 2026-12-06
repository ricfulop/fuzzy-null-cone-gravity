"""Live Kreuzer-Skarke database fetcher and strict parser (HTTPS direct).

Downloads reflexive 4D polytopes from TU Wien over HTTPS, records exact URL
and sha256 in sources.tsv, and parses raw text without executing code.
"""

from __future__ import annotations

import hashlib
import re
import urllib.request
from pathlib import Path
from typing import Any

KS_BASE_URL = "https://quark.itp.tuwien.ac.at/cgi-bin/cy/cydata.cgi"
HEADER_RE = re.compile(
    r"^(\d+)\s+(\d+)\s+M:(\d+)\s+(\d+)\s+N:(\d+)\s+(\d+)\s+H:(\d+),(\d+)\s+\[(-?\d+)\]"
)


def fetch_ks_slice(
    h21: int,
    limit: int,
    download_dir: Path,
    h11_min: int | None = None,
    timeout: int = 30,
) -> tuple[Path, str, str]:
    """Fetch raw KS query text for given h21 (= KS parameter h12) over HTTPS.

    Uses cached file if already downloaded; always returns (path, url, sha256).
    """
    download_dir.mkdir(parents=True, exist_ok=True)
    params = f"h12={h21}&L={limit}"
    fname = f"ks_h21_{h21}_L{limit}.txt"
    if h11_min is not None:
        fname = f"ks_h21_{h21}_h11min{h11_min}_L{limit}.txt"
    url = f"{KS_BASE_URL}?{params}"
    out_path = download_dir / fname

    if not out_path.exists():
        req = urllib.request.Request(
            url,
            headers={"User-Agent": "Wave25-B2-KS-PFV-Research/1.0"},
        )
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            raw = resp.read()
        out_path.write_bytes(raw)

    raw_bytes = out_path.read_bytes()
    digest = hashlib.sha256(raw_bytes).hexdigest()
    return out_path, url, digest


def parse_ks_text(text: str) -> list[dict[str, Any]]:
    """Parse TU Wien KS CGI output into structured polytope vertex records.

    In KS output for a header `rows cols M:mp mv N:np nv H:h11,h12 [chi]`,
    the printed `rows x cols` integer matrix gives the vertex coordinates of
    the M-lattice polytope Delta (with mp points, mv vertices; its mirror CY
    hypersurface X_tilde has h^{1,1}(X_tilde) = h12 = h^{2,1}(X)).
    When rows == 4, columns are the 4D vertices; when cols == 4, rows are.
    """
    lines = text.splitlines()
    records: list[dict[str, Any]] = []
    i = 0
    n = len(lines)
    while i < n:
        ln = lines[i].strip()
        m = HEADER_RE.match(ln)
        if not m:
            i += 1
            continue
        rows = int(m.group(1))
        cols = int(m.group(2))
        m_pts = int(m.group(3))
        m_verts = int(m.group(4))
        n_pts = int(m.group(5))
        n_verts = int(m.group(6))
        h11 = int(m.group(7))
        h21 = int(m.group(8))
        chi = int(m.group(9))

        mat: list[list[int]] = []
        for k in range(1, rows + 1):
            if i + k >= n:
                break
            row_vals = [int(tok) for tok in lines[i + k].strip().split()]
            if len(row_vals) != cols:
                break
            mat.append(row_vals)
        i += rows + 1
        if len(mat) != rows:
            continue

        if rows == 4:
            verts_M = [tuple(mat[r][c] for r in range(4)) for c in range(cols)]
        elif cols == 4:
            verts_M = [tuple(mat[r][c] for c in range(4)) for r in range(rows)]
        else:
            continue

        canonical_key = hashlib.sha256(
            repr(sorted(verts_M)).encode("utf-8")
        ).hexdigest()[:12]

        records.append(
            {
                "ks_id": f"ks_h{h11}_{h21}_{canonical_key}",
                "h11_reported": h11,
                "h21_reported": h21,
                "chi_reported": chi,
                "M_pts_reported": m_pts,
                "M_verts_reported": m_verts,
                "N_pts_reported": n_pts,
                "N_verts_reported": n_verts,
                "vertices_M": verts_M,
            }
        )
    return records
