"""Fetch the two arXiv e-prints used by this audit into a fresh directory and verify sha256.

The downloads are untrusted data: nothing inside them is executed; the archive is unpacked
with tarfile's 'data' filter, and only text is read afterwards. Run with `python3 -I`.
Usage: python3 -I fetch_sources.py DEST_DIR
"""

import hashlib
from pathlib import Path
import sys
import tarfile
import urllib.request

SOURCES = [
    {"id": "2106.11964v2", "url": "https://arxiv.org/e-print/2106.11964v2",
     "sha256": "6c1738f1e666da6d6542620bfea0c229e5232b6e6e94d43dd10a647b9066af38"},
    {"id": "1312.0014v2", "url": "https://arxiv.org/e-print/1312.0014v2",
     "sha256": "e77b03b3705d1fd66fec54c04b0f356dda6b339496e253799a998aa7e7a34806",
     "extract": "anc/nrcExample1_ord10.dat",
     "extract_sha256": "6f155698feafb1bc26e870b367abb65b8335597a0fd429fccc21e53934954cbd"},
]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def fetch(dest):
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=False)
    out = {}
    for s in SOURCES:
        target = dest / (s["id"] + ".tar.gz")
        req = urllib.request.Request(s["url"], headers={"User-Agent": "research-audit-client"})
        with urllib.request.urlopen(req, timeout=60) as resp:
            target.write_bytes(resp.read())
        if sha(target) != s["sha256"]:
            raise ValueError("sha256 mismatch for %s" % s["id"])
        if "extract" in s:
            unpack = dest / s["id"]
            unpack.mkdir()
            with tarfile.open(target) as tf:
                tf.extractall(unpack, members=[tf.getmember(s["extract"])], filter="data")
            got = unpack / s["extract"]
            if sha(got) != s["extract_sha256"]:
                raise ValueError("sha256 mismatch for extracted %s" % s["extract"])
            out[s["id"]] = str(got)
    return out


if __name__ == "__main__":
    print(fetch(sys.argv[1]))
