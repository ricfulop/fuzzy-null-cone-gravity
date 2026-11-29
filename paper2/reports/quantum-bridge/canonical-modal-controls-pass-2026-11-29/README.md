# Accepted exact canonical modal projection controls

Run `a7a9f20b-5cc8-4a5c-a78e-0e0978a16f80` passed the declared exact modal-projection gate from frozen source `99b3f6305bffa4eb6a67e4da7c33a1fbf30a0893`. It freshly constructed two physical directions and one parity-preserving nonorthogonal basis change. All 150 profiles are retained, including 56 exact zeros. The [acceptance record](archive-status.json) gives the scope and coverage; the earlier source/Gram run remains a separate accepted dependency.

| Case | Verified profiles | Exact zero profiles | Angular norm comparisons | Retained modal terms |
|---|---:|---:|---:|---:|
| pure_momentum_axis | 50 | 50 | 0 | 0 |
| monopole_mixed | 50 | 3 | 30 | 535 |
| monopole_mixed_sheared | 50 | 3 | 30 | 619 |

The [independent Fraction replay](independent-replay/neon-canonical-modal-run-a7a9f20b-review.md) found zero discrepancies over 3,414 Cartesian monomial union keys. It also reconstructed the saved harmonics from Rodrigues/Condon–Shortley definitions, checked 60 norm rows and 870 within-case orthogonality comparisons (435 for each nonzero case), all 100 Gram-congruence entries and 50 covector shear profiles. These comparison counts overlap between the two mixed cases. They are not counts of globally distinct harmonics or identities. The ten actively mixed profiles change, while the other forty remain identical.

For these inputs, components have maximum harmonic degree 5 and Cartesian degree 10. Divergence and radial-dot profiles have maximum harmonic degree 4 and Cartesian degree 11. These measured bands do not establish bounds for arbitrary inputs. The raw internal Fischer coefficient-growth flag remains unchecked; recorded coefficient-bit diagnostics do not certify an internal heap bound.

The [root audit](root-audit.json) authenticates all 14 watched source files against frozen Git, all 11 imported pins, seven derived runtime hashes and the 58-event ledger. The child took 3.494168 seconds and the supervisor 3.790829 seconds. Thirteen samples recorded a peak child-group RSS of 40,091,648 bytes. The child exited zero, cleanup was empty, and only the supervisor published the terminal pass. RSS was sampled, not enforced as a hard memory limit. The raw evidence-budget snapshot precedes the final aggregate write; independently measured final result/ledger/replay bytes total 379,979, below the 64 MiB evidence cap. All original bytes are preserved.

This acceptance covers exact modal controls on the two stated physical directions and their stated shear. Saved arithmetic replay starts from the recorded source vectors and Gram matrices; upstream geometry-to-catalog generation remains the frozen-source and authenticated-execution obligation. No York solve or radial integral ran. Physical g_York, g_total, kappa, Ec, gram_square_energy, u4, independent H6 and the four-graviton amplitude remain unavailable. No total field-error, convergence, finite-state, boundary-gluing or full gravitational-consistency claim follows.

The [raw-copy provenance](raw-copy-provenance.json) maps all nine runtime originals to byte-exact copies or deterministic gzip files. The fourteen executed source snapshots are stored under `sources/`. [The manifest](manifest.json) covers every payload, and the durable artifact mirror is identical. Root audit and copy records retain their pre-replay status text; archive-status.json records the final combined acceptance.

To replay saved arithmetic from this package directory without scientific imports:

```sh
uv run --isolated --no-project --python 3.13.7 python -I -B - <<'PYREPLAY'
from pathlib import Path
import gzip, shutil, subprocess, sys, tempfile
with tempfile.TemporaryDirectory(prefix="canonical-modal-replay-") as folder:
    target = Path(folder)
    for source in Path("runtime").iterdir():
        if source.suffix == ".gz":
            (target / source.stem).write_bytes(gzip.decompress(source.read_bytes()))
        else:
            shutil.copyfile(source, target / source.name)
    subprocess.run([sys.executable, "-I", "-B", "independent-replay/replay_audit.py",
                    "--runtime-dir", str(target), "--output", str(target / "audit.json")], check=True)
PYREPLAY
```

The original scientific invocation is frozen; its one-run authorization is consumed. Replaying saved JSON is not a new field calculation.
