# Durable navigation correction for the accepted m1 phase archive

The scientific and repository archive checkpoint remains `6079bb629aa3d2082c283068921b4e12e2a5ba78`. The durable artifact `artifacts/paper2-oblate-m1-phase-pair-pass-2026-11-28/README.md` adapts only its first-attempt link from `../m1-phase-pair-first-attempt/README.md` to `../paper2-oblate-m1-phase-pair-split-failure-2026-11-28/README.md`, which exists in the artifacts directory. The repository README retains its valid repository-relative link.

The durable README is therefore not byte-identical to the repository README. Its manifest records this one-link adaptation and its own payload digest. The other 19 payload files, including all nine original runtime files, seven executed source copies, raw log and derived timing/status records, remain byte-identical. No scientific result, source, gate, run or scope changed.

Repository README SHA-256: `3c4b5c525c5bd8190ba0236c0d2890462cb5fd79edb5a8a34f2b74eb74194e15`. Durable README SHA-256: `4eaee16daffa8e35b8b93d4d2bbd5adcc03de46561fe100361414378bb762d0c`. The durable manifest's `durable_readme_link_adaptation` object records the exact replacement and owning repository checkpoint. Complete durable payload coverage remains 20 files plus the manifest.
