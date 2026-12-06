# Wave 24 audit X24A

Start with [the report](report.md) or [the K3a pre-flight amendment](k3a_preflight.md). [Findings](findings.tsv) are in the original 24A ID order with additional audit rows. [The structured handoff](wave24_handoff.json) contains recorded and audit grade-driven outcomes.

The independent engines use Python 3, numpy and scipy, plus pandas for the pinned MMNS record reader. Keep external data in a private temporary directory and verify the hashes in [sources.tsv](sources.tsv). To obtain the project inputs, materialize the referenced Git blobs into that temporary directory. The DKMMR and MMNS downloads are read in isolation by the commands below.

```sh
python3 local_job.py python3 -I geometry.py /path/to/dkmmr.tar.gz > geometry.json
python3 local_job.py python3 -I heterotic.py /path/to/candidates_frozen.json > heterotic.json
python3 local_job.py python3 -I mmns.py /path/to/mmns_data.p > aule.json
python3 local_job.py python3 lean_check.py > lean.json
python3 local_job.py python3 reproduce.py > wave24_handoff.json
python3 local_job.py python3 -m pytest -p no:cacheprovider -W error -v
```

Replay the archived implementation only from a read-only commit pin and an isolated copy. The replay checks and the independent engines answer different questions. The archive commands run from the isolated 24A folder. The audit's JSON outputs derive from the engines above. See [verification](verification.md) for replay outcomes and [decisions](decisions.tsv) for methodological scope.
