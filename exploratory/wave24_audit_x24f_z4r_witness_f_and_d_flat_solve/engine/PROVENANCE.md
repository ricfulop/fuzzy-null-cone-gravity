# Engine provenance

The files in this folder are byte-identical copies of the Audit X24B engine at commit
`52a50bacafa5a1bae514d8255b01a3b78533d9c1`, folder
`exploratory/wave24_audit_x24b_heterotic_z4r_nonaligned_search/`. They were copied with
`git show 52a50ba:<path>`. No code of Track 24F is used anywhere in this audit.

| File | Source path at 52a50ba | sha256 |
|---|---|---|
| audit_core.py | audit_core.py | 2ca46aea50951c22b3d53975e98f030344e7e89ea3ab8d2227d541e2d0c0ece3 |
| fi_sign.py | fi_sign.py | 5ff87635cd23136fde7b0207a36b1e8a8a5f50406075bc0b2b4cbd9db7f554e5 |
| labels.py | labels.py | 5d08ddb78573d2319064905f9b63b6675f4c0d30f6341973adec635283cafa39 |
| model_input.py | model_input.py | b402c6d40b02b5884efc4e6dfd46ab469f853d2f54ff8f76255f3b1a89b6c260 |
| probe_masses.py | probe_masses.py | 713d75585264bd0b43cac38f36a0fefdb43d4294050ac899458ae244a63e633f |
| probe_phases.py | probe_phases.py | f0775e6678edc6afbdbcdb434cbb19abaaafc576a95bab76db1bdc4945056839 |
| probe_vacuum.py | probe_vacuum.py | 25f3723571a74e7fd00fc8a82872c780aae0ea46c6d7b6c2c89068db5011fc30 |
| spec_engine.py | spec_engine.py | cd9f61d0ed86d3ebfa79fdc235f7e6f9a27ccfc7341c01b7b79596ead4b3c197 |
| data/table_e2.tsv | data/table_e2.tsv | acdc0b55a149131619d262156459823a7d6233fbce23c829f629bdc546960ec0 |
| data/witness_24b.json | data/witness_24b.json | 3f332747ba99e1e86e494a8ad5ae8c644c979ce673e2ed854e73c21dbd480e6b |

`test_audit.py::test_engine_provenance` re-hashes every file against this table.
