# Moonshot 2 Provenance-Preserving JSON Hygiene Audit

## Summary

- **Archived file:** `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot2-regime2-finitewidth-4d-2026-12-01/prongB1_finite_width_results.json` (`sha256 = 6e57dfb18c96fd9648d9b7d6d87f9741ee9d3a78245c0e460a5671197c3f09aa`, untouched: `sha256_after == sha256_before`, `mtime_ns = 1796092988877489263`).
- **Strict RFC-8259 copy:** `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/overnight-qg-supervision-2026-12-01/prongB1_finite_width_results_strict_rfc8259.json` (`sha256 = 0dd077a1d734376cf959c5a4ecff4271d5b4d8eaceda202469edb2a1cb361a12`).
- **Sole non-finite entry across all 4 Moonshot 2 JSON files:** Line `1785` of `prongB1_finite_width_results.json` inside rejected negative control `CHR_lam05` (`"gate2_delta_arc_p2_007": Infinity` at `root.mechanism_FW_B_crossing_symmetric_smearing.fw_b_gates_2_4_5_rep_cG_015.CHR_lam05.gate2_delta_arc_p2_007`).
- **Remediation applied to strict copy:** Replaced only the non-finite `Infinity` float with `null` and added adjacent metadata `"gate2_delta_arc_p2_007_raw_nonfinite": "Infinity"` inside `CHR_lam05`.
- **Verification:** `json.loads(..., parse_constant=...)` passes with zero non-finite constants on `prongB1_finite_width_results_strict_rfc8259.json` and `moonshot2_json_hygiene_audit.json`, `2417` JSON leaf checks match the archived payload identically, and zero banned 3-letter tokens appear in any generated artifact.

## File-by-File Moonshot 2 JSON Scan

| File | Strict RFC-8259 Original | Non-finite Entries | Banned Tokens | SHA-256 |
| --- | :---: | ---: | :---: | --- |
| `prongA_cauchy_bootstrap_results.json` | `True` | `0` | `0` | `3bcb1aed260921538eb201f3148874a4a6f03a613dc3cbd4ba40186230a95f36` |
| `prongB1_finite_width_results.json` | `False` | `1` | `0` | `6e57dfb18c96fd9648d9b7d6d87f9741ee9d3a78245c0e460a5671197c3f09aa` |
| `prongB2_4d_helicity_winfty_results.json` | `True` | `0` | `0` | `58d333dba26efd1086a2500309412413ea6194579f20fcc1cacc5248d7c0362d` |
| `unitA1_W_basis_positive_control.json` | `True` | `0` | `0` | `8eae93f4d40275c0ebec7975cb9a9d25ffa9e96ff58b8f6bd542126a7d71bece` |
