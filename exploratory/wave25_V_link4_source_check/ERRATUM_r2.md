# Erratum: round-1 P5 channel reading

Status: corrected in round 2. This file points to the correction. The round-1 rows are left as they were.

Round-1 row P5 (builder #74; `report.md` line 15; `checks_input.json` line 94) read the 1.1 × 10^34 yr lifetime sensitivity at 400 kt·yr as p → K⁺ν with no CL. That reading was wrong. In arXiv:2002.03005v2:

- §6.1.3, lines 14429–14431: 1.1 × 10^34 yr at 400 kt·yr is the n → e⁻K⁺ sentence.
- §6.1.3, lines 14444–14449: 8.7 × 10^33 to 1.1 × 10^34 yr at 400 kt·yr is the p → e⁺π⁰ range, with no CL.
- §6.1.2, lines 14399–14405: the p → K⁺ν limit is 1.3 × 10^34 yr at 90% CL (40 kt over ten years, 400 kt·yr).

The full locators and the correction are in `exploratory/wave25_V_link4_source_check_r2/report_r2.md`, section "Correction to round 1".
