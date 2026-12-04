# Provenance

The audit branch starts at 35f67a9beda43ede9f3e26620517ffbb4a975e1b. The target 785bef6b5a4b20c64f9773b7b5ee844b41353261 was read through Git and replayed from a path-restricted archive. Neither history contains c3c4dca, a0a5f68 or 417c8be. The original target diff contains 47 paths, all within the target's exploratory folder.

The independent spectrum builder reads no earlier wave Python. Its formula sources are Paper II lines 65–88, 168–177 and 186–191 and the verification implementation around lines 102–165, both at the base commit. The independent Wigner implementation is the public SymPy API. The probe-lift extension is defined explicitly in the audit and is new to this branch.

| Local file | Pinned Git source | SHA-256 |
|---|---|---|
| inputs/events_7ae8031.json | 7ae8031:exploratory/wave16_track16e_kerr_wall_response/echo_template.json | d0c157a7792198c396bb3cea40b6a88bf7b0060c05975bb5816a9f54a2c3bf4f |
| inputs/grid_069_7ae8031.json | 7ae8031:exploratory/wave16_track16e_kerr_wall_response/data/bh_grid_a0p69.json | c3701e11fecb063577b269ff3c365b171d882b476abd0216857da6ab75f66ad8 |
| inputs/grid_079_7ae8031.json | 7ae8031:exploratory/wave16_track16e_kerr_wall_response/data/bh_grid_a0p79.json | 545b426d3fa4d485356d1b39cb3de073d852e3e202b81273a71e6dff6cdf6d21 |
| inputs/principle_582dc8e.json | 582dc8e:exploratory/wave17_track17e_wall_principle/principle_results.json | 4a59dcca8132ecaae3c3b0a052ff7baca7033a1a99e8de7070456e3b6bec3a29 |
| inputs/bank_37eb226.json | 37eb226:exploratory/wave17_track17e_wall_principle/wall_principle_handoff.json | 2443ada822132b108a3803e7ab4d14d82b50769725b62737cc7f9589a958cc44 |

The pre-registration comes from 7ad0669:exploratory/wave17_audit_x17e_wall_principle/wave18_handoff.md. The frozen audit brief SHA-256 is 85dbfef92a0a41227f55757ac86ad96f6fc485cbf2ce8385e862c62e5910eac4. The Kerr event constants, adopted to reproduce the target's conventions, are the nominal solar mass length 1476.625 m and Planck length 1.616255 × 10⁻³⁵ m.

To repeat the track replay from the audit folder, use a new disposable subfolder and the thread environment in the audit report.

```sh
mkdir .replay
track=exploratory/wave18_track18e_paper2_sigma_p_kerr_bridge
git archive 785bef6b5a4b20c64f9773b7b5ee844b41353261 -- "$track" | tar -xf - -C .replay
python3 -B -c 'from reproduce import wait_for_load; wait_for_load()'
(cd ".replay/$track" && python3 -B -m pytest -p no:cacheprovider -W error -v test_track18e.py)
(cd ".replay/$track" && python3 -B reproduce.py)
python3 -B check_track_mutations.py ".replay/$track"
```

For context, the separated horizon frequency and temperature follow from the primary [Kerr horizon response analysis, pp. 1–2 and 13](https://www.alphaxiv.org/pdf/2611.05054v1). The timelike horizon generator and redshift factor follow from projection of the mode momentum on the emitter four-velocity, as in the [Kerr redshift calculation, pp. 2 and 4](https://www.alphaxiv.org/pdf/2509.08441v1). These formula checks do not use either paper's numerical results.
