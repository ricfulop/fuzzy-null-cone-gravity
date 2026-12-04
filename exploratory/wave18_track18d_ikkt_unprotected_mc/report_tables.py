"""Print the Markdown tables quoted in report.md, from results/results.json and the handoff file."""
from __future__ import annotations

import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def f(v, e=None, d=3):
    if e is None:
        return f'{v:.{d}f}'
    return f'{v:.{d}f} ± {e:.{d}f}'


def main():
    with open(os.path.join(HERE, 'results', 'results.json')) as fh:
        R = json.load(fh)
    with open(os.path.join(HERE, 'track18d_handoff.json')) as fh:
        H = json.load(fh)
    om = list(R['omegas'])
    print('### Gate (D11)\n')
    print('| Ω | X17D target | A | B | A+B combined | z | verdict | z_A | z_B | z literal A / B |')
    print('| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |')
    for k in om:
        e = R['omegas'][k]
        g = e['gate']
        a = e['samplers']['A']['estimates']['Trphi2_sym']
        b = e['samplers']['B']['estimates']['Trphi2_sym']
        print(f"| {k} | {g['target']:.6f} | {f(a['value'], a['error'])} | {f(b['value'], b['error'])} | "
              f"{f(g['combined'], g['error'])} | {g['z']:+.2f} | **{g['verdict']}** | {g['z_A']:+.2f} | {g['z_B']:+.2f} | "
              f"{g['z_lit_A']:+.2f} / {g['z_lit_B']:+.2f} |")
    print('\n### Unprotected traces (symmetrized; per matrix)\n')
    print('| Ω | observable | A | B | z_AB | combined | rel. err. | one-loop (3) sector | 2611.03807 Fig. 8 |')
    print('| --- | --- | --- | --- | --- | --- | --- | --- | --- |')
    for k in om:
        e = R['omegas'][k]
        for obs, name, ol in (('TrX3sq_sym', '⟨Tr X3²⟩', 'TrXi_avg'), ('TrX10sq_sym', '⟨Tr X10²⟩', 'TrXp_avg')):
            a = e['samplers']['A']['estimates'][obs]
            b = e['samplers']['B']['estimates'][obs]
            c = e['combined'][obs]
            one = R['oneloop'].get(k, {}).get(ol, {}).get('total')
            lit = e['lit_2611'].get('TrX3sq' if obs == 'TrX3sq_sym' else 'TrX10sq')
            lits = '—' if not lit else (f"{lit['value']:.3f} ± {lit['value'] * lit['rel_unc']:.3f}"
                                         f"{' (interp.)' if lit['interpolated'] else ''}, z = {lit['z_vs_combined']:+.2f}")
            print(f"| {k} | {name} | {f(a['value'], a['error'])} | {f(b['value'], b['error'])} | {c['z_AB']:+.2f} | "
                  f"{f(c['value'], c['error'])} | {100 * c['error'] / abs(c['value']):.2f}% | "
                  f"{'—' if one is None else f(one)} | {lits} |")
    print('\n### Per-sampler relative errors, cost and autocorrelation\n')
    print('| Ω | sampler | chains | measurements | τ_int max | block | rel. err. X3 | rel. err. X10 | core-h |')
    print('| --- | --- | --- | --- | --- | --- | --- | --- | --- |')
    for k in om:
        for s in ('A', 'B'):
            p = R['omegas'][k]['samplers'][s]
            print(f"| {k} | {s} | {p['n_chains']} | {p['n_meas']} | {p['tau_max']:.1f} | {p['block']}"
                  f"{' (capped; D35)' if p['block_capped'] else ''} | {100 * p['rel_err_TrX3sq']:.2f}% | "
                  f"{100 * p['rel_err_TrX10sq']:.2f}% | {p['cpu_s'] / 3600:.2f} |")
    print('\n### Phase and Ward identities\n')
    print('| Ω | ⟨cos θ⟩ A | ⟨cos θ⟩ B | frac cos θ < 0 (A / B) | ⟨sin θ⟩ A | W1 z (A / B) | W2 z (A / B) | ⟨Tr X3X10 cos⟩ z (A / B) |')
    print('| --- | --- | --- | --- | --- | --- | --- | --- |')
    for k in om:
        e = R['omegas'][k]
        sa, sb = e['samplers']['A'], e['samplers']['B']
        w = e['ward_z']
        print(f"| {k} | {f(sa['estimates']['cos_theta']['value'], sa['estimates']['cos_theta']['error'], 4)} | "
              f"{f(sb['estimates']['cos_theta']['value'], sb['estimates']['cos_theta']['error'], 4)} | "
              f"{sa['frac_cos_below_0']:.4f} / {sb['frac_cos_below_0']:.4f} | "
              f"{f(sa['estimates']['sin_theta']['value'], sa['estimates']['sin_theta']['error'], 4)} | "
              f"{w['W1_SB_plus_3Om2_128_Trphi2']['A']:+.2f} / {w['W1_SB_plus_3Om2_128_Trphi2']['B']:+.2f} | "
              f"{w['W2_virial_plus_tm']['A']:+.2f} / {w['W2_virial_plus_tm']['B']:+.2f} | "
              f"{w['TrX3X10_cos']['A']:+.2f} / {w['TrX3X10_cos']['B']:+.2f} |")
    print('\n### Basin occupation (phase-reweighted) against X17D weights\n')
    print('| Ω | sector | X17D z_R/Z | A | B |')
    print('| --- | --- | --- | --- | --- |')
    for k in om:
        e = R['omegas'][k]
        for sec in ('(3)', '(1,2)', '(1,1,1)'):
            oa = e['samplers']['A']['basin_occupation'].get(sec, {}).get('frac_reweighted', 0.0)
            ob = e['samplers']['B']['basin_occupation'].get(sec, {}).get('frac_reweighted', 0.0)
            print(f"| {k} | {sec} | {e['x17d_sector_weights'][sec]:.4g} | {oa:.3f} | {ob:.3f} |")
    print('\n### Sector-start chains at Ω = 8 (no thermalization discarded)\n')
    print('| sampler | start | steps | first measurement in (3) | basin switches | segment estimates (post hoc, D33/D38) |')
    print('| --- | --- | --- | --- | --- | --- |')
    for d in R['sector_start_chains']:
        segs = '; '.join(f"{L}: Tr φ² = {f(v['Trphi2_sym']['value'], v['Trphi2_sym']['error'])} (n = {v['n_meas']})"
                         for L, v in d['segment_estimates'].items())
        print(f"| {d['sampler']} | {d['start']} | {d['n_meas']} | {d['first_measurement_in_(3)']} | {d['n_label_switches']} | {segs} |")
    print('\n### SU(2) validation (D24)\n')
    print('| sampler, Ω | MC ⟨Tr φ²⟩ | exact | z | W1 z | W2 z |')
    print('| --- | --- | --- | --- | --- | --- |')
    for key, x in R['validation_su2']['samplers'].items():
        print(f"| {key.replace('_', ', ')} | {f(x['Trphi2'], x['error'])} | {x['target']:.5f} | {x['z']:+.2f} | {x['W1_z']:+.2f} | {x['W2_z']:+.2f} |")
    led = R['cpu_ledger']
    print('\n### CPU ledger (core-hours)\n')
    print('| pilots | SU(2) validation | production | sector-start | total |')
    print('| --- | --- | --- | --- | --- |')
    print(f"| {led['pilots'] / 3600:.2f} | {led['validation_su2'] / 3600:.2f} | {led['production'] / 3600:.2f} | "
          f"{led['sector_start'] / 3600:.2f} | {led['total_core_h']:.2f} |")
    print(f"\nRecommendation (D29 rule): **{H['recommendation']}**")


if __name__ == '__main__':
    main()
