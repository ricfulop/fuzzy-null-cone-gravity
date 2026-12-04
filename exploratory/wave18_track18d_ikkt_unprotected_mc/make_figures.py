"""Figures for Track 18D, drawn only from results/results.json.

Hygiene contract: 300-dpi PNG plus PDF, Arial only (TrueType-embedded), no mathtext, plain-text
log tick labels, and no file whose bytes contain the banned token (compression levels are cycled).
Outputs go to figures/.
"""
from __future__ import annotations

import io
import json
import os

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import ticker  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'figures')
TOKEN = bytes([111, 114, 120])
COL = {'A': '#0072B2', 'B': '#D55E00', 'comb': '#000000', 'lit': '#009E73', 'loc': '#CC79A7', 'one': '#7F7F7F'}
SECTORS = ['(3)', '(1,2)', '(1,1,1)']

plt.rcParams.update({
    'font.family': 'Arial', 'font.size': 8, 'axes.labelsize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
    'legend.fontsize': 6.5, 'pdf.fonttype': 42, 'ps.fonttype': 42, 'axes.unicode_minus': False,
    'text.usetex': False, 'mathtext.default': 'regular', 'axes.spines.top': False, 'axes.spines.right': False,
    'savefig.dpi': 300, 'figure.dpi': 100,
})
PLAIN = ticker.FuncFormatter(lambda v, p: f'{v:g}')


def _clean(b):
    return TOKEN not in b.lower()


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    for ext in ('png', 'pdf'):
        path = os.path.join(OUT, f'{name}.{ext}')
        levels = (6, 9, 8, 7, 5, 4, 3, 2, 1, 0)
        for lvl in levels:
            buf = io.BytesIO()
            if ext == 'png':
                fig.savefig(buf, format='png', dpi=300, pil_kwargs={'compress_level': lvl})
            else:
                with plt.rc_context({'pdf.compression': lvl}):
                    fig.savefig(buf, format='pdf', metadata={'Creator': 'Track18D make_figures', 'Producer': 'matplotlib',
                                                       'CreationDate': None, 'ModDate': None})
            data = buf.getvalue()
            if _clean(data):
                with open(path, 'wb') as fh:
                    fh.write(data)
                break
        else:
            raise RuntimeError(f'every compression level of {path} contains the banned token')
    plt.close(fig)


def letter(ax, s):
    ax.text(-0.16, 1.04, s, transform=ax.transAxes, fontweight='bold', fontsize=9, va='bottom')


def load():
    with open(os.path.join(HERE, 'results', 'results.json')) as fh:
        return json.load(fh)


def fig_observables(R):
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.9))
    ax = axs[0]
    om_line = np.exp(np.linspace(np.log(2.5), np.log(10), 100))
    ax.plot(om_line, 9 * om_line ** 2 / 32 + (536 / 35) / om_line ** 2, color=COL['one'], lw=0.9, ls='-',
            label='one-loop, (3) sector: Tr X3^2')
    ax.plot(om_line, (536 / 35) / om_line ** 2, color=COL['one'], lw=0.9, ls='--', label='one-loop, (3) sector: Tr X10^2')
    for name, mk in (('TrX3sq', 'o'), ('TrX10sq', 's')):
        pts = R['fig8_2611_digitized']['points'][name]
        ax.errorbar([p['Omega'] for p in pts], [p['value'] for p in pts], yerr=[p['value'] * p['rel_unc'] for p in pts],
                    fmt=mk, mfc='none', mec=COL['lit'], ecolor=COL['lit'], ms=3.5, lw=0.7,
                    label=f'2611.03807 Fig. 8 (digitized): {"Tr X3^2" if name == "TrX3sq" else "Tr X10^2"}')
    for samp, dx in (('A', -0.04), ('B', 0.04)):
        for obs, mk in (('TrX3sq_sym', 'o'), ('TrX10sq_sym', 's')):
            xs, ys, es = [], [], []
            for key, ent in R['omegas'].items():
                e = ent['samplers'][samp]['estimates'][obs]
                xs.append(float(key) * (1 + dx))
                ys.append(e['value'])
                es.append(e['error'])
            ax.errorbar(xs, ys, yerr=es, fmt=mk, color=COL[samp], ms=3.5, lw=0.9, capsize=1.5,
                        label=f'sampler {samp} ({"HMC" if samp == "A" else "Gibbs"}): {"Tr X3^2" if obs == "TrX3sq_sym" else "Tr X10^2"}')
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel('Omega')
    ax.set_ylabel('<Tr X^2> (SU(3), per matrix)')
    for a in (ax.xaxis, ax.yaxis):
        a.set_major_formatter(PLAIN)
        a.set_minor_formatter(ticker.NullFormatter())
    ax.set_xticks([1, 2, 3, 4, 6, 8, 10])
    ax.legend(frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=5.5)
    letter(ax, 'a')

    ax = axs[1]
    lc = R['localization_curve']
    ax.plot([p['Omega'] for p in lc], [p['Trphi2'] for p in lc], color=COL['loc'], lw=1.2,
            label='localization (X17D audited core)')
    ax.plot(om_line, 9 * om_line ** 2 / 32, color=COL['one'], lw=0.8, ls=':', label='classical fuzzy sphere 9 Omega^2/32')
    p3 = {round(p['Omega'], 2): p for p in R['fig8_2611_digitized']['points']['TrX3sq']}
    p10 = {round(p['Omega'], 2): p for p in R['fig8_2611_digitized']['points']['TrX10sq']}
    xs, ys, es = [], [], []
    for k in sorted(p3):
        if k in p10:
            xs.append(k)
            ys.append(p3[k]['value'] - p10[k]['value'])
            es.append(float(np.hypot(p3[k]['value'] * p3[k]['rel_unc'], p10[k]['value'] * p10[k]['rel_unc'])))
    ax.errorbar(xs, ys, yerr=es, fmt='D', mfc='none', mec=COL['lit'], ecolor=COL['lit'], ms=3, lw=0.7,
                label='2611.03807 Fig. 8 difference (digitized)')
    for samp, dx in (('A', -0.03), ('B', 0.03)):
        xs, ys, es = [], [], []
        for key, ent in R['omegas'].items():
            e = ent['samplers'][samp]['estimates']['Trphi2_sym']
            xs.append(float(key) * (1 + dx))
            ys.append(e['value'])
            es.append(e['error'])
        ax.errorbar(xs, ys, yerr=es, fmt='o', color=COL[samp], ms=3, lw=0.9, capsize=1.5, label=f'sampler {samp}')
    xs = [float(k) for k in R['omegas']]
    ax.errorbar(xs, [R['omegas'][k]['gate']['combined'] for k in R['omegas']],
                yerr=[R['omegas'][k]['gate']['error'] for k in R['omegas']], fmt='*', color=COL['comb'], ms=5, lw=0.9,
                capsize=1.5, label='A+B combined (gate estimator)')
    ax.axhline(0, color='0.8', lw=0.5)
    ax.set_xscale('log')
    ax.xaxis.set_major_formatter(PLAIN)
    ax.xaxis.set_minor_formatter(ticker.NullFormatter())
    ax.set_xticks([1, 2, 3, 4, 6, 8, 10])
    ax.set_xlabel('Omega')
    ax.set_ylabel('<Tr phi^2> = <Tr X3^2> - <Tr X10^2>')
    ax.set_xlim(1.5, 10.5)
    ax.set_ylim(-25, 32)
    ax.legend(frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=5.5)
    letter(ax, 'b')
    fig.tight_layout()
    save(fig, 'fig1_observables_vs_omega')


def fig_gate(R):
    fig, ax = plt.subplots(figsize=(3.6, 2.6))
    keys = list(R['omegas'])
    for i, k in enumerate(keys):
        g = R['omegas'][k]['gate']
        ax.plot(i - 0.2, g['z_A'], 'o', color=COL['A'], ms=4, label='sampler A' if i == 0 else None)
        ax.plot(i, g['z'], '*', color=COL['comb'], ms=7, label='A+B combined (gate)' if i == 0 else None)
        ax.plot(i + 0.2, g['z_B'], 's', color=COL['B'], ms=4, label='sampler B' if i == 0 else None)
    v = R['validation_su2']['samplers']
    for j, Om in enumerate(('2', '4.2')):
        x = len(keys) + j
        ax.plot(x - 0.2, v[f'A_{Om}']['z'], 'o', mfc='none', color=COL['A'], ms=4, label='SU(2) validation A' if j == 0 else None)
        ax.plot(x + 0.2, v[f'B_{Om}']['z'], 's', mfc='none', color=COL['B'], ms=4, label='SU(2) validation B' if j == 0 else None)
    ax.axhspan(-2, 2, color='0.92', zorder=0)
    ax.axhline(0, color='0.6', lw=0.5)
    ax.set_xticks(range(len(keys) + 2))
    ax.set_xticklabels([f'SU(3)\nOmega={k}' for k in keys] + ['SU(2)\nOmega=2', 'SU(2)\nOmega=4.2'], fontsize=6)
    ax.set_ylabel('z = (MC - localization) / sigma')
    ax.legend(frameon=False, fontsize=5.5, loc='best')
    fig.tight_layout()
    save(fig, 'fig2_gate_z')


def fig_error_scaling(R):
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.6), sharey=False)
    for ax, obs, lab in ((axs[0], 'TrX3sq_sym', 'Tr X3^2'), (axs[1], 'TrX10sq_sym', 'Tr X10^2')):
        for k, ls in zip(R['omegas'], ('-', '--', ':')):
            for samp in ('A', 'B'):
                ev = R['omegas'][k]['samplers'][samp]['error_vs_length'][obs]
                if len(ev) < 2:
                    continue
                n = np.array([e['n_meas'] for e in ev], float)
                rel = np.array([e['error'] / abs(e['value']) for e in ev])
                ax.plot(n, rel, ls=ls, marker='o', ms=2.5, color=COL[samp], lw=0.9, label=f'{samp}, Omega={k}')
        ax.axhline(0.02, color='0.5', lw=0.7, ls='-.')
        ax.text(0.98, 0.02, '2% target', transform=ax.get_yaxis_transform(), ha='right', va='bottom', fontsize=6, color='0.4')
        nn = np.array([1e3, 1e5])
        ax.plot(nn, 0.5 * np.sqrt(1e3 / nn), color='0.75', lw=0.8, label='slope -1/2')
        ax.set_xscale('log')
        ax.set_yscale('log')
        for a in (ax.xaxis, ax.yaxis):
            a.set_major_formatter(PLAIN)
            a.set_minor_formatter(ticker.NullFormatter())
        ax.set_xlabel('measurements used (all chains of one sampler)')
        ax.set_ylabel(f'relative error of <{lab}>')
    axs[1].legend(frameon=False, fontsize=5.5, ncol=2)
    letter(axs[0], 'a')
    letter(axs[1], 'b')
    fig.tight_layout()
    save(fig, 'fig3_error_scaling')


def fig_sectors(R):
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.6))
    ax = axs[0]
    styles = {'fs12': '-', 'triv': '--'}
    for d in R['sector_start_chains']:
        long_run = d['n_meas'] > 5000
        ax.plot(d['series_index'], d['series_TrX3sq_sym'], ls=':' if long_run else styles[d['start']], color=COL[d['sampler']],
                lw=0.6 if long_run else 0.8, alpha=0.8,
                label=f"{d['sampler']} from {'(1,2)' if d['start'] == 'fs12' else 'trivial'}, {d['n_meas']} steps")
    ax.axhline(18.0, color=COL['loc'], lw=0.8, ls=':', label='classical (3) value 18')
    ax.set_xlabel('measurement index (no thermalization discarded)')
    ax.set_ylabel('Tr X3^2 (symmetrized), Omega = 8')
    ax.set_xscale('symlog', linthresh=10)
    ax.set_xlim(left=0)
    ax.xaxis.set_major_formatter(PLAIN)
    ax.legend(frameon=False, fontsize=5.5)
    letter(ax, 'a')
    ax = axs[1]
    w = 0.25
    xt, xl = [], []
    for i, k in enumerate(('4.2', '2')):
        ent = R['omegas'][k]
        for j, s in enumerate(SECTORS):
            x = i * 4 + j
            xt.append(x)
            xl.append(s)
            ax.bar(x - w, ent['x17d_sector_weights'][s], w, color=COL['loc'], label='X17D weight z_R/Z' if (i, j) == (0, 0) else None)
            for dx, samp in ((0, 'A'), (w, 'B')):
                occ = ent['samplers'][samp]['basin_occupation'].get(s, {'frac_reweighted': 0.0})
                ax.bar(x + dx, occ['frac_reweighted'], w, color=COL[samp],
                       label=f'sampler {samp} basin occupation (reweighted)' if (i, j) == (0, 0) else None)
    ax.set_xticks(xt)
    ax.set_xticklabels(xl, fontsize=6)
    for i, k in enumerate(('4.2', '2')):
        ax.text(i * 4 + 1, -0.13, f'Omega = {k}', transform=ax.get_xaxis_transform(), ha='center', va='top', fontsize=7)
    ax.set_ylabel('fraction')
    ax.legend(frameon=False, fontsize=5.5)
    letter(ax, 'b')
    fig.tight_layout()
    save(fig, 'fig4_sectors')


def fig_phase(R):
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.4), sharey=True)
    for ax, k in zip(axs, ('2', '4.2')):
        for samp in ('A', 'B'):
            h = R['omegas'][k]['samplers'][samp]['cos_hist']
            b = np.array(h['bins'])
            c = np.array(h['counts'], float)
            ax.stairs(np.maximum(c / c.sum(), 1e-6), b, color=COL[samp], lw=0.9,
                    label=f"sampler {samp}: <cos theta> = {R['omegas'][k]['samplers'][samp]['estimates']['cos_theta']['value']:.3f}")
        ax.set_yscale('log')
        ax.yaxis.set_major_formatter(PLAIN)
        ax.yaxis.set_minor_formatter(ticker.NullFormatter())
        ax.set_ylim(1e-5, 1.5)
        ax.set_xlabel(f'cos theta (Pfaffian phase), Omega = {k}')
        ax.legend(frameon=False, fontsize=6, loc='upper left')
    axs[0].set_ylabel('fraction of measurements')
    letter(axs[0], 'a')
    letter(axs[1], 'b')
    fig.tight_layout()
    save(fig, 'fig5_phase')


def main():
    R = load()
    fig_observables(R)
    fig_gate(R)
    fig_error_scaling(R)
    fig_sectors(R)
    fig_phase(R)
    print('figures written to', OUT)


if __name__ == '__main__':
    main()
