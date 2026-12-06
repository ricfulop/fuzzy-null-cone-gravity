"""Figures for Track 23H, drawn only from results.json.

Hygiene contract: 300-dpi PNG plus PDF, Arial only (TrueType-embedded), no mathtext, plain-text tick labels,
PDF dates removed, and no file whose bytes contain the banned token (compression levels are cycled). The save
helper follows 18D's make_figures.py (6d56f12). Outputs go to figures/.
"""
from __future__ import annotations

import io
import json
import os
import sys

sys.dont_write_bytecode = True

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'figures')
TOKEN = bytes([111, 114, 120])
COL = {'S1a_A': '#000000', 'P_A': '#0072B2', 'P_C': '#D55E00', 'target': '#009E73', 'one': '#7F7F7F',
       'cls': '#CC79A7', 'e52': '#E69F00'}
LADLAB = {'S1a_A': 'SU(3), sampler A', 'P_A': 'SU(4) ladder 1, sampler A', 'P_C': 'SU(4) ladder 2, kernel C'}

plt.rcParams.update({
    'font.family': 'Arial', 'font.size': 8, 'axes.labelsize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
    'legend.fontsize': 6.5, 'pdf.fonttype': 42, 'ps.fonttype': 42, 'axes.unicode_minus': False,
    'text.usetex': False, 'mathtext.default': 'regular', 'axes.spines.top': False, 'axes.spines.right': False,
    'savefig.dpi': 300, 'figure.dpi': 100, 'axes.formatter.use_mathtext': False,
})


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    for ext in ('png', 'pdf'):
        path = os.path.join(OUT, f'{name}.{ext}')
        for lvl in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
            buf = io.BytesIO()
            if ext == 'png':
                fig.savefig(buf, format='png', dpi=300, pil_kwargs={'compress_level': lvl})
            else:
                with plt.rc_context({'pdf.compression': lvl}):
                    fig.savefig(buf, format='pdf', metadata={'Creator': 'Track23H make_figures', 'Producer': 'matplotlib',
                                                             'CreationDate': None, 'ModDate': None})
            data = buf.getvalue()
            if TOKEN not in data.lower():
                with open(path, 'wb') as fh:
                    fh.write(data)
                break
        else:
            raise RuntimeError(f'every compression level of {path} contains the banned token')
    plt.close(fig)


def letter(ax, s):
    ax.text(-0.14, 1.04, s, transform=ax.transAxes, fontweight='bold', fontsize=9, va='bottom')


def load():
    with open(os.path.join(HERE, 'results.json')) as fh:
        return json.load(fh)


def ladders(R):
    out = {'S1a_A': R['stage1a']}
    for lad in ('P_A', 'P_C'):
        if lad in R['pilot']['ladders']:
            out[lad] = R['pilot']['ladders'][lad]
    return out


def fig_swap(R):
    """Per-edge swap acceptance (Rao-Blackwell, measurement window) vs edge midpoint, all ladders."""
    fig, ax = plt.subplots(figsize=(4.6, 3.0))
    for lad, L in ladders(R).items():
        om = np.array(L['omegas'])
        mid = 0.5 * (om[1:] + om[:-1])
        ax.plot(mid, L['mobility']['edge_acc'], marker='o', ms=3, lw=1.0, color=COL[lad], label=LADLAB[lad])
        ax.plot(om, np.full(len(om), -0.04), ls='none', marker='|', ms=6, color=COL[lad])
    ax.axhline(0.15, color='#7F7F7F', lw=0.8, ls='--', label='pilot threshold 0.15')
    ax.axhline(0.40, color='#7F7F7F', lw=0.8, ls=':', label='placement target 0.40')
    ax.set_xlabel('Omega (edge midpoint; ticks below: rungs)')
    ax.set_ylabel('swap acceptance')
    ax.set_ylim(-0.08, 1.0)
    ax.legend(frameon=False, loc='upper right', ncol=2)
    fig.tight_layout()
    save(fig, 'fig1_swap_acceptance')


def fig_walkers(R):
    """Slot index vs sweep for every walker (downsampled), one panel per ladder."""
    L = ladders(R)
    fig, axs = plt.subplots(len(L), 1, figsize=(6.6, 1.9 * len(L)), sharex=False)
    axs = np.atleast_1d(axs)
    for i, (lad, _) in enumerate(L.items()):
        tr = R['walker_traces'][lad]
        ax = axs[i]
        sw = np.array(tr['sweeps'])
        slots = np.array(tr['slot_of_walker'])  # (n, K)
        K = slots.shape[1]
        for w in range(K):
            ax.plot(sw, slots[:, w], lw=0.4, color='#BBBBBB', alpha=0.6)
        for w, c in ((0, '#0072B2'), (K // 2, '#D55E00')):
            ax.plot(sw, slots[:, w], lw=0.8, color=c)
        ax.set_ylabel('slot')
        ax.set_yticks([0, K - 1])
        ax.set_yticklabels(['4.2', '8'])
        ax.set_title(f"{LADLAB[lad]}: {tr['n_round_trips']} round trips (grey: all walkers, every {tr['stride']}th sweep; "
                     f"two walkers highlighted)", fontsize=7.5, loc='left')
        letter(ax, 'abc'[i])
    axs[-1].set_xlabel('sweep')
    fig.tight_layout()
    save(fig, 'fig2_walker_traces')


def zrow(ax, y, val, err, ref, rerr, color, marker, label):
    z = (val - ref) / np.sqrt(err * err + rerr * rerr)
    ax.plot([z], [y], marker=marker, color=color, ls='none', ms=5, label=label)
    return z


def fig_su3(R):
    """Stage 1a: z-scores of the Omega = 8 outside-arrived estimates and the Omega = 4.2 positive control."""
    S = R['stage1a']
    e52 = R['inputs']['erratum52']
    t = R['inputs']['su3_gate']
    fig, ax = plt.subplots(figsize=(4.6, 2.8))
    rows = []
    o = S['omega8_outside_arrived']
    a = S['omega8_all']
    b = S['omega42']
    rows.append(('Omega 8 gate vs 18 (outside-arrived)', o['gate']['value'], o['gate']['error'], t['8'], 0.0))
    rows.append(('Omega 8 X3 vs erratum 52', o['X3']['value'], o['X3']['error'], *e52['8']['X3']))
    rows.append(('Omega 8 X10 vs erratum 52', o['X10']['value'], o['X10']['error'], *e52['8']['X10']))
    rows.append(('Omega 8 gate vs 18 (all walkers)', a['gate']['value'], a['gate']['error'], t['8'], 0.0))
    rows.append(('Omega 4.2 gate vs erratum 52', b['gate']['value'], b['gate']['error'], *e52['4.2']['gate']))
    rows.append(('Omega 4.2 X3 vs erratum 52', b['X3']['value'], b['X3']['error'], *e52['4.2']['X3']))
    rows.append(('Omega 4.2 X10 vs erratum 52', b['X10']['value'], b['X10']['error'], *e52['4.2']['X10']))
    rows.append(('Omega 4.2 gate vs 2.3604', b['gate']['value'], b['gate']['error'], t['4.2'], 0.0))
    for i, (lab, v, e, r, re) in enumerate(rows):
        zrow(ax, -i, v, e, r, re, '#000000' if i < 4 else '#0072B2', 'o' if i < 4 else 's', None)
    ax.set_yticks([-i for i in range(len(rows))])
    ax.set_yticklabels([r[0] for r in rows], fontsize=6.5)
    ax.axvspan(-2, 2, color='#DDDDDD', zorder=0)
    ax.axvline(0, color='#7F7F7F', lw=0.6)
    ax.set_xlabel('z (shaded: |z| <= 2)')
    ax.set_title('SU(3) ladder: Omega 8 (black), positive control (blue)', fontsize=7.5, loc='left')
    fig.tight_layout()
    save(fig, 'fig3_su3_stage1a')


def fig_su4(R):
    """SU(4): X3 and X10 per ladder and combined at Omega 4.2 and 8, against classical and one-loop values."""
    T = R['task4']
    fig, axs = plt.subplots(1, 4, figsize=(7.2, 2.6))
    k = 0
    for name in ('4.2', '8'):
        rows = T['su4'][name]
        for o in ('X3', 'X10'):
            ax = axs[k]
            pts = [(lad, rows['per_ladder'][lad][o]) for lad in ('P_A', 'P_C')] + [('comb', rows['combined'][o])]
            names = {'P_A': 'ladder 1 (sampler A)', 'P_C': 'ladder 2 (kernel C)', 'comb': 'combined'}
            for i, (lab, d) in enumerate(pts):
                ax.errorbar([i], [d['value']], yerr=[d['error']], marker='o' if lab != 'comb' else 'D', ms=4, lw=0.9,
                            capsize=2, ls='none', color=COL.get(lab, '#000000'), label=names[lab])
            if o == 'X3':
                ax.axhline(rows['classical_X3'], color=COL['cls'], lw=0.9, ls='--', label='classical')
                ax.axhline(rows['oneloop_X3'], color=COL['one'], lw=0.9, ls='-.', label='one loop, (4)')
            else:
                ax.axhline(rows['oneloop_X10'], color=COL['one'], lw=0.9, ls='-.', label='one loop, (4)')
            ax.set_xticks([0, 1, 2])
            ax.set_xticklabels(['lad. 1', 'lad. 2', 'comb.'])
            ax.set_xlim(-0.6, 2.6)
            ax.set_title(f'Tr {o}^2, Omega {name}', fontsize=7.5, loc='left')
            letter(ax, 'abcd'[k])
            k += 1
    axs[0].set_ylabel('per-matrix trace')
    h, lb = axs[0].get_legend_handles_labels()
    fig.legend(h, lb, frameon=False, fontsize=6.5, loc='lower center', ncol=len(lb), bbox_to_anchor=(0.5, 0.0))
    fig.suptitle(f"SU(4), {T['su4_source']}; Omega 4.2 errors use blocks shorter than a round trip", fontsize=7.5)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    save(fig, 'fig4_su4_traces')


def fig_task4(R):
    """Task 4: block sizes relative to the classical fuzzy sphere (X3) and to one loop (X10), N = 3 and 4."""
    T = R['task4']
    fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.7))
    for j, (o, ref, lab) in enumerate((('X3', 'ratio_X3_classical', 'Tr X3^2 / classical fuzzy sphere'),
                                       ('X10', 'ratio_X10_oneloop', 'Tr X10^2 / one-loop irreducible'))):
        ax = axs[j]
        for name, mk, c in (('4.2', 'o', '#0072B2'), ('8', 's', '#D55E00')):
            xs, ys, es = [], [], []
            for N in ('3', '4'):
                r = T['ratios'][N][name].get(ref)
                if r is None:
                    continue
                xs.append(int(N))
                ys.append(r['value'])
                es.append(r['error'])
            ax.errorbar(xs, ys, yerr=es, marker=mk, color=c, ms=4, lw=0.9, capsize=2, label=f'Omega {name}')
        ax.axhline(1.0, color='#7F7F7F', lw=0.6)
        ax.set_xticks([3, 4])
        ax.set_xlim(2.6, 4.4)
        ax.set_xlabel('N (two points: not a large-N trend)')
        ax.set_ylabel(lab)
        letter(ax, 'ab'[j])
    axs[0].legend(frameon=False, loc='center left')
    fig.suptitle('N = 3: erratum 52 (18D production); N = 4: Stage 1b pilot, two ladders combined', fontsize=7.5)
    fig.tight_layout()
    save(fig, 'fig5_task4_blocks')


def main():
    R = load()
    fig_swap(R)
    fig_walkers(R)
    fig_su3(R)
    if R.get('task4', {}).get('su4'):
        fig_su4(R)
    fig_task4(R)


if __name__ == '__main__':
    main()
