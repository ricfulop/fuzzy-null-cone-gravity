"""Static Arial-only figure for the certified simultaneous Wilson boxes."""

from exact import COEFFICIENTS, Q, ROOT


def plot(data):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.font_manager as font_manager
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter

    for font in ('Arial.ttf', 'Arial Bold.ttf'):
        font_manager.fontManager.addfont(f'/System/Library/Fonts/Supplemental/{font}')
    plt.rcParams.update({'font.family': 'Arial', 'font.size': 9, 'pdf.fonttype': 42, 'ps.fonttype': 42,
                         'axes.spines.top': False, 'axes.spines.right': False, 'axes.unicode_minus': False})
    fig, ax = plt.subplots(figsize=(6.7, 3.5), layout='constrained')
    pieces = list(data['pieces'].values())
    for name, color, marker in zip(COEFFICIENTS, ('#1b5a86', '#a44922', '#376e50', '#765096'), ('o', 's', '^', 'D')):
        y = [float(Q(piece['half_width'][name])) for piece in pieces]
        ax.plot(range(4), y, color=color, marker=marker, lw=1.4, ms=4.8, label=name)
    ax.set_yscale('log')
    ticks = [0.1, 0.3, 1, 3, 10, 30, 100, 300]
    ax.yaxis.set_major_locator(FixedLocator(ticks))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_ylabel('Simultaneous coefficient half-width (dimensionless)')
    ax.set_xlabel('Coupling interval λ (dimensionless)')
    ax.set_xticks(range(4), [f"{a}–{b}" for a, b in (p['lambda'] for p in pieces)])
    ax.grid(axis='y', which='major', linewidth=.45, color='#d5dbe0')
    ax.legend(ncol=4, loc='upper center', bbox_to_anchor=(.5, 1.15), frameon=False)
    target = ROOT/'figures/wilson_widths'
    fig.savefig(target.with_suffix('.pdf'), metadata={'CreationDate': None, 'ModDate': None})
    fig.savefig(target.with_suffix('.png'), dpi=300)
    plt.close(fig)
