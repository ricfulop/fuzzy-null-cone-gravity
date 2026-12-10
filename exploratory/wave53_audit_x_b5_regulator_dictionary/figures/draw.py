"""Render the finite band, quadrature, and horizon comparisons."""
import json
from pathlib import Path

from matplotlib import font_manager, pyplot as plt, rcParams
from matplotlib.ticker import FuncFormatter

FIG = Path(__file__).resolve().parent
data = json.loads((FIG.parent/"results/independent.json").read_text())
a,b = data["A"],data["B"]
font_manager.findfont(font_manager.FontProperties(family="Arial"),fallback_to_default=False)
rcParams.update({
    "font.family":"Arial","font.size":9,"pdf.fonttype":42,"axes.spines.top":False,
    "axes.spines.right":False,"axes.axisbelow":True,"axes.labelsize":9,
    "legend.fontsize":8,"axes.formatter.use_mathtext":False,"axes.unicode_minus":False,
})
colors = ("#2166ac","#bd562f","#338373","#77538c")


def panel(ax, x, y, label, color, marker, **kw):
    ax.plot(x,y,label=label,color=color,marker=marker,markersize=3.5,linewidth=1.4,**kw)
    ax.grid(axis="y",color="#dddddd",linewidth=0.5)


def save(fig, stem):
    fig.savefig(FIG/f"{stem}.pdf",metadata={"CreationDate":None,"ModDate":None})
    fig.savefig(FIG/f"{stem}.png",dpi=300)
    plt.close(fig)


fig, (left,right) = plt.subplots(1,2,figsize=(7.1,2.85),layout="constrained")
L = a["bandlimits"]
for color,marker,key,order in zip(colors,("o","s","^"),("quartic","sextic","octic"),
                                  (4,6,8)):
    panel(left,L,[r[key]["relative_missing_norm"] for r in a["scalar_boundary_residuals"]],
          f"Scalar, p = {order}",color,marker)
for color,marker,s in zip(colors,("o","s"),(0,4)):
    panel(right,L,[r[f"quartic_s{s}_channel"]["relative_missing_norm"]
                   for r in a["spin2_tensor_residuals"]],
          f"Spin-2 quartic, s = {s}",color,marker)
for ax in (left,right):
    ax.set(xlabel="Bandlimit L",ylabel="Missing amplitude / full amplitude",xticks=L,ylim=(0,1.08))
    ax.legend(loc="lower right",frameon=False)
save(fig,"01_band_edge")

fig, ax = plt.subplots(figsize=(5.1,3.05),layout="constrained")
scan = a["einstein_angular_density"]["eps_scan"]
grid = a["einstein_angular_density"]["independent_grid"]
panel(ax,[r["eps"] for r in grid],[r["bracket_width"] for r in grid],
      "Exact Padé bracket width",colors[0],None)
for color,marker,L in zip(colors[1:],("s","o","^"),(2,8,16),strict=True):
    panel(ax,[r["eps"] for r in scan],[r["R2_rel_errors_by_L"][str(L)] for r in scan],
          f"Projected inverse, L = {L}",color,marker)
ax.set(xlabel="Quadrupole deformation ε",ylabel="Relative width or error",
       yscale="log",yticks=[1e-40,1e-30,1e-20,1e-10,1])
ax.yaxis.set_major_formatter(FuncFormatter(lambda y,_: f"{y:.0e}"))
ax.legend(loc="lower right",frameon=False)
save(fig,"02_angular_density")

fig,(left,right) = plt.subplots(1,2,figsize=(7.1,2.85),layout="constrained")
rungs = b["r4_horizon_rungs"]
exps = [r["area_exponent"] for r in rungs]
panel(left,exps,[r["area_ratio_Cinf"] for r in rungs],"Cinf",colors[0],"o")
panel(left,exps,[r["area_ratio_W48"] for r in rungs],"W48",colors[1],None,linestyle="--")
left.axhline(1,color="#444444",linewidth=0.8,linestyle=":")
left.set(xlabel="Area rung exponent log2(A / Planck area)",ylabel="Area divided by cutoff floor",
         yscale="log",xticks=[10,13,16,19,22,24],yticks=[1e-3,1e-2,1e-1,1,10])
left.yaxis.set_major_formatter(FuncFormatter(lambda y,_: f"{y:g}"))
left.legend(loc="upper left",frameon=False)
c4 = b["counterexamples"]["C4_commutator_decay_inversion"]
for marker,color,key,label in [("o",colors[0],"phys","Horizon-matched"),
                              ("s",colors[1],"naive","Naive GeV identification")]:
    panel(right,[0,1],[c4[f"{key}_comm_defect_at_{k}"] for k in ("MZ","MU")],label,color,marker)
right.set(xlabel="RG threshold",ylabel="Commutator defect (dimensionless)",
          yscale="log",xticks=[0,1],xticklabels=["MZ","MU"],yticks=[1e-60,1e-45,1e-30,1e-15])
right.yaxis.set_major_formatter(FuncFormatter(lambda y,_: f"{y:.0e}"))
right.legend(loc="lower right",frameon=False)
save(fig,"03_scales")
