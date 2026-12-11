"""Convert computed CSVs to Arial vector plots using system graphics tools."""
import csv
from html import escape
import json
from pathlib import Path
import subprocess

WIDTH, HEIGHT = 468, 282
LEFT, RIGHT, TOP, BOTTOM = 66, 452, 15, 213
PALETTE = {"LCDM":("#535d67","5 3"), "CPL":("#77508e","2 2"),
           "C-I":("#027895",""), "C-II":("#b14a20","7 2 2 2"), "C-III":("#257044","8 4")}


def make_svg(series, observations, xrange, yrange, yticks, ylabel, title):
    xlo,xhi = xrange
    ylo,yhi = yrange

    def x(v):
        return LEFT+(RIGHT-LEFT)*(v-xlo)/(xhi-xlo)

    def y(v):
        return BOTTOM-(BOTTOM-TOP)*(v-ylo)/(yhi-ylo)

    def text(px,py,label,size=10,align="start",extra=""):
        return (f'<text x="{px:.2f}" y="{py:.2f}" font-family="Arial" font-size="{size}" '
                f'fill="#23303a" text-anchor="{align}" {extra}>{escape(label)}</text>')

    def line(x1,y1,x2,y2,color="#43505a",width=.7,dash=""):
        return (f'<line x1="{x1:.3f}" y1="{y1:.3f}" x2="{x2:.3f}" y2="{y2:.3f}" '
                f'stroke="{color}" stroke-width="{width}" stroke-dasharray="{dash}"/>')

    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}pt" height="{HEIGHT}pt" '
           f'viewBox="0 0 {WIDTH} {HEIGHT}" role="img">',
           f"<title>{escape(title)}</title>", '<rect width="100%" height="100%" fill="white"/>']
    for val in yticks:
        yy = y(val)
        svg.extend((line(LEFT,yy,RIGHT,yy,"#dce3e7",.55),text(LEFT-7,yy+3,f"{val:g}",align="end")))
    for val in [xlo+i*(xhi-xlo)/5 for i in range(6)]:
        xx = x(val)
        svg.extend((line(xx,BOTTOM,xx,BOTTOM+4),text(xx,BOTTOM+16,f"{val:g}",align="middle")))
    svg.extend((line(LEFT,TOP,LEFT,BOTTOM),line(LEFT,BOTTOM,RIGHT,BOTTOM),
                text((LEFT+RIGHT)/2,249,"Redshift z",11,"middle"),
                text(19,(TOP+BOTTOM)/2,ylabel,11,"middle",
                     f'transform="rotate(-90,19,{(TOP+BOTTOM)/2})"')))
    for m, points in series.items():
        color,dash = PALETTE[m]
        coords = " ".join(f"{x(z):.3f},{y(val):.3f}" for z,val in points)
        svg.append(f'<polyline fill="none" stroke="{color}" stroke-width="1.55" '
                   f'stroke-dasharray="{dash}" points="{coords}"/>')
    for z,obs,err in observations:
        xx = x(z)
        yy = y(obs)
        y1,y2 = y(obs-err),y(obs+err)
        svg.extend((line(xx,y1,xx,y2,"#303a42",.8),line(xx-2.5,y1,xx+2.5,y1),
                    line(xx-2.5,y2,xx+2.5,y2),
                    f'<circle cx="{xx:.3f}" cy="{yy:.3f}" r="2.4" fill="#303a42" stroke="white" stroke-width=".5"/>'))
    for slot,m in enumerate(series):
        xx = LEFT+slot*76
        color,dash = PALETTE[m]
        svg.extend((line(xx,267,xx+16,267,color,1.65,dash),text(xx+21,270,m,9)))
    return "\n".join(svg+["</svg>",""])


def generate(root, results, target, vector_only=False):
    with (results/"growth.csv").open() as file:
        growth = list(csv.DictReader(file))
    with (results/"isw.csv").open() as file:
        isw = list(csv.DictReader(file))
    rsd = json.loads((root/"inputs/rsd.json").read_text())["measurements"]
    labels = tuple(PALETTE)
    gs = {m:[(float(r["z"]),float(r["f_velocity_sigma8"])) for r in growth
             if r["sample"] == "DESY5" and r["model"] == m] for m in labels}
    ws = {m:[(float(r["z"]),1e4*float(r["d_weyl_d_eta_per_Mpc"])) for r in isw
             if r["sample"] == "DESY5" and r["model"] == m and float(r["k_h_Mpc"]) == .005]
          for m in labels if m != "CPL"}
    if any(not points for points in (*gs.values(),*ws.values())):
        raise ValueError("missing figure curves")
    graphs = {
        "growth":make_svg(gs,[r[1:4] for r in rsd],(0,1.5),(.2,.66),(.2,.3,.4,.5,.6),
                           "Velocity growth amplitude (f sigma8)","DESY5-based joint growth fits"),
        "isw":make_svg(ws,[],(0,2),(-1.5,.25),(-1.5,-1.,-.5,0.),
                        "Weyl derivative (10^-4 / Mpc)","Late ISW source at k=0.005 h/Mpc")}
    for basename,svg in graphs.items():
        source = target/(basename+".svg")
        source.write_text(svg)
        if vector_only:
            continue
        pdf = target/(basename+".pdf")
        subprocess.run(["swift",root/"figures/render.swift",source,pdf,str(WIDTH),str(HEIGHT)],check=True)
        subprocess.run(["pdftoppm","-r","300","-png","-singlefile",pdf,target/basename],check=True)


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    generate(root,root/"results",root/"figures")
