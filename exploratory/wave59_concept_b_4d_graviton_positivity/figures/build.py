"""Generate Arial vector figures with Ghostscript and Poppler."""
import argparse
from html import escape
import json
import os
from pathlib import Path
import subprocess
from xml.etree import ElementTree

FIG = Path(__file__).resolve().parent


def data(name):
    return json.loads((FIG.parent / "results" / (name + ".json")).read_text())


def chart(xvalues, xlimits, ylimits, yticks, xlabel, ylabel, lines, xdisplay=None):
    left, right, top, bottom = 76, 531, 32, 230
    xmin, xmax = xlimits
    ymin, ymax = ylimits

    def px(x):
        return left + (right-left)*(x-xmin)/(xmax-xmin)

    def py(y):
        return bottom - (bottom-top)*(y-ymin)/(ymax-ymin)

    def text(x, y, label, anchor="middle", extra=""):
        return f'<text x="{x:.3f}" y="{y:.3f}" text-anchor="{anchor}" {extra}>{escape(label)}</text>'

    def line(x1, y1, x2, y2, color, width=1):
        return (f'<line x1="{x1:.3f}" y1="{y1:.3f}" x2="{x2:.3f}" y2="{y2:.3f}" '
                f'stroke="{color}" stroke-width="{width}"/>')

    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="420pt" height="233pt" viewBox="0 0 560 310">',
           '<rect width="560" height="310" fill="#ffffff"/>',
           '<g font-family="Arial" font-size="14" fill="#20252b">']
    for tick in yticks:
        out.extend((line(left, py(tick), right, py(tick), "#d8dee5"),
                    text(left-10, py(tick)+5, f"{tick:g}", "end")))
    out.extend((line(left, top, left, bottom, "#303940"), line(left, bottom, right, bottom, "#303940"),
                text((left+right)/2, 274, xlabel),
                text(21, (top+bottom)/2, ylabel, extra=f'transform="rotate(-90 21 {(top+bottom)/2})"')))
    xdisplay = xdisplay if xdisplay else [(x, f"{x:g}") for x in xvalues]
    for x, label in xdisplay:
        out.extend((line(px(x), bottom, px(x), bottom+5, "#303940"),
                    text(px(x), bottom+23, label)))
    for i, (label, color, dash, values) in enumerate(lines):
        xy = " ".join(f"{px(x):.3f},{py(y):.3f}" for x, y in zip(xvalues, values))
        out.append(f'<polyline points="{xy}" fill="none" stroke="{color}" stroke-width="2.4" '
                   f'stroke-dasharray="{dash}"/>')
        for x, y in zip(xvalues, values):
            out.append(f'<circle cx="{px(x):.3f}" cy="{py(y):.3f}" r="3" fill="{color}"/>')
        xkey = left + 146*i
        out.append(f'<line x1="{xkey}" y1="15" x2="{xkey+24}" y2="15" stroke="{color}" '
                   f'stroke-width="2.4" stroke-dasharray="{dash}"/>')
        out.append(text(xkey+32, 20, label, "start"))
    return "\n".join(out+["</g>", "</svg>", ""])


def figures():
    disk = data("b2")
    cut = data("b3")
    rows = disk["rows"]
    widths = sorted({row["gamma_over_M"] for row in rows})
    colors = ["#135e87", "#324e59", "#a53c18"]
    dashes = ["none", "7,3", "2,3"]
    model = [(f"onset/M = {h}", c, style, [100*r["first_smeared_pole_fraction_bessel_model"]
              for r in rows if r["onset_over_M"] == h])
             for h, c, style in zip((1, 2, 4), colors, dashes)]
    cut_lines = [
        ("s + u", colors[0], dashes[0], [r["s_plus_u_cut"] for r in cut["rows"]]),
        ("direct s", colors[1], dashes[1], [r["s_cut"] for r in cut["rows"]]),
        ("crossed u", colors[2], dashes[2], [r["u_universal_cut"]+r["u_nonuniversal_cut"] for r in cut["rows"]]),
    ]
    logs = [r["log_M_over_mIR"] for r in cut["rows"]]
    return {
        "01_black_disc_pole_fraction": chart(
            widths, (0.08, 1.02), (0, 1), [0, 0.2, 0.4, 0.6, 0.8, 1],
            "Onset width / M", "Smeared tree pole recovered (%)", model),
        "02_massless_two_graviton_cut": chart(
            logs, (4, 19.2), (0, 70), list(range(0, 71, 10)),
            "log(M / mIR)", "Absorptive amplitude (dimensionless)", cut_lines,
            [(x, f"{x:.2f}") for x in logs]),
    }


def postscript(svg):
    root = ElementTree.fromstring(svg)
    out = ["%!PS-Adobe-3.0", "<< /PageSize [420 233] >> setpagedevice",
           ".75 .75 scale", "/ArialMT findfont 14 scalefont setfont"]

    def rgb(value):
        return " ".join(f"{int(value[i:i+2], 16)/255:.5f}" for i in (1, 3, 5)) + " setrgbcolor"

    def y(value):
        return 310-float(value)

    for node in root.iter():
        name = node.tag.partition("}")[2]
        a = node.attrib
        if name == "rect":
            out += [rgb(a["fill"]), "0 0 560 310 rectfill"]
        if name in ("line", "polyline"):
            points = ([(a["x1"], a["y1"]), (a["x2"], a["y2"])] if name == "line"
                      else [pair.split(",") for pair in a["points"].split()])
            dash = a.get("stroke-dasharray", "none")
            dash = "" if dash == "none" else dash.replace(",", " ")
            out += [rgb(a["stroke"]), f'{a["stroke-width"]} setlinewidth [{dash}] 0 setdash',
                    f"newpath {points[0][0]} {y(points[0][1]):.3f} moveto"]
            out += [f"{xx} {y(yy):.3f} lineto" for xx, yy in points[1:]]
            out += ["stroke"]
        if name == "circle":
            out += [rgb(a["fill"]), f'newpath {a["cx"]} {y(a["cy"]):.3f} {a["r"]} 0 360 arc fill']
        if name == "text":
            label = node.text.replace(chr(92), chr(92)*2).replace("(", chr(92)+"(").replace(")", chr(92)+")")
            out += ["gsave", rgb("#20252b"), f'{a["x"]} {y(a["y"]):.3f} translate']
            if "transform" in a:
                out += ["90 rotate"]
            anchor = {"start": "", "end": "dup stringwidth pop neg 0 rmoveto ",
                      "middle": "dup stringwidth pop -2 div 0 rmoveto "}[a["text-anchor"]]
            out += [f"0 0 moveto ({label}) {anchor}show", "grestore"]
    return "\n".join(out + ["showpage", ""])


def build(check):
    for name, body in figures().items():
        svg, pdf, png = [FIG / f"{name}.{ext}" for ext in ("svg", "pdf", "png")]
        if check:
            if svg.read_text() != body:
                raise ValueError(f"SVG replay mismatch: {name}")
        else:
            svg.write_text(body)
            env = dict(os.environ, SOURCE_DATE_EPOCH="1796860800")
            font = subprocess.check_output(["fc-match", "-f", "%{file}", "Arial"], text=True)
            if "Arial" not in Path(font).name:
                raise ValueError("Arial font required")
            subprocess.run(["gs", "-q", "-dBATCH", "-dNOPAUSE", "-dEmbedAllFonts=true",
                            "-sDEVICE=pdfwrite", "-sFONTPATH=" + str(Path(font).parent),
                            "-sOutputFile=" + str(pdf), "-"], input=postscript(body),
                           text=True, check=True, env=env)
            subprocess.run(["pdftoppm", "-singlefile", "-r", "300", "-png", str(pdf),
                            str(png.with_suffix(""))], check=True, env=env)
        fonts = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        images = subprocess.check_output(["pdfimages", "-list", str(pdf)], text=True).splitlines()[2:]
        if images or not fonts or any("Arial" not in line or "yes" not in line for line in fonts):
            raise ValueError(f"PDF font or vector audit failed: {name}: {fonts} {images}")
        import struct
        raw = png.read_bytes()
        pos = raw.index(b"pHYs")
        if struct.unpack_from(">IIB", raw, pos+4) != (11811, 11811, 1):
            raise ValueError(f"expected 300 dpi PNG: {name}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    build(parser.parse_args().check)
