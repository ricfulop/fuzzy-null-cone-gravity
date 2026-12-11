"""Write publication-sized SVG, native vector PDF, and 300 dpi PNG previews."""
import argparse
from html import escape
from pathlib import Path
import json
import struct
import subprocess
import xml.etree.ElementTree as ET
import zlib

HERE = Path(__file__).resolve().parent
FIG = HERE/"figures"
WIDTH = 456
HEIGHT = 230
BLUE = "#24637b"
ORANGE = "#a65329"
INK = "#242d3a"


def draw(name, labels, groups, ticks, xlabel, legend):
    left, right, top, bottom = 127, 399, 41, 185
    scale = (right-left)/ticks[-1]
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}pt" height="{HEIGHT}pt" viewBox="0 0 {WIDTH} {HEIGHT}">',
             '<rect width="100%" height="100%" fill="white"/>',
             f'<g font-family="Arial" font-size="10" fill="{INK}">']

    def label(x,y,words,align="start"):
        parts.append(f'<text x="{x}" y="{y}" text-anchor="{align}">{escape(str(words))}</text>')

    for i,entry in enumerate(legend):
        col = (BLUE,ORANGE)[i]
        x = left+i*135
        parts.append(f'<rect x="{x}" y="15" width="9" height="9" fill="{col}"/>')
        label(x+14,23,entry)
    for tick in ticks:
        x = left+scale*tick
        parts.append(f'<path stroke="#d7dee1" d="M {x} {top} V {bottom}"/>')
        label(x,bottom+15,tick,"middle")
    label((left+right)/2,bottom+34,xlabel,"middle")
    for i,item in enumerate(labels):
        y = top+(bottom-top)*(i+.5)/len(labels)
        label(left-9,y+3,item,"end")
        for j,g in enumerate(groups):
            value = g[i]
            pos = y-10 if len(groups)==2 else y-4.5
            pos += 11*j
            col = (BLUE,ORANGE)[j]
            w = value*scale
            parts.append(f'<rect x="{left}" y="{pos}" width="{w:.4f}" height="9" fill="{col}"/>')
            label(left+w+5,pos+8,f"{value:g}")
    parts.extend(("</g>","</svg>"))
    (FIG/(name+".svg")).write_text("\n".join(parts)+"\n")


def add_dpi(filename):
    png = filename.read_bytes()
    idx = 8
    inches_to_meters = round(300/.0254)
    payload = b"pHYs"+struct.pack(">IIB",inches_to_meters,inches_to_meters,1)
    chunk = struct.pack(">I",len(payload)-4)+payload+struct.pack(">I",zlib.crc32(payload))
    while idx < len(png):
        size,kind = struct.unpack(">I4s",png[idx:idx+8])
        if kind == b"pHYs":
            filename.write_bytes(png[:idx]+chunk+png[idx+12+size:])
            return
        if kind == b"IDAT":
            filename.write_bytes(png[:idx]+chunk+png[idx:])
            return
        idx += 12 + size
    raise ValueError("PNG image data missing")


def write():
    FIG.mkdir(exist_ok=True)
    data = json.loads((HERE/"results/intersection.json").read_text())
    cells = [
        ("Frozen domain","six"), ("Desert-clean cut","six_desert"),
        ("Wider xi prior","six_xi_wider"), ("Wider K prior","six_K_wider"),
        ("Wider alpha_s and gate","six_alpha_wider_relaxed_gate"),
    ]
    draw("sobol_sensitivity",[cell[0] for cell in cells],
         [[data[key][g] for _,key in cells] for g in ("core","lcdm")],
         [0,1000,2000,3000,4000,4500],"Survivors per 65,536 Sobol points",
         ["w0waCDM ceiling","LCDM ceiling"])
    f = json.loads((HERE/"results/forecast.json").read_text())
    cells = [("LEGEND-1000 + nEXO","LEGEND1000_and_nEXO"),("ALPHA","ALPHA_Haloscope"),
             ("DESI Y5","DESI_DR3_Y5"),("Rubin LSST","Rubin_LSST"),
             ("Euclid","Euclid"),("Roman","Nancy_Grace_Roman"),
             ("Simons Observatory","Simons_Observatory_and_LiteBIRD")]
    draw("forecast_scenarios",[cell[0] for cell in cells],
         [[round(f["target_endpoint"][cell[1]],2) for cell in cells],
          [round(f["scenario_arithmetic"][cell[1]][-1],2) for cell in cells]],
         list(range(8)),"Nominal Gaussian significance (sigma)",
         ["Target scenario","Recomputed arithmetic"])
    masters = sorted(FIG.glob("*.svg"))
    subprocess.run(["swift", str(HERE/"vector_pdf.swift"), *map(str, masters)], check=True)
    for svg in masters:
        subprocess.run(["rsvg-convert","-d","300","-p","300",str(svg),"-o",str(svg.with_suffix(".png"))],check=True)
        add_dpi(svg.with_suffix(".png"))


def check():
    if sorted(p.stem for p in FIG.glob("*.svg")) != ["forecast_scenarios","sobol_sensitivity"]:
        raise ValueError("expected exactly two SVG masters")
    for svg in FIG.glob("*.svg"):
        tree = ET.parse(svg)
        elements = tuple(tree.iter())
        if any(el.tag.endswith("}image") for el in elements):
            raise ValueError("raster payload in SVG")
        if {el.get("font-family") for el in elements if el.get("font-family")} != {"Arial"}:
            raise ValueError("non-Arial SVG")
        pdf = str(svg.with_suffix(".pdf"))
        fonts = subprocess.check_output(["pdffonts",pdf],text=True).splitlines()[2:]
        if not fonts or any("Arial" not in line.split()[0] for line in fonts):
            raise ValueError("non-Arial PDF")
        if len(subprocess.check_output(["pdfimages","-list",pdf],text=True).splitlines()) != 2:
            raise ValueError("raster payload in PDF")
        blob = svg.with_suffix(".png").read_bytes()
        if struct.unpack(">II",blob[16:24]) != (1900,959):
            raise ValueError("unexpected preview resolution")
        if b"pHYs"+struct.pack(">IIB",11811,11811,1) not in blob:
            raise ValueError("missing 300 dpi metadata")
    return {"sets":2,"vector_pdf_svg":True,"dpi":300}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write",action="store_true")
    if parser.parse_args().write:
        write()
    print(check())
