"""Refine robustly bracketed A7 zeros for the finite W49 grid minimum."""
import json
import math
from pathlib import Path

from scipy.optimize import brentq

from cuts import fd_steps, shapiro_cell

HERE = Path(__file__).resolve().parent
FORMS = ("full","subtracted")


def prepare():
    packets = json.loads((HERE/"results/shapiro.json").read_text())
    alpha_tracks, mu_tracks = {}, {}
    for row in packets:
        for point in row:
            alpha, mu = point["alpha"],point["mu_squared"]
            mu_tracks.setdefault(alpha,[]).append((mu,point))
            alpha_tracks.setdefault(mu,[]).append((alpha,point))
    output = []
    for axis, tracks in (("alpha",alpha_tracks),("mu_squared",mu_tracks)):
        for fixed, series in tracks.items():
            series.sort()
            for (lo, left),(hi, right) in zip(series,series[1:]):
                if "rows" not in left or "rows" not in right:
                    continue
                coarse,_ = fd_steps()
                # A root finder must not cross a regulator pole.
                if axis=="alpha" and lo*(1-coarse)**2 <= fixed <= hi*(1+coarse)**2:
                    continue
                if axis=="mu_squared" and lo <= fixed*(1+coarse)**2 and hi >= fixed*(1-coarse)**2:
                    continue
                for i,(first,last) in enumerate(zip(left["rows"],right["rows"])):
                    for kind in FORMS:
                        a,b = (first[kind]["minimum_upper"],last[kind]["minimum_upper"])
                        a_low,b_low = (first[kind]["minimum_lower"],last[kind]["minimum_lower"])
                        if a<0<b_low or b<0<a_low:
                            output.append({"axis":axis,"fixed":fixed,"low":lo,"high":hi,
                                           "mass_index":i,"mass":first["mass"],"kind":kind})
    path = HERE/"contour_brackets.json"
    path.write_text(json.dumps(output,sort_keys=True,indent=2)+"\n")
    print(f"{len(output)} robust sign brackets")


def jobs():
    return json.loads((HERE/"contour_brackets.json").read_text())


def refine(job):
    logarithmic = job["axis"]=="mu_squared"
    transform = math.exp if logarithmic else float

    def values(coordinate):
        alpha, mu = (job["fixed"],coordinate) if logarithmic else (coordinate,job["fixed"])
        point = shapiro_cell(alpha,mu)
        return point["rows"][job["mass_index"]][job["kind"]]

    def find(key):
        lo,hi = job["low"],job["high"]
        if logarithmic:
            lo,hi = math.log(lo),math.log(hi)
        return transform(brentq(lambda x:values(transform(x))[key],lo,hi,xtol=1e-11))

    central, low, high = (find(key) for key in ("minimum_raw","minimum_lower","minimum_upper"))
    return job | {"zero":central,"fd_bracket":sorted([low,high]),"at_zero":values(central)}


if __name__ == "__main__":
    prepare()
