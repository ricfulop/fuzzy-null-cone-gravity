"""Digitize only Fig. 8 markers needed for the comparison."""
import json
import math
from pathlib import Path
import sys

import numpy as np
from PIL import Image

URL = "https://arxiv.org/pdf/2611.03807"
PDF_SHA = "e0cf9cbe2ffec7164dfff16c9d11c6d5746c06a2fff3c710c3ccf3d32d442e3c"

# Independently read gridline centers from the native 1015 x 1058 raster.
# Pixel arrays are zero based. Windows isolate the marker from legend/curves.
GRID = [(419.5, 0), (256.5, 1), (93.5, 2)]
CENTERS = [(2, 529, [311, 236]), (4, 788, [330, 374]), (5, 872, [279, 450])]


def extract(raster):
    a = np.asarray(Image.open(raster).convert("RGB"), dtype=np.int16)
    slope, intercept = np.polyfit(*np.array(GRID).T, 1)
    points = {}
    for omega, x, row_hints in CENTERS:
        found = []
        for is_wide, y in enumerate(row_hints):
            patch = a[y-6:y+7, x-4:x+5]
            red, green, blue = np.moveaxis(patch, -1, 0)
            mask = (red-blue > 100) if is_wide else (blue-red > 100)
            local_y, local_x = np.nonzero(mask)
            center = float(np.median(local_y)) + y - 6
            found.append({"pixel_y":center, "pixel_x":float(np.median(local_x))+x-4,
                          "trace":float(10**(slope*center+intercept)),
                          "half_pixel_3_band_rel":float(10**abs(3*slope)-1)})
        points[str(omega)] = found
    at_42 = {}
    for index, name in enumerate(("X3","X10")):
        lo, hi = (points[str(k)][index]["trace"] for k in (4,5))
        p = math.exp(0.8*math.log(lo)+0.2*math.log(hi))
        log_x_f = math.log(4.2/4)/math.log(5/4)
        at_42[name] = {"linear_x_log_y":p, "log_x_log_y": lo*(hi/lo)**log_x_f,
                      "linear_x_linear_y":0.8*lo+0.2*hi}
    return {"url":URL, "pdf_sha256":PDF_SHA, "pdf_page":56, "printed_page":54,
            "pixel_grid":GRID, "points":points, "interpolation_4p2":at_42}


if __name__ == "__main__":
    print(json.dumps(extract(Path(sys.argv[1])), indent=2, allow_nan=False))
