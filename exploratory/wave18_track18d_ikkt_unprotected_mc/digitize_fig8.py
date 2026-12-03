"""Digitize 2611.03807 Fig. 8 (SU(3) <Tr X3^2>, <Tr X10^2> versus Omega) from its embedded raster.

Run with python -I on the PNG extracted by `pdfimages -png -f 56 -l 56 2611.03807.pdf fig8`
(PDF sha256 e0cf9cbe...42e3c, page 56, image 0). Untrusted input is read as pixels only.

Method: gridlines (RGB ~ (0.91,0.91,0.89)) give the log-axis calibration; markers are
colour-masked (blue circles, orange squares), eroded to remove the thin model lines,
labelled, and their centroids mapped to (Omega, value). The digitization uncertainty is
half a marker radius in log space (about +-3%).
Usage: python -I digitize_fig8.py fig8-000.png OUT.json
"""
import json
import sys

import numpy as np
from matplotlib import image as mimage
from scipy import ndimage

X_TICKS = [0.8, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0]
Y_TICKS = [100.0, 10.0, 1.0]          # top to bottom (pixel y grows downward)
COLORS = {'TrX3sq': (0.165, 0.471, 0.839), 'TrX10sq': (0.922, 0.408, 0.204)}


def main(png, out):
    im = mimage.imread(png)[:, :, :3].astype(float)
    H, W, _ = im.shape
    top = im[:590]
    grid = np.all(np.abs(top - np.array([0.91, 0.906, 0.89])) < 0.02, axis=2)
    colfrac = grid[60:580].mean(axis=0)
    rowfrac = grid[:, 120:1000].mean(axis=1)
    # exclude the axes frame (left spine near x = 105 px, bottom spine near y = 580 px)
    xs = [int(i) for i in np.where(colfrac > 0.35)[0] if i > 120]
    ys = [int(i) for i in np.where(rowfrac > 0.35)[0] if i < 570]

    def groups(v):
        g, cur = [], [v[0]]
        for a in v[1:]:
            if a - cur[-1] <= 2:
                cur.append(a)
            else:
                g.append(float(np.mean(cur)))
                cur = [a]
        g.append(float(np.mean(cur)))
        return g

    gx, gy = groups(xs), groups(ys)
    # vertical gridlines: one per x tick (log axis); horizontal: decades
    if len(gx) != len(X_TICKS) or len(gy) != len(Y_TICKS):
        raise SystemExit(f'gridline detection failed: {gx} {gy}')
    bx = np.polyfit(gx, np.log10(X_TICKS), 1)
    by = np.polyfit(gy, np.log10(Y_TICKS), 1)
    resx = float(np.max(np.abs(np.polyval(bx, gx) - np.log10(X_TICKS))))
    resy = float(np.max(np.abs(np.polyval(by, gy) - np.log10(Y_TICKS))))
    res = {'x_gridlines_px': gx, 'y_gridlines_px': gy, 'calib_resid_log10': [resx, resy], 'points': {}}
    for name, col in COLORS.items():
        mask = np.all(np.abs(top - np.array(col)) < 0.08, axis=2)
        mask = ndimage.binary_erosion(mask, structure=np.ones((5, 5)))
        lab, n = ndimage.label(mask)
        pts = []
        for k in range(1, n + 1):
            yy, xx = np.where(lab == k)
            if len(xx) < 20 or xx.mean() < gx[0] - 25:      # skip legend markers left of the 0.8 gridline
                continue
            cx, cy = float(xx.mean()), float(yy.mean())
            rad = float(np.sqrt(len(xx) / np.pi)) + 2.5        # erosion removed ~2.5 px
            om = 10 ** np.polyval(bx, cx)
            val = 10 ** np.polyval(by, cy)
            dlog = abs(by[0]) * rad / 2
            pts.append({'Omega': om, 'value': val, 'rel_unc': float(10 ** dlog - 1), 'px': [cx, cy]})
        pts.sort(key=lambda p: p['Omega'])
        res['points'][name] = pts
    with open(out, 'w') as fh:
        json.dump(res, fh, indent=1, allow_nan=False)
    for name, pts in res['points'].items():
        print(name, [(round(p['Omega'], 3), round(p['value'], 3)) for p in pts])


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
