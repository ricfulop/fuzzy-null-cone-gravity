"""Independently transcribed top-only SM check in ordinary hypercharge units."""
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from rge import low_inputs, INPUT, flow

K = 16*pi*pi


def rhs(x):
    gy, gw, gs, yt, h = x
    a, b, c, y = x[:4]**2
    one = [
        41*gy**3/6, -19*gw**3/6, -7*gs**3,
        yt*(9*y/2-17*a/12-9*b/4-8*c),
        24*h*h+h*(12*y-9*b-3*a)-6*y*y+(9*b*b+6*a*b+3*a*a)/8,
    ]
    two = [
        gy**3*(199*a/18+9*b/2+44*c/3-17*y/6),
        gw**3*(1.5*a+35*b/6+12*c-1.5*y),
        gs**3*(11*a/6+4.5*b-26*c-2*y),
        yt*(-12*y*y+y*(131*a/16+225*b/16+36*c-12*h)+6*h*h
            +1187*a*a/216-23*b*b/4-108*c*c-3*a*b/4+19*a*c/9+9*b*c),
        -312*h**3+h*h*(36*a+108*b-144*y)
        +h*y*(85*a/6+45*b/2+80*c-3*y)
        +h*(629*a*a/24+39*a*b/4-73*b*b/8)
        +30*y**3-y*y*(32*c+8*a/3)
        +y*(-19*a*a/4+21*a*b/2-9*b*b/4)
        +305*b**3/16-289*a*b*b/48-559*a*a*b/48-379*a**3/48,
    ]
    return np.array(one)/K + np.array(two)/(K*K)


def replay():
    start = low_inputs(*INPUT)
    start[4:6] = 0
    comparison = flow(INPUT[0],2.4e18,start,0)
    indices = [0,1,2,3,6]
    conversion = np.array([sqrt(3/5),1,1,1,1])
    reference = start[indices]*conversion
    rows = {}
    for end in (1e3,1e6,1e10,1e16):
        x = reference.copy()
        dt = log(end/INPUT[0])/1024
        for _ in range(1024):
            k1 = rhs(x)
            k2 = rhs(x+dt*k1/2)
            k3 = rhs(x+dt*k2/2)
            k4 = rhs(x+dt*k3)
            x += dt*(k1+2*k2+2*k3+k4)/6
        target = comparison(end)[indices]*conversion
        rows[str(end)] = {"max_abs":float(np.max(np.abs(x-target))),"lambda_SM":float(x[-1])}
    return rows


if __name__ == "__main__":
    Path(__file__).with_name("sm_crosscheck.json").write_text(json.dumps(replay(), indent=2, allow_nan=False)+"\n")
