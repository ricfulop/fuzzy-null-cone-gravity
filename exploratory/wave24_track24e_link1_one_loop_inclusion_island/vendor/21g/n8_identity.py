"""Check hard-part simplification in the vendored normalization."""
import sympy as sp

s, t = sp.symbols("s t", nonzero=True)
u = -s-t
tu = t*u
box = (4*t**6 + 14*t**5*u + 28*t**4*u**2 + 35*t**3*u**3
       + 28*t**2*u**4 + 14*t*u**5 + 4*u**6)/s**8
log = (t-u)*(261*t**4 + 809*t**3*u + 1126*t*t*u*u + 809*t*u**3 + 261*u**4)/(30*s**7)
const = (1682*t**4 + 5303*t**3*u + 7422*t*t*u*u + 5303*t*u**3 + 1682*u**4)/(180*s**6)


def identity():
    # Coefficients of (log(t/u)^2+pi^2), log(t/u), 1.
    scalar = (-tu**3/s**8, (t-u)*(s**4+5*tu*s*s+30*tu*tu)/(30*s**7),
              (2*s**4+15*tu*s*s+180*tu*tu)/(180*s**6))
    n1 = (-tu*tu/(2*s**6), (t-u)*(s*s+6*tu)/(12*s**5), (s*s+12*tu)/(24*s**4))
    n4 = (-tu/(2*s**4), (t-u)/(2*s**3), 1/(2*s*s))
    n6 = (-1/(2*s*s), 0, 0)
    return tuple(sp.factor(g-a+16*b-20*c+8*d)
                 for g,a,b,c,d in zip((box,log,const),scalar,n1,n4,n6))


if __name__ == "__main__":
    print(identity())
