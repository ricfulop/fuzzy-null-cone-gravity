"""X-A1-Ex2 audit P3e-2d (NUMERICAL float-sup estimate, not an enclosure): K_Phi and K_Psi integrands of the T3 remainder
with E2 Q/u (_make_Q_series_coeffs as printed) vs the exact LG h_s = f_s/u (h_s(0) = c0/2, anchored to E2 W_tot), x0 = 7/200.
Psi = Phi t h(t^2 tau); K_Psi(C=1) = int sup_tau |d_t d_tau Psi| t^(-1/2); K_Phi = sqrt(2/pi) int sup_tau |(1/2) d_tau^2 (g' + t g'')| t^(-1/2).
"""
import sys, math
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from fractions import Fraction as Fr
import numpy as np, sympy as sp
import p3a_repaired_exact_and_k1_rlow as P3A
t, z = sp.symbols("t z", positive=True)   # z = sqrt(tau) = theta_m
def bern(n):
    B=[Fr(0)]*(n+1); B[0]=Fr(1)
    for m in range(1,n+1): B[m]=-sum(Fr(math.comb(m+1,k))*B[k] for k in range(m))/Fr(m+1)
    return B
BB=bern(44)
a=[None]+[Fr((-1)**(k-1)*2**(2*k))*BB[2*k]/Fr(math.factorial(2*k)) for k in range(1,21)]
def h_true(s,u):  # f_s/u series, f_s = (1/2) int q_s
    return sum(sp.Rational(str(a[k]/8*(1 if s==1 else (Fr(64,4**k)-63))))*u**(2*k-2) for k in range(1,16))
def h_e2(s,u):
    out=0
    for m in range(16):
        k=m+1; qm=a[k]/4 if s==1 else (1-Fr(64,4**k))*a[k]/4
        out+=sp.Rational(str(-qm/(2*m+1)))*u**(2*m)
    return out
def Phi(name,s):
    c,d,_,_=P3A.build(name)
    th=t*z
    p=sp.sin(th/2)/sp.sin(z/2)
    Pg=(1-p)**3*sum(sp.Rational(str(v))*p**i for i,v in enumerate(c))
    P0=(1-p)**3*sum(sp.Rational(str(v))*p**i for i,v in enumerate(d))
    sinc=lambda w: sp.sin(w)/w
    if s==1: Peff=Pg-sp.tan(th/2)**2*P0; cp=sp.cos(th/2)
    else: Peff=Pg+sp.sin(th/2)**2*P0; cp=sp.cos(th/2)**3
    g=Peff*(p/t)/(sinc(z/2)*sp.sqrt(sinc(th))*cp)
    return t*g, g
x0=Fr(7,200); th0=2*math.asin(math.sqrt(float(x0)))
tg=np.linspace(1e-4,1,801); zg=np.linspace(th0/60,th0,30)
T,Z=np.meshgrid(tg,zg)
cJ0=math.sqrt(2/math.pi)
def sup_int(expr):
    f=sp.lambdify((t,z),expr,"numpy"); V=np.abs(f(T,Z)); sup=V.max(axis=0)
    return np.trapezoid(sup/np.sqrt(tg),tg)
for name in ("pi/2","5pi/8","3pi/4","7pi/8","pi"):
    for s in (1,2):
        Ph,g=Phi(name,s)
        dtau=lambda e: sp.diff(e,z)/(2*z)
        Bt=sp.diff(g,t)+t*sp.diff(g,t,2)
        KPhi=cJ0*sup_int(sp.Rational(1,2)*dtau(dtau(Bt)))   # sup of (1/2) d_tau^2 approx for Taylor remainder
        u=t*z
        res=[]
        for H in (h_e2(s,u),h_true(s,u)):
            Psi=Ph*t*H
            res.append(sup_int(sp.diff(dtau(Psi),t)))
        print(name,s,"K_Phi~%.3f  K_Psi_E2(C=1)~%.3f  K_Psi_true(C=1)~%.3f ratio %.2f"%(KPhi,res[0],res[1],res[1]/res[0]),flush=True)
