"""Quantify the four-point terms absent from the Wave 50 soft target."""
import math

from scipy.integrate import quad


def run():
    def bump(x):
        return math.exp(-1/(1-((x-1.75)/.75)**2))
    norm=quad(bump,1,2.5,epsabs=1e-14)[0]
    def moment(n):
        return quad(lambda x:bump(x)/x**n,1,2.5,epsabs=1e-14)[0]/norm
    first=moment(1)
    channel=(.3,-.1,-.2)
    kernel=[quad(lambda x:bump(x)/(x-w),1,2.5,epsabs=1e-14)[0]/norm for w in channel]
    a,b,c=kernel
    contact=a*b+a*c+b*c
    eh=2/(3*first**2)
    fermion=1/(3*first**2)
    def box_threshold(w):
        # The pinned reference threshold is the continuation of
        # 2(sqrt(1+1/q) asinh(sqrt(q))-1)/(-w), q = -w/a.
        import cmath
        a=4e-12
        q=complex(-w/a,-1e-30)
        return 2*(cmath.sqrt(1+1/q)*cmath.asinh(cmath.sqrt(q))-1)/(-w)
    box=[(box_threshold(w)-box_threshold(-1))/(w+1) for w in channel]
    x,y,z=box
    bared_box=(x*y+x*z+y*z)/2
    return {"normalized_density_integral":norm,"w1":first,"s_t_u":channel,
            "channel_contact_kernel":kernel,"eh_shift":eh*channel[0]**2*contact,
            "fermion_shift":fermion*channel[0]**2*contact,
            "box_before_spin_polynomial_and_smear":[bared_box.real,bared_box.imag],
            "vs_leading_R4_multiplier_by_stu":2*1.202056903159594*moment(3)}
