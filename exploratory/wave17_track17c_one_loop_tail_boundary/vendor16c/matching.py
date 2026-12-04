"""Gap-normalized 4D graviton matching, with explicit unknown inputs.

The massless cut convention is the 15B/X15B finite-transfer convention.
The toroidal example uses the Pioline modular finite part. A conversion
of its analytic contact terms to the finite-transfer scheme is separate.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
from math import gamma, pi, sqrt
from pathlib import Path
import argparse
import hashlib
import json

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import kv, zeta

import ircore as ic
import reproduce as rp

NAMES = ("g0", "a3", "f0", "g2", "g3")
POWERS = dict(zip(NAMES,(6,4,6,10,12)))
TYPE_II = dict(g0=2*float(zeta(3)), a3=0., f0=0., g2=float(zeta(5)), g3=2*float(zeta(3))**2)
SPINS = ("scalars", "weyl", "vectors", "gravitinos")


@dataclass(frozen=True)
class Resolution:
    E_over_gap: float = .01
    p_min: float = .01
    q0: float = .0004

    def __post_init__(self):
        if not 0 < self.E_over_gap <= self.p_min < .995 or not 2*self.E_over_gap**2 <= self.q0 < 1:
            raise ValueError("Require 0 < E/M_gap <= p_min < p_max and 2(E/M_gap)^2 <= q0 < 1")


def add(a,b):
    return {i: a[i]+b[i] if a[i] is not None and b[i] is not None else None for i in NAMES}


def rescale(values, ratio):
    return {i: None if values.get(i) is None else float(values[i])*ratio**POWERS[i] for i in NAMES}


def kk_exchange(gap, levels, complete=False):
    """For each spin-2 KK level, sum local on-shell coefficients over its degeneracy.

    residues_at_mass are per state after projecting the sum of the three channels
    and stripping 8*pi*G. Use a sum of distinct residue rows at a fixed mass if
    the couplings differ. Exchange of massive states cannot change the R3 pole.
    """
    values = {i: 0. for i in NAMES}
    for row in levels:
        mass, degeneracy = float(row["mass"]), row["degeneracy"]
        if mass < gap or type(degeneracy) is not int or degeneracy < 0:
            raise ValueError("Invalid KK level")
        r = row.get("residues_at_mass", {})
        if r.get("a3", 0) != 0:
            raise ValueError("Massive exchange cannot shift a massless three-point residue")
        terms = rescale(r | {"a3":0}, gap/mass)
        values = add(values, {i: None if v is None else v*degeneracy for i,v in terms.items()})
    if not complete:
        values = {i: (0. if i == "a3" else None) for i in NAMES}
    return values


def light_loops(levels, GN, gap, resolution, r=8, spectrum_complete=False):
    cut = []
    for level in levels:
        mass = float(level["mass"])
        counts = {name: level.get(name,0) for name in SPINS}
        if mass < 0 or any(type(v) is not int or v < 0 for v in counts.values()):
            raise ValueError("Invalid light mass or spin multiplicity")
        gravity = 2 if mass == 0 else 0
        bmf = (counts["scalars"]+2*(counts["vectors"]-counts["weyl"]-counts["gravitinos"])) if mass == 0 else level.get("boson_minus_fermion")
        cut.append(dict(mass=mass, counts=counts, listed_boson_minus_fermion=bmf,
                        massless_supertrace_with_gravity=bmf+gravity if mass==0 else None,
                        treatment="massless cut" if mass == 0 else "finite-mass threshold input required"))
    counts = {name: sum(row["counts"][name] for row in cut if row["mass"]==0) for name in SPINS}
    if GN is None or not spectrum_complete:
        return dict(levels=cut, total_massless_matter=counts, moment_rows=None)
    sm = ic.Smearing(r=r,p_min=resolution.p_min)
    lam = GN*gap**2
    q0, E = resolution.q0, resolution.E_over_gap
    grav = ic.arc_rows(sm, q0, lambda s,t: lam*sum(ic.gr_one_loop_parts(s,t,E)))
    matter = ic.arc_rows(sm, q0, lambda s,t: lam*ic.matter_one_loop(s,t,counts))
    rational = np.zeros_like(matter)
    w = sm.width
    rational[3*w:4*w] = (lam*ic.bose_minus_fermi(counts)/(720*pi*sm.q**2)) @ sm.phi2.T
    return dict(levels=cut, total_massless_matter=counts, massless_supertrace=ic.bose_minus_fermi(counts),
                R=r, lambda_GN_Mgap2=lam, bmf_rational_coefficient=lam*ic.bose_minus_fermi(counts)/(720*pi),
                moment_rows=dict(grav=grav.tolist(), matter=matter.tolist(), one_minus_rational=rational.tolist()))


def evaluate(data, resolution=Resolution()):
    Ms, Mkk = data["M_s"], data["M_KK"]
    thresholds = data.get("other_omitted_thresholds", [])
    gap = min(Ms,Mkk,*thresholds)
    if gap <= 0 or data["g_s"] <= 0 or data["volume_string_units"] <= 0:
        raise ValueError("Nonpositive scale, coupling or volume")
    if data.get("species_scale") is not None and gap > data["species_scale"]:
        raise ValueError("Gap lies above the supplied species scale")
    tree = rescale(data["tree_at_string_gap"], gap/Ms)
    tower = kk_exchange(gap,data.get("kk_levels",[]),data.get("kk_exchange_complete",False))
    loops = light_loops(data.get("light_levels",[]),data.get("G_N"),gap,resolution,
                        spectrum_complete=data.get("massless_spectrum_complete",False))
    genus = rescale(data.get("genus1_matched_at_string_gap",{}),gap/Ms)
    hard = rescale(data.get("other_local_matched_at_string_gap",{}),gap/Ms)
    total = add(add(tree,tower),add(genus,hard))
    if data.get("unbroken_4d_susy") is True:
        total["a3"] = total["f0"] = 0.
    return dict(M_gap=gap, ratio_gap_to_string=gap/Ms, prescription=asdict(resolution),
                tree=tree, kk_tree=tower, light=loops, genus1_finite_transfer=genus,
                other_local_finite_transfer=hard, coordinates=total)


def eisenstein(s, x, y, nmax=10):
    leading = 2*zeta(2*s)*(y/pi)**s
    next_term = 2*sqrt(pi)*gamma(s-.5)*zeta(2*s-1)*y**(1-s)/(pi**s*gamma(s))
    harmonics = np.zeros_like(y)
    for n in range(1,nmax+1):
        sigma = sum(d**(1-2*s) for d in range(1,n+1) if n%d==0)
        harmonics += n**(s-.5)*sigma*kv(s-.5,2*pi*n*y)*np.cos(2*pi*n*x)
    return leading+next_term+8*np.sqrt(y)*harmonics/gamma(s)


def torus_control(g_s=.1, cutoff=12., order=56, lattice=5):
    """T6, each radius sqrt(alpha'), B=0.

    Finite part of Pioline (2.1) in its keyhole subtraction convention.
    Separate below y=1 from the rectangular cusp and subtract the known
    Laurent terms in the cusp integrand before adding the antiderivative at 1.
    """
    t,w = leggauss(order)
    x = (t/2)[:,None]
    lower = np.sqrt(1-x*x)
    n = np.arange(-lattice,lattice+1,dtype=float)
    m, ns = n[:,None], n[None,:]
    pieces = []
    for ya,yb in ((lower,np.ones_like(x)), (np.ones_like(x),np.full_like(x,cutoff))):
        y = ya+(yb-ya)*(1+t)/2
        weight = w[:,None]*w[None,:]*(yb-ya)/4
        lattice2 = (np.exp(-pi*y[:,:,None,None]*(m*m+ns*ns))
                    *np.cos(2*pi*x[:,:,None,None]*m*ns)).sum(axis=(-2,-1))
        g6 = lattice2**6
        E2, E3 = eisenstein(2,x,y), eisenstein(3,x,y)
        integrand = np.array([y*g6, y*g6*E2, y*g6*(5*E3+zeta(3))/3])
        if np.all(ya == 1):
            integrand -= np.array([y, pi*pi*y**3/45+zeta(3)/pi+0*y,
                                  2*pi**3*y**4/567+zeta(3)*y/3+5*zeta(5)/(4*pi*pi*y)])
        pieces.append((integrand*weight).sum(axis=(1,2)))
    primitive_at_1 = np.array([1/2, pi*pi/180+zeta(3)/pi, 2*pi**3/2835+zeta(3)/6])
    values = 2*pi*(pieces[0]+pieces[1]-primitive_at_1)
    # sigma_3 = s^3+t^3+u^3 = 3stu, sigma_2 = sum s^2.
    g0,g2,g3 = values*g_s*g_s*np.array([1,1,3])
    return dict(radius_over_sqrt_alpha=1., B=0., cutoff=cutoff, order=order,
                lattice_half_width=lattice, g_s=g_s, volume_string_units=1.,
                modular_finite_parts=dict(zip(("E00","E10","E01"),values.tolist())),
                coefficients_at_Ms_modular_scheme=dict(g0=float(g0),a3=0.,f0=0.,g2=float(g2),g3=float(g3)))


def species_proxy(Mpl, Mkk, dimensions, degeneracy):
    """Isotropic Weyl-law proxy, using the supplied Planck mass convention."""
    if min(Mpl, Mkk, dimensions, degeneracy) <= 0:
        raise ValueError("Invalid species inputs")
    volume = pi**(dimensions/2)/gamma(1+dimensions/2)
    return (Mpl**2*Mkk**dimensions/(degeneracy*volume))**(1/(dimensions+2))


def handoff(path):
    raw = path.read_bytes()
    payload = json.loads(raw)
    if "M_KK_lowest_GeV" in payload:
        return dict(name=path.name, sha256=hashlib.sha256(raw).hexdigest(), status=payload["status"],
                    provenance="16B 8b739c2ef7e5b89cfa3e622a19634064a185147b (provisional cross-family audit)",
                    geometry_only=True,
                    geometry_scope=payload["scope"], control_scan=payload["control_scan"],
                    reported_vacuum={key:payload[key] for key in (
                        "g_s","V_E_vacuum","M_s_GeV","M_KK_lowest_GeV","species_scale_GeV",
                        "m_3_over_2_GeV","full_hessian_spectrum","C5_matching_gap_GeV")},
                    evaluation=None, species_rule=payload["species_rule"],
                    symbolic_g0="2*zeta(3)*(M_gap/M_s)^6 + Delta_g0_KK + Delta_g0_genus1_finite + Delta_g0_other",
                    missing="Vacuum scales and common frame, finite analytic compactified genus-one four-graviton amplitude and its subtraction, interactions and KK residues, SUSY and complete light spin spectrum.")
    required = ("M_s", "M_KK", "g_s", "volume_string_units", "tree_at_string_gap")
    missing = [k for k in required if payload.get(k) is None]
    optional = ("G_N", "species_scale", "unbroken_4d_susy", "kk_levels", "light_levels",
                "genus1_matched_at_string_gap", "other_local_matched_at_string_gap")
    return dict(name=path.name, sha256=hashlib.sha256(raw).hexdigest(), missing=missing,
                unevaluated_fields=[k for k in optional if payload.get(k) is None],
                evaluation=evaluate(payload) if not missing else None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--moduli-handoff",type=Path, default=rp.HERE/"p39_moduli_snapshot.json")
    args = parser.parse_args([] if __name__ != "__main__" else None)
    control = torus_control()
    control["refined"] = torus_control(cutoff=14.,order=68,lattice=6)
    control["coefficients_at_gap_modular_scheme"] = rescale(control["coefficients_at_Ms_modular_scheme"], .5)
    controls = []
    for ratio in (.01,.1,.25,.5,1.):
        data = dict(M_s=1.,M_KK=ratio,g_s=.1,volume_string_units=(.5/ratio)**6,G_N=.001,
                    species_scale=2.,unbroken_4d_susy=True,tree_at_string_gap=TYPE_II,
                    light_levels=[dict(mass=0.,scalars=70,weyl=56,vectors=28,gravitinos=8)],
                    massless_spectrum_complete=True,kk_exchange_complete=True)
        controls.append(dict(MKK_over_Ms=ratio, geometry="unwarped product KK-exchange control",
                             input=data, output=evaluate(data)))
    tower = kk_exchange(1., [
        dict(mass=1.,degeneracy=2,residues_at_mass=dict(g0=1.,f0=0.,g2=2.,g3=3.)),
        dict(mass=2.,degeneracy=6,residues_at_mass=dict(g0=.5,f0=0.,g2=1.,g3=1.))
    ],complete=True)
    rp.write("matching_map.json",dict(
        coordinate_basis={"g0":"MHV constant", "a3":"Attack 1 all-plus cubic graviton residue, one-minus pole factor",
                          "f0":"Re all-plus R4 coefficient", "g2":"MHV coefficient of s^2+t^2+u^2",
                          "g3":"MHV coefficient of s*t*u"},
        units="4D common frame. M_s=2/sqrt(alpha'), invariants in M_gap^2, 8*pi*G_N stripped. V in string units.",
        powers=POWERS, m_gap="min(M_s,M_KK,other omitted thresholds); apply where the EFT is below the species scale",
        source="Light massless nonanalytic/rational terms go into the 4R+6 moment RHS, not into Wilson coefficients",
        kk="sum_level degeneracy*per-state-projected-residue*(M_gap/mass)^power; zero for two unwarped pure Einstein graviton zero modes by internal orthogonality. Nonzero-residue control is synthetic.",
        genus1="Add finite analytic compactified amplitude in the same subtraction scheme. The T6 modular finite part needs the finite cusp-to-dispersive conversion before numerical island testing.",
        type_II_tree=TYPE_II, parametrized_controls=controls, tower_test=tower,
        species_proxy_test=dict(Mpl=50.,Mkk=.5,dimensions=6,degeneracy=1,value=species_proxy(50.,.5,6,1)),
        torus_genus1=control, P39=handoff(args.moduli_handoff) if args.moduli_handoff else dict(
            status="awaits handoff", missing="Stabilized common-frame scales, supersymmetry and coupling data, complete spin-resolved light spectrum, massive residues/thresholds, compactified finite analytic genus-one amplitude in the Attack 1 scheme"),
        references=["https://arxiv.org/abs/1810.11343", "https://arxiv.org/abs/0801.0322",
                    "https://arxiv.org/abs/2103.12728", "https://arxiv.org/abs/2201.06602"]))


if __name__ == "__main__":
    main()
