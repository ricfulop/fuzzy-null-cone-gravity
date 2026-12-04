"""Lin-Weigand arXiv:1406.6071v3 data, transcribed independently from the LaTeX source.

Source tarball: https://arxiv.org/e-print/1406.6071v3,
sha256 3912039c115779669fbddc0dea16716630c0bb5cd153ca5eecc6d300828329a2 (see downloads.tsv).
Every entry names the source file and the LaTeX label it was read from.
Nothing here is imported from Track 21B; the audit compares its own numbers with 21B's afterwards.
"""
from fractions import Fraction as Fr

COEFFS = ("b0", "b1", "b2", "c1", "c2", "d0", "d1", "d2")

# section2: table "coeff".  [g] = Kbar + x*alpha + y*beta.
TWIST = {"b0": (1, -1), "b1": (0, 0), "b2": (-1, 1), "c1": (-1, 0),
         "c2": (0, -1), "d0": (1, 0), "d1": (0, 1), "d2": (1, 1)}

# Exponents of the resolution coordinates in each coefficient (affine node first).
# section3 eq:SU(2)-I-coeffs; appendix eq:SU(2)-III-coeffs;
# section4 eq:SU(3)-A-coeffs; appendix eq:SU(3)-B-coeffs, eq:SU(3)-C-coeffs.
TOP_EXP = {
    "I":   {"b0": (1, 0), "b1": (0, 0), "b2": (0, 1), "c1": (0, 1), "c2": (0, 0),
            "d0": (1, 0), "d1": (0, 0), "d2": (1, 0)},
    "III": {"b0": (0, 0), "b1": (0, 0), "b2": (0, 0), "c1": (1, 0), "c2": (1, 0),
            "d0": (0, 1), "d1": (0, 1), "d2": (0, 2)},
    "A":   {"b0": (1, 0, 0), "b1": (0, 0, 0), "b2": (0, 1, 1), "c1": (0, 0, 1), "c2": (1, 0, 1),
            "d0": (1, 1, 0), "d1": (0, 1, 0), "d2": (1, 2, 0)},
    "B":   {"b0": (2, 1, 0), "b1": (0, 0, 0), "b2": (0, 1, 2), "c1": (0, 0, 1), "c2": (1, 0, 0),
            "d0": (1, 1, 0), "d1": (0, 1, 1), "d2": (0, 1, 0)},
    "C":   {"b0": (1, 0, 1), "b1": (0, 0, 0), "b2": (0, 1, 0), "c1": (1, 1, 0), "c2": (1, 0, 0),
            "d0": (0, 0, 1), "d1": (0, 1, 1), "d2": (0, 1, 2)},
}

# Shioda Cartan coefficients (l-vectors) for omega_1, omega_2:
# section3 eq:SU(2)-I-U(1)-generators, appendix eq:SU(2)-III-U(1)-generators,
# section4 eq:SU(3)-A-U(1)-generators, appendix eq:SU(3)-B/C-U(1)-generators.
SHIODA_L = {
    "I":   ((Fr(1, 2),), (Fr(0),)),
    "III": ((Fr(0),), (Fr(0),)),
    "A":   ((Fr(2, 3), Fr(1, 3)), (Fr(2, 3), Fr(1, 3))),
    "B":   ((Fr(1, 3), Fr(2, 3)), (Fr(2, 3), Fr(1, 3))),
    "C":   ((Fr(1, 3), Fr(-1, 3)), (Fr(0), Fr(0))),
}
CARTAN = {"I": ((2,),), "III": ((2,),), "A": ((2, -1), (-1, 2)),
          "B": ((2, -1), (-1, 2)), "C": ((2, -1), (-1, 2))}


def F(a, b=1):
    return Fr(a, b)


# Doublets (weak tops): tab:SU(2)-I-matter (section3), tab:SU(2)-III-matter (appendix).
# Loci are polynomials in the residual coefficients on W2; "w3" marks the other stack.
DOUBLETS = {
    "I": (("D1", (F(1, 2), F(-1)), "c2"),
          ("D2", (F(1, 2), F(1)), "c1**2*d1 - b1*b2*c1 + b2**2*c2"),
          ("D3", (F(1, 2), F(0)),
           "b0**2*d1**2 + b0*(b1**2*d2 - b1*d0*d1 - 2*c2*d1*d2) + c2*(d0**2*d1 - b1*d0*d2 + c2*d2**2)")),
    "III": (("D1", (F(1), F(0)), "b0"),
            ("D2", (F(1), F(1)), "b2"),
            ("D3", (F(0), F(1)), "b0*c1**2 - b1*c1*c2 + b2*c2**2")),
}
# Triplets (colour tops): tab:SU(3)-A-matter (section4), tab:SU(3)-B-matter, tab:SU(3)-C-matter (appendix).
TRIPLETS = {
    "A": (("T1", (F(2, 3), F(-1, 3)), "b0"),
          ("T2", (F(-1, 3), F(-4, 3)), "c1"),
          ("T3", (F(-1, 3), F(2, 3)), "b0*c1 - b1*c2"),
          ("T4", (F(2, 3), F(2, 3)), "b1*b2 - c1*d1"),
          ("T5", (F(-1, 3), F(-1, 3)), "b0*d1**2 - b1*d0*d1 + b1**2*d2")),
    "B": (("T1", (F(-2, 3), F(-4, 3)), "c1"),
          ("T2", (F(-2, 3), F(2, 3)), "c2"),
          ("T3", (F(-2, 3), F(-1, 3)), "d2"),
          ("T4", (F(1, 3), F(2, 3)), "b1**2*b2 - b1*c1*d1 + c1**2*d2"),
          ("T5", (F(1, 3), F(-1, 3)), "b0*b1**2 + c2**2*d2 - b1*c2*d0")),
    "C": (("T1", (F(-2, 3), F(-1)), "b2"),
          ("T2", (F(1, 3), F(-1)), "c2"),
          ("T3", (F(1, 3), F(1)), "b1*c1 - b2*c2"),
          ("T4", (F(-2, 3), F(0)), "b0*b1 - c2*d0"),
          ("T5", (F(1, 3), F(0)), "b2*d0**2 + b1**2*d2 - b1*d0*d1")),
}
# Bifundamental (3,2): section5 tab:SU(2)xSU(3).
QCHARGE = {"IA": (F(1, 6), F(-1, 3)), "IB": (F(-1, 6), F(-1, 3)), "IC": (F(-1, 6), F(0)),
           "IIIA": (F(-1, 3), F(-1, 3)), "IIIB": (F(-2, 3), F(-1, 3))}
# Singlets: section2 tab:singlets-charges.
SINGLETS = (("S1", (F(1), F(-1)), "b0=c2=0"), ("S2", (F(1), F(0)), "C(2), eq:singlet-locus-1"),
            ("S3", (F(1), F(2)), "b2=c1=0"), ("S4", (F(1), F(1)), "C(4), eq:singlet-locus-2"),
            ("S5", (F(0), F(2)), "c1=c2=0"), ("S6", (F(0), F(1)), "C(6), eq:singlet-locus-3"))

MODELS = ("IA", "IB", "IC", "IIIA", "IIIB")


def split(model):
    return model[:-1], model[-1]
