"""Per-divisor data for Track 16B (E3 / gaugino-condensation candidates).

For each toric divisor D_i of B = P39 (a smooth toric surface):
  h^q(O_{D_i}) = (1, 0, 0);  chi(O_{D_i}) from Todd.
For the vertical divisor Dhat_i = pi^{-1}(D_i) in Y4:
  chi(O_Dhat) = -(c2(Y).Dhat^2 + Dhat^4)/24   (exact, on Y4),
  h^{0,q}(Dhat) = h^q(D_i, O) + h^{q-1}(D_i, K_B|_{D_i})   (Leray for the
  elliptic fibration Dhat -> D_i with R^1 pi_* O = K_B|_D; stated as an
  input from the standard elliptic-fibration theory, labelled in the report),
  with h^0(D, -Kbar|_D), h^2(D, -Kbar|_D) = h^0(D, N_D) and
  chi(D, -Kbar|_D) = 1 + Kbar.D.D/2 (Riemann-Roch on D).
"""
from __future__ import annotations

from fractions import Fraction as Fr
from itertools import product

import p39_base as pb
import p39_fourfold as f
import toric_core as tc


def h0_toric(a):
    """h^0(B, O(sum a_j D_j)) = #{m : <m, v_j> >= -a_j}."""
    box = range(-15, 16)
    return sum(1 for m in product(box, repeat=3)
               if all(tc.dot(m, v) >= -aj for v, aj in zip(pb.RAYS, a)))


def kbar_trivial_on(i):
    """Kbar|_{D_i} trivial iff the ray is interior to a facet of the reflexive polytope."""
    return i in pb.polytope_data()["facet_interior_rays"]


def vertical_divisor_data(i):
    Dh = f.V(f"D{i}")
    c2 = f.c2Y()
    chiY = -(f.iY(c2 * Dh * Dh) + f.iY(Dh * Dh * Dh * Dh)) / 24
    # base data
    a = [0] * 11
    a[i - 1] = 1
    h0_O_D_in_B = h0_toric(a)
    h0_N = h0_O_D_in_B - 1                      # H^1(O_B) = 0
    K = pb.Kbar()
    KDD = pb.integrate(tc.p_mul(K, tc.p_mul(pb.D(i), pb.D(i))))
    h0_mK = 1 if kbar_trivial_on(i) else 0       # -Kbar|_D effective iff trivial (Kbar nef, nonzero otherwise)
    h2_mK = h0_N
    chi_mK = 1 + KDD / 2
    h1_mK = h0_mK + h2_mK - chi_mK
    hq = [1, h0_mK, h1_mK, h2_mK]
    chi_leray = hq[0] - hq[1] + hq[2] - hq[3]
    return {
        "divisor": f"D{i}",
        "h_q_O_D_base": [1, 0, 0],
        "chi_O_D_base": int(pb.divisor_topology(i)["chi_O_D"]),
        "h0_normal_bundle_in_B": h0_N,
        "Kbar_restricted_trivial": kbar_trivial_on(i),
        "Kbar.D.D": int(KDD),
        "chi_O_Dhat_from_Y4_Todd": str(chiY),
        "h_0q_Dhat_leray": [str(x) for x in hq],
        "chi_O_Dhat_from_leray": str(chi_leray),
        "consistent": chiY == chi_leray,
        "rigid_E3_candidate": hq == [1, 0, 0, 0],
    }


def all_data():
    return [vertical_divisor_data(i) for i in range(1, 12)]


if __name__ == "__main__":
    for d in all_data():
        print(d)
