"""Local index checks for Model I, independent of the global admission gate."""
from fractions import Fraction as F


# ch(F_i) from Eq. (2.13), with the overall sign already included.
# Components are rank, H, E1..E5, and integral of ch2.
CHERN = [
    (1, 1, -1, 0, 0, 0, 0, 0),
    (1, 1, 0, -1, 0, 0, 0, 0),
    (-1, -2, 1, 1, 0, 1, 0, F(-1, 2)),
    (-1, -2, 1, 1, 0, 0, 1, F(-1, 2)),
    (-1, -1, 0, 0, 1, 0, 0, 0),
    (-1, 0, 0, 0, 0, -1, -1, 1),
    (1, 1, 0, 0, 0, 0, 0, F(1, 2)),
    (1, 2, -1, -1, -1, 0, 0, F(1, 2)),
]
FA = (2, 2, 1, 1, 1, 0, 1, 1)
FD = (4, 2, 4, 3, 5, 4, 3, 4)

# Left-handed fields, including charge-conjugated right-handed fields.
# The last column is 6Y, with Y=T3R+(B-L)/2.
FAMILY = {
    "Q": (3, 2, 1), "u_c": (-3, 1, -4), "d_c": (-3, 1, 2),
    "L": (1, 2, -3), "e_c": (1, 1, 6), "nu_c": (1, 1, 0),
}


def combine(multiplicities):
    return tuple(sum(n * c for n, c in zip(multiplicities, column))
                 for column in zip(*CHERN))


def local_checks():
    # 2Fa+2Fd and the unbound color and lepton nodes, with their images.
    ranks = [2 * (a + d) + free for a, d, free in
             zip(FA, FD, (0, 0, 3, 1, 0, 0, 1, 3))]
    degrees = [3 * c[1] + sum(c[2:7]) for c in CHERN]
    index = [[b[0] * da - a[0] * db for b, db in zip(CHERN, degrees)]
             for a, da in zip(CHERN, degrees)]
    ch = combine(ranks)
    appendix_prose_ranks = ranks[:]
    appendix_prose_ranks[3] -= 2
    appendix_prose_ranks[6] -= 2

    representations = [*FAMILY.values(), (1, 2, 3), (1, 2, -3)]
    weights = [3] * len(FAMILY) + [1, 1]
    anomaly = dict.fromkeys(["SU3_cubic", "SU3_sq_Y_times12", "SU2_sq_Y_times12",
                             "gravity_sq_Y_times6", "Y_cubic_times216"], 0)
    su2_doublets = 0
    for (color, weak, hypercharge), mult in zip(representations, weights):
        dimension = abs(color)
        if dimension == 3:
            anomaly["SU3_cubic"] += mult * weak * (1 if color > 0 else -1)
            anomaly["SU3_sq_Y_times12"] += mult * weak * hypercharge
        if weak == 2:
            anomaly["SU2_sq_Y_times12"] += mult * dimension * hypercharge
            su2_doublets += mult * dimension
        anomaly["gravity_sq_Y_times6"] += mult * dimension * weak * hypercharge
        anomaly["Y_cubic_times216"] += mult * dimension * weak * hypercharge**3

    # With canonical U(1) charges, 3*(1/3)=1 on the color stack.
    # The difference ch(F3)-ch(F4) is a root, orthogonal to -K.
    bl_root = [a - b for a, b in zip(CHERN[2], CHERN[3])]
    bl_image_root = [a - b for a, b in zip(CHERN[7], CHERN[6])]
    return {
        "cover_multiplicities": ranks,
        "cover_nonabelian_anomalies": [sum(a * b for a, b in zip(row, ranks)) for row in index],
        "cover_charge": [str(x) for x in ch],
        "cover_D5_ambient_degree": 3 * ch[1] + sum(ch[2:7]),
        "appendix_prose_charge": [str(x) for x in combine(appendix_prose_ranks)],
        "three_lr_families": 3,
        "local_sm_anomalies": anomaly,
        "local_su2_witten_parity": su2_doublets % 2,
        "local_bl_root": [str(x) for x in bl_root],
        "local_bl_image_root": [str(x) for x in bl_image_root],
        "local_bl_degrees": [3 * c[1] + sum(c[2:7]) for c in (bl_root, bl_image_root)],
        "projected_d3_d7_ext_groups": None,
        "global_hypercharge_after_higgsing_certified": None,
    }
