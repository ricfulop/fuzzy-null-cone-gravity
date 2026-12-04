"""X23B independent transcription of Detraux-Faraggi-Percival, arXiv:2604.07950v2.

Transcribed by the X23B auditor directly from the arXiv v2 LaTeX source
(e-print sha256 d82c04c9a50adfd1b3a7fc0cd69b93de8a2509e4abfb9ada3ddaaa8d3a0307e0,
file ExampleModelD.tex) and cross-read against the v2 PDF
(sha256 dd4677045de5af991dcffd1cbae1db5fea5d333f79b3529fd5f09b2ed17786b7):

* Eq. (11.5), printed p. 46 (PDF page 47): the nine-vector basis.
* Eq. (11.1), printed p. 45 (PDF page 46): the first (exotic-prone) basis.
* Table 14, printed p. 49 (PDF page 50): five representative GGSO matrices.
* Eq. (11.14) in Sec. 11.3, printed p. 48: the "Example Model" matrix ("the second
  GGSO Matrix listed in Table 14").
* Table 15, printed p. 50: three triplet-free representatives.

Nothing here is imported from Track 23B.  Rows are the first argument of
C[v_i; v_j], columns the second, in the order (1, S, b1, b2, b3, alpha, beta,
gamma, delta), exactly as printed.
"""

BASIS_ORDER = ["1", "S", "b1", "b2", "b3", "alpha", "beta", "gamma", "delta"]

# Eq. (11.5).  Left movers before "|", right movers after.  Group names:
# psi = psi^mu (complex), chi12/chi34/chi56 (complex), y1..y6, w1..w6 (real);
# yb1..yb6, wb1..wb6 (real right), psib1..5, etab1..3, phib1..8 (complex right).
BASIS_11_5 = {
    "1": "psi chi12 chi34 chi56 y1 y2 y3 y4 y5 y6 w1 w2 w3 w4 w5 w6 | "
         "yb1 yb2 yb3 yb4 yb5 yb6 wb1 wb2 wb3 wb4 wb5 wb6 "
         "psib1 psib2 psib3 psib4 psib5 etab1 etab2 etab3 "
         "phib1 phib2 phib3 phib4 phib5 phib6 phib7 phib8",
    "S": "psi chi12 chi34 chi56 |",
    "b1": "psi chi12 y3 y4 y5 y6 | yb3 yb4 yb5 yb6 psib1 psib2 psib3 psib4 psib5 etab1",
    "b2": "psi chi34 y1 y2 w5 w6 | yb1 yb2 wb5 wb6 psib1 psib2 psib3 psib4 psib5 etab2",
    "b3": "psi chi56 w1 w2 w3 w4 | wb1 wb2 wb3 wb4 psib1 psib2 psib3 psib4 psib5 etab3",
    "alpha": "y2 y4 w2 w4 | yb1 yb2 yb3 yb4 yb6 wb5 psib1 psib2 psib3 phib1 phib2 phib3 phib4",
    "beta": "y1 y5 w1 w5 | yb3 yb5 yb6 wb1 wb2 wb4 psib1 psib2 psib3 phib1 phib2 phib3 phib4",
    "gamma": "y3 y6 w3 w6 | yb1 wb2 wb3 wb4 wb5 wb6 psib1 psib2 psib3 phib1 phib2 phib3 phib4",
    "delta": "y1 y2 y3 y4 y5 y6 w1 w2 w3 w4 w5 w6 | yb2 yb4 yb5 wb1 wb3 wb6 "
             "psib1 psib2 psib3 phib1 phib2 phib7 phib8",
}

# Eq. (11.1): the first basis, before the Eq. (11.3)-(11.4) redefinition.
BASIS_11_1_ORDER = ["1", "S", "e24t", "e36t", "e15t", "b1", "b2", "b3", "z1", "alpha"]
BASIS_11_1 = {
    "1": BASIS_11_5["1"], "S": BASIS_11_5["S"],
    "e24t": "y2 y4 w2 w4 | yb2 yb4 wb2 wb4 phib4 phib5 phib6 phib7",
    "e36t": "y3 y6 w3 w6 | yb3 yb6 wb3 wb6 phib4 phib5 phib6 phib7",
    "e15t": "y1 y5 w1 w5 | yb1 yb5 wb1 wb5 phib4 phib5 phib6 phib7",
    "b1": BASIS_11_5["b1"], "b2": BASIS_11_5["b2"], "b3": BASIS_11_5["b3"],
    "z1": "| phib3 phib4 phib7 phib8",
    "alpha": BASIS_11_5["alpha"],
}

# The complexification printed (commented-out table, ExampleModelD.tex lines
# 93-113) and named in the text below Eq. (11.6): three left-left pairs,
# three right-right pairs (horizontal U(1)_{4,5,6}) and six left-right pairs.
PAIRS_LL = [("y3", "y6"), ("y1", "w5"), ("w2", "w4")]
PAIRS_RR = [("yb3", "yb6"), ("yb1", "wb5"), ("wb2", "wb4")]
PAIRS_LR = [("y4", "yb4"), ("y5", "yb5"), ("y2", "yb2"),
            ("w6", "wb6"), ("w1", "wb1"), ("w3", "wb3")]


def _m(rows):
    out = []
    for r in rows.strip().splitlines():
        out.append([int(t) for t in r.split()])
    assert len(out) == 9 and all(len(r) == 9 for r in out)
    return out


# Table 14, printed p. 49 (top to bottom).  "Lambda" is the printed
# "Vacuum Energy / M^4"; "Z" the printed truncated partition function as
# {(m, n): a_mn} for a_mn q^m qbar^n.
TABLE14 = [
    {"label": "T14-1", "Lambda": -0.0280, "freq": 3337, "C": _m("""
-1 1 -1 -1 1 1 -1 1 -1
1 1 -1 -1 1 1 1 -1 -1
-1 1 -1 -1 -1 -1 1 1 -1
-1 1 -1 -1 -1 -1 -1 1 1
1 -1 -1 -1 1 1 -1 -1 1
1 1 -1 -1 -1 -1 -1 1 1
-1 1 1 1 -1 -1 1 1 1
1 -1 -1 1 -1 1 1 -1 -1
-1 -1 1 -1 -1 1 1 -1 -1
"""), "Z": {("0", "0"): 296, ("0", "-1"): 2, ("1", "-1"): 24, ("1/2", "-1/2"): -32,
            ("1", "0"): 3552, ("1/2", "1/2"): -45568, ("-1/4", "3/4"): 10240,
            ("3/4", "3/4"): -20480, ("0", "1"): 183168, ("1", "1"): 2198016}},
    {"label": "T14-2", "Lambda": -0.0372, "freq": 3241, "C": _m("""
-1 1 1 1 1 1 1 1 1
1 1 1 -1 -1 -1 -1 1 1
1 -1 1 -1 -1 1 -1 1 -1
1 1 -1 1 -1 -1 1 -1 1
1 1 -1 -1 1 -1 -1 1 1
1 -1 1 -1 1 -1 -1 -1 -1
1 -1 -1 -1 -1 -1 -1 -1 -1
1 1 -1 -1 1 -1 -1 -1 1
1 1 1 -1 -1 -1 -1 1 1
"""), "Z": {("0", "0"): 296, ("0", "-1"): 2, ("1", "-1"): 56, ("1/2", "-1/2"): -64,
            ("1", "0"): 3168, ("1/4", "1/4"): 2048, ("-1/2", "1/2"): 128,
            ("1/2", "1/2"): -36864, ("-1/4", "3/4"): 7168, ("3/4", "3/4"): -407552,
            ("0", "1"): 152448, ("1", "1"): 1667584}},
    {"label": "T14-3", "Lambda": 0.0191, "freq": 1469, "C": _m("""
-1 1 1 -1 -1 1 1 1 1
1 1 -1 1 -1 1 1 1 1
1 1 1 -1 -1 1 1 -1 -1
-1 -1 -1 -1 -1 1 -1 -1 1
-1 1 -1 -1 -1 1 1 1 1
1 1 1 1 -1 -1 -1 -1 -1
1 1 1 1 1 -1 -1 -1 1
1 1 1 -1 1 -1 -1 -1 -1
1 1 1 -1 -1 -1 1 -1 1
"""), "Z": {("0", "0"): -24, ("0", "-1"): 2, ("1", "-1"): 56, ("1", "0"): -672,
            ("1/4", "1/4"): 2048, ("-1/2", "1/2"): 128, ("1/2", "1/2"): -24576,
            ("-1/4", "3/4"): 9216, ("3/4", "3/4"): -411648, ("0", "1"): 133248,
            ("1", "1"): 1437184}},
    {"label": "T14-4", "Lambda": -0.0653, "freq": 977, "C": _m("""
-1 1 -1 -1 -1 -1 -1 -1 -1
1 1 1 1 1 -1 -1 1 1
-1 -1 -1 -1 -1 -1 -1 1 1
-1 -1 -1 -1 -1 1 1 1 1
-1 -1 -1 -1 -1 1 -1 -1 1
-1 -1 -1 1 -1 1 -1 -1 -1
-1 -1 -1 -1 -1 -1 1 -1 1
-1 1 -1 1 -1 -1 -1 1 -1
-1 1 -1 -1 -1 -1 1 -1 -1
"""), "Z": {("0", "0"): 456, ("0", "-1"): 2, ("1", "-1"): 56, ("1/2", "-1/2"): -96,
            ("1", "0"): 5088, ("1/4", "1/4"): 2048, ("-1/2", "1/2"): 128,
            ("1/2", "1/2"): -43008, ("-1/4", "3/4"): 6144, ("3/4", "3/4"): -405504,
            ("0", "1"): 162048, ("1", "1"): 1782784}},
    {"label": "T14-5", "Lambda": -0.0580, "freq": 976, "C": _m("""
-1 -1 1 -1 -1 -1 -1 1 -1
-1 -1 1 1 -1 -1 1 1 -1
1 -1 1 -1 -1 1 1 -1 -1
-1 -1 -1 -1 -1 -1 1 -1 1
-1 1 -1 -1 -1 -1 -1 -1 -1
-1 -1 1 -1 1 1 -1 1 -1
-1 1 1 -1 -1 -1 1 1 1
1 1 1 -1 -1 1 1 -1 -1
-1 -1 1 -1 1 -1 1 -1 -1
"""), "Z": {("0", "0"): 456, ("0", "-1"): 2, ("1", "-1"): 24, ("1/2", "-1/2"): -64,
            ("1", "0"): 5472, ("1/2", "1/2"): -51712, ("-1/4", "3/4"): 9216,
            ("3/4", "3/4"): -18432, ("0", "1"): 192768, ("1", "1"): 2313216}},
]

# Sec. 11.3 "Example Model" matrix, Eq. (11.14), printed p. 48.
EXAMPLE_11_3 = _m("""
-1 1 1 1 1 1 1 1 1
1 1 1 -1 -1 -1 -1 1 1
1 -1 1 -1 -1 1 -1 1 -1
1 1 -1 1 -1 -1 1 -1 1
1 1 -1 -1 1 -1 -1 1 1
1 -1 1 -1 1 -1 -1 -1 -1
1 -1 -1 -1 -1 -1 -1 -1 -1
1 1 -1 -1 1 -1 -1 -1 1
1 1 1 -1 -1 -1 -1 1 1
""")

# Table 15 (triplet-free representatives), printed p. 50, with the printed
# truncated partition functions transcribed from the Table 15 LaTeX source.
TABLE15 = [
    {"label": "T15-1", "Lambda": -0.0280, "freq": 4262, "C": _m("""
-1 -1 -1 -1 -1 1 -1 -1 1
-1 -1 -1 1 1 1 -1 1 -1
-1 1 -1 -1 -1 -1 -1 -1 -1
-1 -1 -1 -1 -1 1 -1 1 -1
-1 -1 -1 -1 -1 -1 1 1 -1
1 1 -1 1 1 -1 1 1 1
-1 -1 -1 1 1 1 1 1 -1
-1 1 1 1 1 1 1 1 1
1 -1 1 1 1 1 -1 1 1
"""), "Z": {("0", "0"): 296, ("0", "-1"): 2, ("1", "-1"): 24, ("1/2", "-1/2"): -32,
            ("1", "0"): 3552, ("1/2", "1/2"): -45568, ("-1/4", "3/4"): 10240,
            ("3/4", "3/4"): -20480, ("0", "1"): 183168, ("1", "1"): 2198016}},
    {"label": "T15-2", "Lambda": -0.0372, "freq": 4288, "C": _m("""
-1 1 -1 -1 -1 1 -1 1 -1
1 1 -1 -1 1 -1 -1 1 1
-1 1 -1 -1 -1 -1 1 1 -1
-1 1 -1 -1 -1 -1 1 -1 1
-1 -1 -1 -1 -1 -1 -1 1 1
1 -1 -1 -1 1 -1 1 -1 1
-1 -1 1 -1 -1 1 1 1 -1
1 1 -1 -1 1 -1 1 -1 -1
-1 1 1 -1 -1 1 -1 -1 -1
"""), "Z": {("0", "0"): 296, ("0", "-1"): 2, ("1", "-1"): 56, ("1/2", "-1/2"): -64,
            ("1", "0"): 3168, ("1/4", "1/4"): 2048, ("-1/2", "1/2"): 128,
            ("1/2", "1/2"): -36864, ("-1/4", "3/4"): 7168, ("3/4", "3/4"): -407552,
            ("0", "1"): 152448, ("1", "1"): 1667584}},
    {"label": "T15-3", "Lambda": 0.0191, "freq": 1450, "C": _m("""
-1 -1 -1 1 1 1 1 -1 -1
-1 -1 -1 1 1 1 1 1 1
-1 1 -1 -1 -1 -1 -1 1 1
1 -1 -1 1 -1 1 1 -1 -1
1 -1 -1 -1 1 1 -1 -1 1
1 1 -1 1 -1 -1 1 1 -1
1 1 -1 -1 -1 1 -1 -1 1
-1 1 -1 -1 -1 1 -1 1 1
-1 1 -1 1 -1 -1 1 1 -1
"""), "Z": {("0", "0"): -24, ("0", "-1"): 2, ("1", "-1"): 56, ("1", "0"): -672,
            ("1/4", "1/4"): 2048, ("-1/2", "1/2"): 128, ("1/2", "1/2"): -24576,
            ("-1/4", "3/4"): 9216, ("3/4", "3/4"): -411648, ("0", "1"): 133248,
            ("1", "1"): 1437184}},
]
