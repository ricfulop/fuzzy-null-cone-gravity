"""X23B independent free-fermionic core (written by the X23B auditor; no 23B code).

Conventions follow arXiv:2604.07950v2 Sec. 2 and Appendix A:

* basis vectors are 0/1 boundary conditions on 64 real worldsheet fermions
  (20 left in light cone, 44 right);
* Lorentzian dot product u.v = (1/2)(sum_left u v - sum_right u v) over
  real fermions (complex fermion = two reals);
* GGSO phases obey C[a;a] = -exp(i pi a.a/4) C[a;1],
  C[a;b] = exp(i pi a.b/2) conj(C[b;a]) and C[a;b+c] = delta_a C[a;b] C[a;c];
* the one-loop projection is g_v |s> = delta_a conj(C[a;v]) |s>, Eq. (2.3),
  realised by the projector P_a = |Xi|^-1 sum_b delta_a C[a;b] g_b, where
  g_b = exp(i pi b.F) with integer fermion numbers: an NS oscillator of a
  complex fermion has F = +-1, the two Ramond vacua of a periodic complex
  fermion have F = 0 (charge +1/2) and F = -1 (charge -1/2) as in KLT/ABK,
  so g_b is a true representation of Xi; a real NS oscillator picks up
  (-1)^b; real Ramond zero modes form a Clifford block whose insertion trace
  is 2^(n/2) if b vanishes on it, else 0.  Unrefined traces equal the
  theta functions of Eq. (7.27), so the partition function is unchanged.

All GGSO phases are stored exactly as powers of i (integers mod 4).
"""
from fractions import Fraction as Fr
import itertools
import numpy as np

LEFT_REAL = (["psi_a", "psi_b"] + ["chi%d" % i for i in range(1, 7)]
             + ["y%d" % i for i in range(1, 7)] + ["w%d" % i for i in range(1, 7)])
RIGHT_REAL = (["yb%d" % i for i in range(1, 7)] + ["wb%d" % i for i in range(1, 7)]
              + ["psib%d_%s" % (k, s) for k in range(1, 6) for s in "ab"]
              + ["etab%d_%s" % (k, s) for k in range(1, 4) for s in "ab"]
              + ["phib%d_%s" % (k, s) for k in range(1, 9) for s in "ab"])
REALS = LEFT_REAL + RIGHT_REAL
NL = len(LEFT_REAL)
IDX = {n: i for i, n in enumerate(REALS)}
SIDE = np.array([1] * NL + [-1] * len(RIGHT_REAL), dtype=np.int64)
assert NL == 20 and len(RIGHT_REAL) == 44

GROUPS = {"psi": ["psi_a", "psi_b"], "chi12": ["chi1", "chi2"],
          "chi34": ["chi3", "chi4"], "chi56": ["chi5", "chi6"]}
for _k in range(1, 6):
    GROUPS["psib%d" % _k] = ["psib%d_a" % _k, "psib%d_b" % _k]
for _k in range(1, 4):
    GROUPS["etab%d" % _k] = ["etab%d_a" % _k, "etab%d_b" % _k]
for _k in range(1, 9):
    GROUPS["phib%d" % _k] = ["phib%d_a" % _k, "phib%d_b" % _k]

# standard complex units (always refined): name -> (side, real a, real b)
STANDARD_UNITS = [(g, 1 if GROUPS[g][0] in LEFT_REAL else -1, GROUPS[g][0], GROUPS[g][1])
                  for g in ["psi", "chi12", "chi34", "chi56"]
                  + ["psib%d" % k for k in range(1, 6)] + ["etab%d" % k for k in range(1, 4)]
                  + ["phib%d" % k for k in range(1, 9)]]


def parse(spec):
    """'left tokens | right tokens' -> 0/1 numpy vector over the 64 reals."""
    v = np.zeros(len(REALS), dtype=np.int64)
    left, right = spec.split("|")
    for side_tokens, allowed in ((left.split(), LEFT_REAL), (right.split(), RIGHT_REAL)):
        for t in side_tokens:
            names = GROUPS.get(t, [t])
            for n in names:
                if n not in allowed:
                    raise ValueError("fermion %s on wrong side or unknown" % n)
                if v[IDX[n]]:
                    raise ValueError("duplicate %s" % n)
                v[IDX[n]] = 1
    return v


def dot(u, v):
    """Lorentzian dot product as an exact Fraction."""
    p = u * v
    return Fr(int(p[:NL].sum()) - int(p[NL:].sum()), 2)


def popcount(x):
    return bin(x).count("1")


class Model:
    """A Z2 free-fermionic model: basis, GGSO matrix, the group Xi and C on Xi."""

    def __init__(self, basis_specs, order, C, extra_units=()):
        self.order = list(order)
        self.n = len(order)
        self.B = [parse(basis_specs[k]) for k in order]
        assert self.order[0] == "1" and int(self.B[0].sum()) == 64
        self.C = [list(r) for r in C]
        self.N = 1 << self.n
        X = np.zeros((self.N, len(REALS)), dtype=np.int64)
        for m in range(self.N):
            for k in range(self.n):
                if m >> k & 1:
                    X[m] ^= self.B[k]
        self.X = X
        # complex units refined in the spectrum (standard + model pairings)
        self.units = list(STANDARD_UNITS)
        for (a, b) in extra_units:
            sa = 1 if a in LEFT_REAL else -1
            sb = 1 if b in LEFT_REAL else -1
            assert sa == sb, "only same-side pairs are refined as complex units"
            self.units.append((a + b, sa, a, b))
        used = set()
        for (_, _, a, b) in self.units:
            used.add(IDX[a]); used.add(IDX[b])
            for v in self.B:
                assert v[IDX[a]] == v[IDX[b]], "pairing %s,%s broken by a basis vector" % (a, b)
        self.singles = [i for i in range(len(REALS)) if i not in used]
        self.unit_idx = np.array([IDX[a] for (_, _, a, _) in self.units])
        self.unit_side = np.array([s for (_, s, _, _) in self.units])
        self.psi = IDX["psi_a"]
        self._build_phases()

    # ---- exact phase algebra (powers of i) -------------------------------
    @staticmethod
    def _pm1_to_exp(c):
        if c == 1:
            return 0
        if c == -1:
            return 2
        raise ValueError("basis GGSO phases must be +-1 in a Z2 model")

    def delta_exp(self, m):
        return 2 * int(self.X[m][self.psi])

    def dotm(self, a, b):
        return dot(self.X[a], self.X[b])

    def _i_exp_of_dot_half(self, d):
        # exp(i pi d / 2) = i^d, d must be an integer
        if d.denominator != 1:
            raise ValueError("non-integer dot product %s" % d)
        return int(d) % 4

    def _build_phases(self):
        n, N = self.n, self.N
        cexp = [[self._pm1_to_exp(self.C[i][j]) for j in range(n)] for i in range(n)]
        dexp_b = [self.delta_exp(1 << i) for i in range(n)]
        # C[v_i; beta] for all beta
        Cvb = np.zeros((n, N), dtype=np.int64)
        for i in range(n):
            for m in range(N):
                k = popcount(m)
                e = dexp_b[i] * ((k - 1) % 2)  # delta^(k-1), delta^-1 = delta
                for j in range(n):
                    if m >> j & 1:
                        e += cexp[i][j]
                Cvb[i, m] = e % 4
        # C[alpha; v_i] = i^{alpha.v_i} conj(C[v_i; alpha])
        Cav = np.zeros((N, n), dtype=np.int64)
        for m in range(N):
            for i in range(n):
                d = self.dotm(m, 1 << i)
                Cav[m, i] = (self._i_exp_of_dot_half(d) - Cvb[i, m]) % 4
        # C[alpha; beta] = delta_alpha^(|beta|-1) prod_{j in beta} C[alpha; v_j]
        Cab = np.zeros((N, N), dtype=np.int64)
        pc = np.array([popcount(m) for m in range(N)])
        bits = np.array([[(m >> j) & 1 for j in range(n)] for m in range(N)], dtype=np.int64)
        for a in range(N):
            da = self.delta_exp(a)
            Cab[a] = (da * ((pc - 1) % 2) + bits @ Cav[a]) % 4
        self.Cexp = Cab
        self.bits = bits
        self.pc = pc

    # ---- modular-invariance checks ----------------------------------------
    def check_basis_rules(self):
        """ABK/KLT basis conditions; returns dict of failures (empty = PASS)."""
        fails = {}
        B, n = self.B, self.n
        for i in range(n):
            d = dot(B[i], B[i])
            if d.denominator != 1 or int(d) % 4:
                fails.setdefault("self_dot_mod4", []).append(self.order[i])
            # supercurrent: b(psi) = b(chi^I)+b(y^I)+b(w^I) mod 2 for I=1..6
            for I in range(1, 7):
                s = B[i][IDX["chi%d" % I]] + B[i][IDX["y%d" % I]] + B[i][IDX["w%d" % I]]
                if (s - B[i][IDX["psi_a"]]) % 2:
                    fails.setdefault("supercurrent", []).append((self.order[i], I))
            if B[i][IDX["psi_a"]] != B[i][IDX["psi_b"]]:
                fails.setdefault("psi_pair", []).append(self.order[i])
        for i in range(n):
            for j in range(i + 1, n):
                d = dot(B[i], B[j])
                if d.denominator != 1 or int(d) % 2:
                    fails.setdefault("pair_dot_mod2", []).append((self.order[i], self.order[j]))
        quad = 0
        for combo in itertools.combinations_with_replacement(range(n), 4):
            quad += 1
            p = B[combo[0]] * B[combo[1]] * B[combo[2]] * B[combo[3]]
            if int(p.sum()) % 2:
                fails.setdefault("fourfold_overlap", []).append(combo)
        # basis GGSO rules: diagonal and reciprocity
        for i in range(n):
            dii = dot(B[i], B[i])
            # C[v_i;v_i] = - i^{v_i.v_i/2} C[v_i;1]
            e_rhs = (2 + int(dii) // 2 + self._pm1_to_exp(self.C[i][0])) % 4
            if self._pm1_to_exp(self.C[i][i]) != e_rhs:
                fails.setdefault("ggso_diagonal", []).append(self.order[i])
            for j in range(n):
                if i == j:
                    continue
                d = dot(B[i], B[j])
                e_rhs = (int(d) - self._pm1_to_exp(self.C[j][i])) % 4
                if self._pm1_to_exp(self.C[i][j]) != e_rhs:
                    fails.setdefault("ggso_reciprocity", []).append((self.order[i], self.order[j]))
        self.n_fourfold = quad
        return fails

    def check_group_rules(self):
        """Verify the three phase rules on the whole of Xi x Xi (x Xi)."""
        N, X = self.N, self.X
        Lw = np.array([1] * NL + [-1] * (len(REALS) - NL), dtype=np.int64)
        G2 = (X * Lw) @ X.T  # = 2 * dot
        if np.any(G2 % 2):
            return {"nonint_dot": True}
        D = G2 // 2
        out = {}
        out["all_dots_even"] = bool(np.all(D % 2 == 0))
        out["all_self_dots_0mod4"] = bool(np.all(np.diag(D) % 4 == 0))
        C = self.Cexp
        recip = (C - (D - C.T)) % 4
        out["reciprocity_violations"] = int(np.count_nonzero(recip))
        one = 1  # mask of basis element "1" (first generator)
        diag = np.array([(2 + D[a, a] // 2 + C[a, one]) % 4 for a in range(N)])
        out["diagonal_violations"] = int(np.count_nonzero((np.diag(C) - diag) % 4))
        lin = 0
        idx = np.arange(N)
        for a in range(N):
            da = self.delta_exp(a)
            lhs = C[a][idx[:, None] ^ idx[None, :]]
            rhs = (da + C[a][:, None] + C[a][None, :]) % 4
            lin += int(np.count_nonzero((lhs - rhs) % 4))
        out["linearity_violations"] = lin
        out["distinct_elements"] = int(len({tuple(r) for r in X.tolist()}))
        return out

    # ---- sector data -------------------------------------------------------
    def sector_energies(self, a):
        v = self.X[a]
        nL = int(v[:NL].sum())
        nR = int(v[NL:].sum())
        return Fr(-1, 2) + Fr(nL, 16), Fr(-1) + Fr(nR, 16)

    def projector_weights(self, a):
        """w_b = delta_a C[a;b] * (Clifford block trace of g_b), b in Xi (complex)."""
        v = self.X[a]
        per_singles = [i for i in self.singles if v[i]]
        nb = len(per_singles)
        assert nb % 2 == 0
        if nb:
            blk = self.X[:, per_singles].sum(axis=1)
            bt = np.where(blk == 0, 2.0 ** (nb // 2), 0.0)
        else:
            bt = np.ones(self.N)
        ph = (1j) ** ((self.Cexp[a] + self.delta_exp(a)) % 4)
        return ph * bt, nb

    def modes(self, a):
        """Zero modes (per periodic unit) and level-1/2 oscillator modes of sector a.

        Returns (zero_units, osc_left, osc_right): zero_units = list of unit
        indices periodic in a; oscillators = list of dicts with keys
        'kind' ('unit'/'single'), 'index', 'Q', 'expvec' (int array over Xi).
        """
        v = self.X[a]
        N = self.N
        zero_units = []
        osc = {1: [], -1: []}
        for u, (name, s, ra, rb) in enumerate(self.units):
            bu = self.X[:, IDX[ra]]
            if v[IDX[ra]]:
                zero_units.append(u)
            else:
                for Q in (1, -1):
                    osc[s].append({"kind": "unit", "index": u, "name": name, "Q": Q,
                                   "expvec": (2 * bu) % 4})
        for i in self.singles:
            if not v[i]:
                s = 1 if i < NL else -1
                osc[s].append({"kind": "single", "index": i, "name": REALS[i], "Q": 0,
                               "expvec": (2 * self.X[:, i]) % 4})
        return zero_units, osc[1], osc[-1]

    def states(self, a, NLv, NRv):
        """Enumerate Fock configurations at oscillator levels (NLv, NRv) with
        NLv in {0, 1/2} and NRv in {0, 1/2, 1}; yield charge data and amplitude.

        Amplitude = number of surviving Clifford-block states for this
        configuration = |Xi|^-1 sum_b w_b * prod(phases) (must be a
        nonnegative integer)."""
        w, nb = self.projector_weights(a)
        zero_units, oL, oR = self.modes(a)
        N = self.N
        nu = len(self.units)
        # left oscillator choices
        if NLv == 0:
            left_choices = [()]
        elif NLv == Fr(1, 2):
            left_choices = [(o,) for o in oL]
        else:
            raise ValueError("unsupported left level")
        right_choices = []
        if NRv == 0:
            right_choices = [((), 0)]
        elif NRv == Fr(1, 2):
            right_choices = [((o,), 0) for o in oR]
        elif NRv == 1:
            for i in range(len(oR)):
                for j in range(i + 1, len(oR)):
                    o1, o2 = oR[i], oR[j]
                    if o1["kind"] == o2["kind"] == "unit" and o1["index"] == o2["index"] and o1["Q"] == o2["Q"]:
                        continue
                    right_choices.append(((o1, o2), 0))
            right_choices.append(((), +1))  # right boson alpha-tilde^{+}_{-1}
            right_choices.append(((), -1))
        else:
            raise ValueError("unsupported right level")
        # zero mode configurations
        zu = zero_units
        zexp = []
        for u in zu:
            bu = self.X[:, self.unit_idx[u]]
            # KLT/ABK fermion number of the degenerate Ramond vacua:
            # |+> has F = 0 (charge +1/2), |-> has F = -1 (charge -1/2);
            # exp(i pi b F) = 1 or (-1)^b.  (The theta-function phase
            # exp(i pi b/2) per periodic unit is a b-only factor that cancels
            # in Z because vartheta[1;1] = 0.)
            zexp.append({+1: np.zeros(N, dtype=np.int64), -1: (2 * bu) % 4})
        out = []
        signs = list(itertools.product((1, -1), repeat=len(zu)))
        # precompute zero-mode exponent vectors
        zvecs = []
        for sg in signs:
            e = np.zeros(N, dtype=np.int64)
            for k, u in enumerate(zu):
                e = e + zexp[k][sg[k]]
            zvecs.append(e % 4)
        phase_tab = np.array([1, 1j, -1, -1j])
        for lc in left_choices:
            for (rc, boson) in right_choices:
                base = np.zeros(N, dtype=np.int64)
                Qosc = np.zeros(nu, dtype=np.int64) * 0
                Qosc = [Fr(0)] * nu
                hel = 0
                for o in lc + rc:
                    base = base + o["expvec"]
                    if o["kind"] == "unit":
                        Qosc[o["index"]] += o["Q"]
                if boson:
                    hel += boson
                for zi, sg in enumerate(signs):
                    e = (base + zvecs[zi]) % 4
                    amp = (w * phase_tab[e]).sum() / N
                    Q = list(Qosc)
                    for k, u in enumerate(zu):
                        Q[u] = Q[u] + Fr(sg[k], 2)
                    out.append((lc, rc, boson, Q, amp))
        return out, nb


def survivors(model, a, NLv, NRv, tol=1e-9):
    """Return list of (Q tuple, helicity, multiplicity, description) of surviving states."""
    sts, nb = model.states(a, NLv, NRv)
    res = []
    upsi = [k for k, u in enumerate(model.units) if u[0] == "psi"][0]
    for (lc, rc, boson, Q, amp) in sts:
        if abs(amp.imag) > tol:
            raise RuntimeError("complex amplitude %s in sector %d" % (amp, a))
        r = amp.real
        k = int(round(r))
        if abs(r - k) > tol or k < 0:
            raise RuntimeError("non-integer or negative amplitude %s in sector %d" % (amp, a))
        if k == 0:
            continue
        hel = Q[upsi] + boson
        desc = "+".join(o["name"] + ("" if o["Q"] == 0 else ("+" if o["Q"] > 0 else "-")) for o in lc + rc)
        if boson:
            desc += "+dXbar%s" % ("+" if boson > 0 else "-")
        res.append((tuple(Q), hel, k, desc))
    return res
