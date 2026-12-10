"""Independent first-principles rebuild of finite real-q SL(2,C)_q algebra and exchange.

Zero imports from Wave 54. Uses per-magnetic-weight gauge reduction to real symmetric
tridiagonal matrices (scipy.linalg.eigh_tridiagonal), block-wise SVD operator norms
(scipy.linalg.svdvals), and direct triangular solves (scipy.linalg.solve_triangular).
"""

from itertools import product
import math

import numpy as np
from scipy.linalg import eigh_tridiagonal, solve_triangular, svdvals

SPINS = {"g": 2.0, "f": 0.5}
PROFILES = ("sharp", "friedrichs", "tukey", "fejer")


def svd_norm(mat):
    if mat.size == 0:
        return 0.0
    return float(svdvals(mat)[0])


def svd_gram_defect(mat):
    """Exact ||M^* M - I||_2 from singular values, with overflow-safe log10 fallback."""
    if mat.size == 0:
        return 0.0, float("-inf")
    s = svdvals(mat)
    smax = float(s[0])
    smin = float(s[-1])
    if smax > 1e150:
        return float("inf"), 2.0 * math.log10(smax)
    d = max(abs(smin * smin - 1.0), abs(smax * smax - 1.0))
    log10_d = math.log10(d) if d > 0.0 else float("-inf")
    return float(d), float(log10_d)


def q_number_ratio(z, h):
    """Evaluate [z]_q / z = sinh(h*z) / (z * sinh(h)) accurately near z*h = 0."""
    z = np.asarray(z, dtype=np.complex128)
    if h == 0.0:
        return np.ones_like(z)
    hz = h * z
    small = np.abs(hz) < 1e-4
    safe_hz = np.where(small, 1.0, hz)
    sinc_hyp = np.where(
        small,
        1.0 + (hz * hz) / 6.0 + (hz ** 4) / 120.0 + (hz ** 6) / 5040.0,
        np.sinh(safe_hz) / safe_hz,
    )
    return (h / math.sinh(h)) * sinc_hyp


def gn_link_coeff(j, s):
    """GN principal-series (rho=1) squared radial factor c_j(s)."""
    return (j * j - s * s) * (j * j + 1.0) / (j * j * (4.0 * j * j - 1.0))


def taper_weights(depth, profile):
    """Edge weights for the N-1 inter-shell links k = 1..N-1 (joining s+k-1 and s+k)."""
    k = np.arange(1, depth, dtype=np.float64)
    x = np.clip((depth - k) / 3.0, 0.0, 1.0)
    if profile == "sharp":
        return np.ones_like(x)
    if profile == "fejer":
        return x
    if profile == "tukey":
        return 0.5 * (1.0 - np.cos(math.pi * x))
    if profile == "friedrichs":
        out = np.empty_like(x)
        for idx, xv in enumerate(x):
            if xv <= 0.0:
                out[idx] = 0.0
            elif xv >= 1.0:
                out[idx] = 1.0
            else:
                a = math.exp(-1.0 / xv)
                b = math.exp(-1.0 / (1.0 - xv))
                out[idx] = a / (a + b)
        return out
    raise ValueError(f"unknown profile: {profile}")


class IndependentShell:
    """Sector-decomposed finite-shell real-q SL(2,C)_q representation."""

    def __init__(self, species, depth, area, profile):
        self.species = species
        self.s = float(SPINS[species])
        self.depth = int(depth)
        self.area = area
        self.profile = profile
        self.j_max = self.s + self.depth - 1.0
        self.h = 0.0 if area is None else -math.pi / (area / 4.0 + 2.0)

        two_j_max = int(round(2.0 * self.j_max))
        self.two_m_list = list(range(-two_j_max, two_j_max + 1, 2))
        links = taper_weights(self.depth, profile)

        self.j_grids = {}
        self.kz_vals = {}
        self.kz_vecs = {}
        self.kz_jbasis = {}

        # Diagonalize each magnetic weight sector via unitary gauge reduction to real tridiagonal.
        for tm in self.two_m_list:
            m = 0.5 * tm
            j0 = max(self.s, abs(m))
            count = int(round(self.j_max - j0)) + 1
            j_arr = j0 + np.arange(count, dtype=np.float64)
            self.j_grids[tm] = j_arr

            diag = (self.s * m) / (j_arr * (j_arr + 1.0))
            if count > 1:
                j_hi = j_arr[1:]
                link_idx = np.rint(j_hi - self.s).astype(int) - 1
                off = np.sqrt((j_hi * j_hi - m * m) * gn_link_coeff(j_hi, self.s)) * links[link_idx]
                vals, q_real = eigh_tridiagonal(diag, off)
            else:
                off = np.empty(0, dtype=np.float64)
                vals = diag.copy()
                q_real = np.ones((1, 1), dtype=np.float64)

            # Gauge D = diag((-i)^r) satisfies D^* Kz D = real symmetric tridiagonal(diag, +off).
            gauge = (-1j) ** np.arange(count)
            u_mat = gauge[:, None] * q_real
            self.kz_vals[tm] = vals
            self.kz_vecs[tm] = u_mat

            kz_mat = np.diag(diag.astype(np.complex128))
            if count > 1:
                idx = np.arange(count - 1)
                kz_mat[idx, idx + 1] = 1j * off
                kz_mat[idx + 1, idx] = -1j * off
            self.kz_jbasis[tm] = kz_mat

        # Build L_+ and K_+ = [K_z, L_+] per adjacent magnetic weight pair tm -> tm + 2.
        self.lp_j = {}
        self.kp_j = {}
        for tm in self.two_m_list[:-1]:
            tm_next = tm + 2
            m = 0.5 * tm
            j_src = self.j_grids[tm]
            j_dst = self.j_grids[tm_next]
            dst_map = {int(round(2.0 * jv)): i for i, jv in enumerate(j_dst)}
            lp = np.zeros((len(j_dst), len(j_src)), dtype=np.float64)
            for col, jv in enumerate(j_src):
                key = int(round(2.0 * jv))
                if key in dst_map:
                    lp[dst_map[key], col] = math.sqrt((jv - m) * (jv + m + 1.0))
            self.lp_j[tm] = lp
            self.kp_j[tm] = self.kz_jbasis[tm_next] @ lp - lp @ self.kz_jbasis[tm]

        # Build deformed chiral generators (A: sigma=+1, B: sigma=-1) in the K_z eigenbasis.
        self.chiral = {
            "A": self._build_chiral(+1.0),
            "B": self._build_chiral(-1.0),
        }

    def _build_chiral(self, sigma):
        cartan = {}
        e_eig = {}
        f_eig = {}
        l_param = 0.5 * (self.s + 1j * sigma - 1.0)
        phi_map = {}

        for tm in self.two_m_list:
            m = 0.5 * tm
            z = 0.5 * (m + 1j * sigma * self.kz_vals[tm])
            cartan[tm] = z
            if self.h != 0.0:
                phi_map[tm] = np.sqrt(
                    q_number_ratio(l_param - z, self.h) * q_number_ratio(l_param + z + 1.0, self.h)
                )
            else:
                phi_map[tm] = np.ones_like(z)

        for tm in self.two_m_list[:-1]:
            tm_next = tm + 2
            u_src = self.kz_vecs[tm]
            u_dst = self.kz_vecs[tm_next]
            lp = self.lp_j[tm]
            kp = self.kp_j[tm]
            e0 = 0.5 * (lp + 1j * sigma * kp)
            f0 = 0.5 * (lp.T + 1j * sigma * kp.conj().T)
            phi_src = phi_map[tm]
            e_eig[tm] = (u_dst.conj().T @ e0 @ u_src) * phi_src[None, :]
            f_eig[tm_next] = phi_src[:, None] * (u_src.conj().T @ f0 @ u_dst)

        return {"Z": cartan, "E": e_eig, "F": f_eig}

    def jbasis_ladder(self, sector, kind, tm):
        """Return E (tm -> tm+2) or F (tm -> tm-2) transformed back to |j,m> basis."""
        block = self.chiral[sector][kind][tm]
        tm_dst = tm + 2 if kind == "E" else tm - 2
        return self.kz_vecs[tm_dst] @ block @ self.kz_vecs[tm].conj().T

    def commutator_and_band_metrics(self):
        """Compute cross [E_A, F_B], boost [K_x, K_y] + i L_z, and |K_z|<=1 band metrics."""
        ea_j = {tm: self.jbasis_ladder("A", "E", tm) for tm in self.two_m_list[:-1]}
        eb_j = {tm: self.jbasis_ladder("B", "E", tm) for tm in self.two_m_list[:-1]}
        fa_j = {tm: self.jbasis_ladder("A", "F", tm) for tm in self.two_m_list[1:]}
        fb_j = {tm: self.jbasis_ladder("B", "F", tm) for tm in self.two_m_list[1:]}

        kp_h = {tm: (ea_j[tm] - eb_j[tm]) / 1j for tm in self.two_m_list[:-1]}
        km_h = {tm: (fa_j[tm] - fb_j[tm]) / 1j for tm in self.two_m_list[1:]}

        def empty_summary():
            return {
                "fixed_input": 0.0,
                "interior_inputs": 0.0,
                "edge_outputs": 0.0,
                "interior_outputs": 0.0,
                "edge_from_interior": 0.0,
                "full": 0.0,
            }

        cross_sum = empty_summary()
        boost_sum = empty_summary()
        edge_id_res = 0.0
        cross_top_diag = 0.0
        spec = {
            "cross_spectral_band": 0.0,
            "boost_spectral_band": 0.0,
            "spectral_top_shell_overlap": 0.0,
            "spectral_rank": 0,
        }

        j_cut = self.s + self.depth - 4.0
        c_top = gn_link_coeff(self.j_max + 1.0, self.s)

        for tm in self.two_m_list:
            m = 0.5 * tm
            j_arr = self.j_grids[tm]
            n = len(j_arr)
            cross_blk = np.zeros((n, n), dtype=np.complex128)
            boost_blk = 1j * m * np.eye(n, dtype=np.complex128)

            if tm - 2 in ea_j:
                cross_blk += ea_j[tm - 2] @ fb_j[tm]
                boost_blk += 0.5j * (kp_h[tm - 2] @ km_h[tm])
            if tm + 2 in fb_j:
                cross_blk -= fb_j[tm + 2] @ ea_j[tm]
                boost_blk -= 0.5j * (km_h[tm + 2] @ kp_h[tm])

            seed = j_arr == self.s
            inside = j_arr <= j_cut
            edge = ~inside
            all_idx = np.ones(n, dtype=bool)

            for blk, target in ((cross_blk, cross_sum), (boost_blk, boost_sum)):
                target["fixed_input"] = max(target["fixed_input"], svd_norm(blk[:, seed]))
                target["interior_inputs"] = max(target["interior_inputs"], svd_norm(blk[:, inside]))
                target["edge_outputs"] = max(target["edge_outputs"], svd_norm(blk[edge, :]))
                target["interior_outputs"] = max(target["interior_outputs"], svd_norm(blk[inside, :]))
                target["edge_from_interior"] = max(
                    target["edge_from_interior"], svd_norm(blk[np.ix_(edge, inside)])
                )
                target["full"] = max(target["full"], svd_norm(blk))

            classical_diag = np.where(
                j_arr == self.j_max, 1j * (2.0 * self.j_max + 3.0) * c_top * m, 0.0
            )
            edge_id_res = max(edge_id_res, float(np.max(np.abs(boost_blk - np.diag(classical_diag)))))
            if tm == self.two_m_list[-1]:
                cross_top_diag = float(abs(cross_blk[-1, -1]))

            # |K_z| <= 1 spectral projection in sector tm
            vals = self.kz_vals[tm]
            vecs = self.kz_vecs[tm]
            band = vecs[:, np.abs(vals) <= 1.0]
            if band.shape[1] > 0:
                spec["spectral_rank"] += int(band.shape[1])
                spec["cross_spectral_band"] = max(
                    spec["cross_spectral_band"], svd_norm(cross_blk @ band)
                )
                spec["boost_spectral_band"] = max(
                    spec["boost_spectral_band"], svd_norm(boost_blk @ band)
                )
                top_mask = j_arr == self.j_max
                if np.any(top_mask):
                    spec["spectral_top_shell_overlap"] = max(
                        spec["spectral_top_shell_overlap"], svd_norm(band[top_mask, :])
                    )

        algebra_out = {
            "cross": cross_sum,
            "boost": boost_sum,
            "cross_top_diagonal": cross_top_diag,
            "edge_identity_residual": edge_id_res,
        }
        return algebra_out, spec


class TriangularChiralFactor:
    """Independent Drinfeld-Jimbo chiral R-matrix factor in the K_z eigenbasis."""

    def __init__(self, left: IndependentShell, right: IndependentShell, sector: str, swapped: bool):
        self.h = left.h
        self.swapped = swapped
        self.step = -2 if swapped else 2
        self.zl = left.chiral[sector]["Z"]
        self.zr = right.chiral[sector]["Z"]

        span_l = (left.two_m_list[-1] - left.two_m_list[0]) // 2
        span_r = (right.two_m_list[-1] - right.two_m_list[0]) // 2
        self.max_order = min(span_l, span_r)

        # Series coefficients c_n = q^{n(n-1)/2} (q - q^{-1})^n / [n]_q!
        self.coeffs = [1.0]
        if self.h != 0.0:
            sh = math.sinh(self.h)
            for n in range(1, self.max_order + 1):
                qn = math.sinh(self.h * n) / sh
                self.coeffs.append(self.coeffs[-1] * math.exp(self.h * (n - 1)) * (2.0 * sh) / qn)
        else:
            self.coeffs.extend([0.0] * self.max_order)

        op_l = left.chiral[sector]["F" if swapped else "E"]
        op_r = right.chiral[sector]["E" if swapped else "F"]
        self.pow_l = self._build_powers(self.zl, op_l, self.step, raising=not swapped)
        self.pow_r = self._build_powers(self.zr, op_r, -self.step, raising=swapped)

    def _build_powers(self, z_map, step_ops, step, raising):
        out = {}
        for tm, z_vec in z_map.items():
            cur = np.eye(len(z_vec), dtype=np.complex128)
            for n in range(1, self.max_order + 1):
                src_edge = tm + (n - 1) * step
                if src_edge not in step_ops:
                    break
                cur = step_ops[src_edge] @ cur
                dst = src_edge + step
                if raising:
                    phase = np.exp(self.h * n * z_map[dst])
                    out[(tm, n)] = phase[:, None] * cur
                else:
                    phase = np.exp(-self.h * n * z_map[tm])
                    out[(tm, n)] = cur * phase[None, :]
        return out

    def diag_phase(self, total, tm):
        return np.exp(2.0 * self.h * np.outer(self.zl[tm], self.zr[total - tm]))

    def build_dense(self, total, tm_list):
        """Construct dense triangular block matrix in ascending tm_list order."""
        sizes = [len(self.zl[tm]) * len(self.zr[total - tm]) for tm in tm_list]
        offsets = np.cumsum([0] + sizes)
        dim = int(offsets[-1])
        mat = np.zeros((dim, dim), dtype=np.complex128)
        pos = {tm: idx for idx, tm in enumerate(tm_list)}

        for idx, tm in enumerate(tm_list):
            sl_src = slice(offsets[idx], offsets[idx + 1])
            d_src = self.diag_phase(total, tm).ravel()
            mat[sl_src, sl_src] = np.diag(d_src)
            for n in range(1, self.max_order + 1):
                tm_dst = tm + n * self.step
                if tm_dst not in pos:
                    break
                jdx = pos[tm_dst]
                sl_dst = slice(offsets[jdx], offsets[jdx + 1])
                d_dst = self.diag_phase(total, tm_dst).ravel()
                kron_blk = np.kron(self.pow_l[(tm, n)], self.pow_r[(total - tm, n)])
                mat[sl_dst, sl_src] = (self.coeffs[n] * d_dst)[:, None] * kron_blk
        return mat, offsets

    def apply_block(self, total, state, *, inverse=False, adjoint=False):
        """Matrix-free triangular forward/back-substitution on weight-dict state."""
        sgn = -1 if adjoint else 1
        # Order sources so every target lies strictly ahead of source.
        traverse = sorted(state.keys(), reverse=(sgn * self.step < 0))
        d_map = {
            tm: self.diag_phase(total, tm).conj() if adjoint else self.diag_phase(total, tm)
            for tm in state
        }
        diag_first = inverse != adjoint
        res = {
            tm: (arr / d_map[tm] if inverse else arr * d_map[tm]) if diag_first else arr.copy()
            for tm, arr in state.items()
        }
        sign_coeff = -1.0 if inverse else 1.0
        for src in traverse:
            x = res[src] if inverse else (state[src] * d_map[src] if diag_first else state[src])
            for n in range(1, self.max_order + 1):
                dst = src + sgn * n * self.step
                if dst not in res:
                    break
                key_tm = dst if adjoint else src
                al = self.pow_l[(key_tm, n)]
                ar = self.pow_r[(total - key_tm, n)]
                if adjoint:
                    al = al.conj().T
                    ar = ar.conj().T
                res[dst] = res[dst] + sign_coeff * self.coeffs[n] * (al @ x @ ar.T)
        if not diag_first:
            res = {tm: (arr / d_map[tm] if inverse else arr * d_map[tm]) for tm, arr in res.items()}
        return res

    def series_log_bounds(self):
        """Analytic nilpotent upper bounds on log||S|| and log||S^-1|| and diagonal phase."""
        max_l = max(float(np.max(np.abs(v))) for v in self.zl.values())
        max_r = max(float(np.max(np.abs(v))) for v in self.zr.values())
        phase = 2.0 * abs(self.h) * max_l * max_r

        eta = 0.0
        for n in range(1, self.max_order + 1):
            c = abs(self.coeffs[n])
            if c == 0.0:
                continue
            nl = max((svd_norm(m) for (_, k), m in self.pow_l.items() if k == n), default=0.0)
            nr = max((svd_norm(m) for (_, k), m in self.pow_r.items() if k == n), default=0.0)
            eta += c * nl * nr
        if eta == 0.0:
            return phase, 0.0, 0.0
        log_fwd = math.log1p(eta)
        exps = np.arange(self.max_order + 1, dtype=np.float64) * math.log(eta)
        log_inv = float(np.logaddexp.reduce(exps))
        return phase, log_fwd, log_inv


class IndependentPairExchange:
    """Pair exchange operator R = R_A (R_{B,21})^{-1} via triangular solves."""

    def __init__(self, left: IndependentShell, right: IndependentShell):
        self.left = left
        self.right = right
        self.ra = TriangularChiralFactor(left, right, "A", swapped=False)
        self.rb = TriangularChiralFactor(left, right, "B", swapped=True)
        self.totals = sorted(
            {a + b for a in left.two_m_list for b in right.two_m_list}
        )
        self._dense_cache = {}

    def weights_for_total(self, total):
        rset = set(self.right.two_m_list)
        return [tm for tm in self.left.two_m_list if (total - tm) in rset]

    def dense_block(self, total):
        if total not in self._dense_cache:
            tms = self.weights_for_total(total)
            ma, offsets = self.ra.build_dense(total, tms)
            mb, _ = self.rb.build_dense(total, tms)
            # mb has step=-2, so in ascending tm order mb is strictly upper triangular;
            # thus mb.T is lower triangular and R = ma @ inv(mb) = solve(mb.T, ma.T).T.
            r_mat = solve_triangular(mb.T, ma.T, lower=True).T
            layout = {}
            for i, tm in enumerate(tms):
                nl = len(self.left.j_grids[tm])
                nr = len(self.right.j_grids[total - tm])
                layout[tm] = (nl, nr, slice(int(offsets[i]), int(offsets[i + 1])))
            self._dense_cache[total] = (r_mat, layout)
        return self._dense_cache[total]

    def fixed_seed_witness(self):
        tm_l = int(round(2.0 * self.left.s))
        tm_r = int(round(2.0 * self.right.s))
        total = tm_l + tm_r
        tms = self.weights_for_total(total)
        state = {
            tm: np.zeros((len(self.left.j_grids[tm]), len(self.right.j_grids[total - tm])), np.complex128)
            for tm in tms
        }
        # Lowest compact type j=s is row 0 of kz_vecs[2s]; in eigenbasis its coords are U[0, :].conj()
        vl = self.left.kz_vecs[tm_l][0, :].conj()
        vr = self.right.kz_vecs[tm_r][0, :].conj()
        state[tm_l] = np.outer(vl, vr)

        y = self.ra.apply_block(total, self.rb.apply_block(total, state, inverse=True))
        gram = self.rb.apply_block(
            total,
            self.ra.apply_block(total, y, adjoint=True),
            inverse=True,
            adjoint=True,
        )
        col_err = math.sqrt(sum(float(np.linalg.norm(gram[tm] - state[tm]) ** 2) for tm in tms))
        norm_shift = abs(sum(float(np.linalg.norm(arr) ** 2) for arr in y.values()) - 1.0)
        return {"fixed_gram_column": col_err, "fixed_norm_shift": norm_shift}

    def full_pair_metrics(self):
        """Exact full-space, lowest-type, and growing-interior Gram norms (used at N<=8)."""
        full = 0.0
        lowest = 0.0
        growing = 0.0
        stop_low_l = self.left.s + 1.0
        stop_low_r = self.right.s + 1.0
        stop_grow_l = self.left.s + self.left.depth - 3.0
        stop_grow_r = self.right.s + self.right.depth - 3.0

        for total in self.totals:
            r_mat, layout = self.dense_block(total)
            d_val, _ = svd_gram_defect(r_mat)
            full = max(full, d_val)
            delta = r_mat.conj().T @ r_mat - np.eye(len(r_mat), dtype=np.complex128)

            for kind, sl_cut, sr_cut in (
                ("lowest", stop_low_l, stop_low_r),
                ("growing", stop_grow_l, stop_grow_r),
            ):
                cols = []
                for tm, (_, _, sl) in layout.items():
                    ml = self.left.j_grids[tm] < sl_cut
                    mr = self.right.j_grids[total - tm] < sr_cut
                    if np.any(ml) and np.any(mr):
                        vl = self.left.kz_vecs[tm][ml, :].conj().T
                        vr = self.right.kz_vecs[total - tm][mr, :].conj().T
                        cols.append(delta[:, sl] @ np.kron(vl, vr))
                val = svd_norm(np.concatenate(cols, axis=1)) if cols else 0.0
                if kind == "lowest":
                    lowest = max(lowest, val)
                else:
                    growing = max(growing, val)
        return {"full_gram": full, "lowest_type_gram": lowest, "growing_interior_gram": growing}

    def analytic_log_bounds(self):
        pa, af, ai = self.ra.series_log_bounds()
        pb, bf, bi = self.rb.series_log_bounds()
        return pa + pb + af + bi, pa + pb + bf + ai


def _near_stretched_basis(shells, total):
    max_tms = [sh.two_m_list[-1] for sh in shells]
    deficit = sum(max_tms) - total
    per_site = [
        [
            (tm, k)
            for tm in sh.two_m_list
            if (hi - tm) <= deficit
            for k in range(len(sh.j_grids[tm]))
        ]
        for hi, sh in zip(max_tms, shells)
    ]
    return [st for st in product(*per_site) if sum(tm for tm, _ in st) == total]


def triple_edge_braid_matrix(word, shells, pairs, deficit):
    """Exact 0-1-0 braid matrix in the near-stretched total-weight sector M_max - 2*deficit."""
    names = list(word)
    total = sum(shells[x].two_m_list[-1] for x in names) - 2 * deficit
    cur_basis = _near_stretched_basis([shells[x] for x in names], total)
    mat = np.eye(len(cur_basis), dtype=np.complex128)

    for pos in (0, 1, 0):
        a, b = names[pos], names[pos + 1]
        names[pos], names[pos + 1] = b, a
        nxt_basis = _near_stretched_basis([shells[x] for x in names], total)
        nxt_idx = {st: i for i, st in enumerate(nxt_basis)}
        step_mat = np.zeros((len(nxt_basis), len(cur_basis)), dtype=np.complex128)

        for col, st in enumerate(cur_basis):
            (tma, ia), (tmb, ib) = st[pos], st[pos + 1]
            r_mat, layout = pairs[a + b].dense_block(tma + tmb)
            _, nb, sl_src = layout[tma]
            src_col = sl_src.start + ia * nb + ib
            for tm_out, (na_out, nb_out, sl_dst) in layout.items():
                blk = r_mat[sl_dst, src_col].reshape(na_out, nb_out)
                tm_right = tma + tmb - tm_out
                for r_i in range(na_out):
                    for r_j in range(nb_out):
                        # Pair flip swaps (a,b) -> (b,a)
                        target_st = (*st[:pos], (tm_right, r_j), (tm_out, r_i), *st[pos + 2 :])
                        step_mat[nxt_idx[target_st], col] = blk[r_i, r_j]
        mat = step_mat @ mat
        cur_basis = nxt_basis
    return mat


def _apply_full_pair_tensor(tensor, pos, pair, *, adjoint_flipped=False):
    """Apply pair (or its flipped adjoint) on sites (pos, pos+1) of a 3-site state tensor."""
    moved = np.moveaxis(tensor, (pos, pos + 1), (0, 1))
    sh_l = pair.right if adjoint_flipped else pair.left
    sh_r = pair.left if adjoint_flipped else pair.right
    idx_l = {}
    off_l = 0
    for tm in sh_l.two_m_list:
        n = len(sh_l.j_grids[tm])
        idx_l[tm] = slice(off_l, off_l + n)
        off_l += n
    idx_r = {}
    off_r = 0
    for tm in sh_r.two_m_list:
        n = len(sh_r.j_grids[tm])
        idx_r[tm] = slice(off_r, off_r + n)
        off_r += n

    out = np.zeros_like(moved)
    for total in pair.totals:
        r_mat, layout = pair.dense_block(total)
        if adjoint_flipped:
            # Flip indices inside each (tm, total-tm) block so matrix acts on swapped order
            perm = np.concatenate([
                np.arange(sl.start, sl.stop).reshape(nl, nr).T.ravel()
                for nl, nr, sl in layout.values()
            ])
            op = r_mat.conj().T[np.ix_(perm, perm)]
            eff_layout = {total - tm: (nr, nl, sl) for tm, (nl, nr, sl) in layout.items()}
        else:
            op = r_mat
            eff_layout = layout

        chunks = []
        order_items = list(eff_layout.items())
        for tm, (nl, nr, _) in order_items:
            sub = moved[idx_l[tm], idx_r[total - tm], :]
            chunks.append(sub.reshape(nl * nr, -1))
        vec_in = np.concatenate(chunks, axis=0)
        vec_out = op @ vec_in
        for tm, (nl, nr, sl) in order_items:
            out[idx_l[tm], idx_r[total - tm], :] = vec_out[sl].reshape(nl, nr, -1)
    # Flip sites 0 and 1
    out = out.swapaxes(0, 1)
    return np.moveaxis(out, (0, 1), (pos, pos + 1))


def triple_seed_gram_witness(word, shells, pairs, *, edge=False):
    """Exact full-output Gram column ||(B^* B - I) |seed>||_2 for triple braid 010 (N<=8)."""
    vecs = []
    for ch in word:
        sh = shells[ch]
        dim = sum(len(sh.j_grids[tm]) for tm in sh.two_m_list)
        v = np.zeros(dim, dtype=np.complex128)
        target_tm = sh.two_m_list[-1] - 2 if edge else int(round(2.0 * sh.s))
        off = 0
        for tm in sh.two_m_list:
            n = len(sh.j_grids[tm])
            if tm == target_tm:
                v[off : off + n] = sh.kz_vecs[tm][-1 if edge else 0, :].conj()
                break
            off += n
        vecs.append(v)

    init = np.einsum("i,j,k->ijk", *vecs)
    cur = init
    names = list(word)
    for pos in (0, 1, 0):
        a, b = names[pos], names[pos + 1]
        cur = _apply_full_pair_tensor(cur, pos, pairs[a + b], adjoint_flipped=False)
        names[pos], names[pos + 1] = b, a
    norm_shift = abs(float(np.linalg.norm(cur) ** 2) - 1.0)
    for pos in (0, 1, 0):
        b, a = names[pos], names[pos + 1]
        cur = _apply_full_pair_tensor(cur, pos, pairs[a + b], adjoint_flipped=True)
        names[pos], names[pos + 1] = a, b
    gram_err = float(np.linalg.norm(cur - init))
    return gram_err, norm_shift


def evaluate_cell(area, depth, profile, *, include_full_n8=True):
    """Evaluate all independent Probe 2 observables for one (area, depth, profile) cell."""
    shells = {ch: IndependentShell(ch, depth, area, profile) for ch in ("g", "f")}
    alg_out = {}
    spec_out = {}
    for ch, sh in shells.items():
        alg_out[ch], spec_out[ch] = sh.commutator_and_band_metrics()

    pairs = {
        a + b: IndependentPairExchange(shells[a], shells[b])
        for a, b in product("gf", repeat=2)
    }
    bounds = {k: p.analytic_log_bounds() for k, p in pairs.items()}

    exch_out = {}
    for word in ("gg", "gf", "ff"):
        p = pairs[word]
        row = p.fixed_seed_witness()
        edge_d = 0.0
        edge_log10 = float("-inf")
        for tot in p.totals[-4:]:
            d_val, l10 = svd_gram_defect(p.dense_block(tot)[0])
            if l10 > edge_log10:
                edge_log10 = l10
                edge_d = d_val
        row["edge_block_lower_bound"] = edge_d if math.isfinite(edge_d) else None
        row["edge_block_log10"] = edge_log10 if math.isfinite(edge_log10) else None

        ln, linv = bounds[word]
        row["full_gram_upper_log1p"] = float(max(2.0 * ln, math.log1p(-math.expm1(-2.0 * linv))))

        if include_full_n8 and depth <= 8:
            row.update(p.full_pair_metrics())
        exch_out[word] = row

    for word in ("ggg", "ggf", "gff"):
        a, b, c = word
        edge_d = 0.0
        edge_log10 = float("-inf")
        for deficit in (1, 2, 3):
            bmat = triple_edge_braid_matrix(word, shells, pairs, deficit)
            d_val, l10 = svd_gram_defect(bmat)
            if l10 > edge_log10:
                edge_log10 = l10
                edge_d = d_val
        ln = sum(bounds[k][0] for k in (a + b, a + c, b + c))
        linv = sum(bounds[k][1] for k in (a + b, a + c, b + c))
        row = {
            "edge_block_lower_bound": edge_d if math.isfinite(edge_d) else None,
            "edge_block_log10": edge_log10 if math.isfinite(edge_log10) else None,
            "full_gram_upper_log1p": float(max(2.0 * ln, math.log1p(-math.expm1(-2.0 * linv)))),
        }
        if include_full_n8 and depth <= 8:
            low_gram, low_shift = triple_seed_gram_witness(word, shells, pairs, edge=False)
            edge_gram, _ = triple_seed_gram_witness(word, shells, pairs, edge=True)
            row["lowest_type_seed_gram"] = low_gram
            row["fixed_norm_shift"] = low_shift
            row["edge_seed_gram"] = edge_gram
        exch_out[word] = row

    return {
        "area": area,
        "depth": depth,
        "profile": profile,
        "algebra": alg_out,
        "spectral_bands": spec_out,
        "exchange": exch_out,
    }


def evaluate_classical(depths):
    out = {}
    for d in depths:
        out[str(d)] = {}
        for ch in ("g", "f"):
            alg, spec = IndependentShell(ch, d, None, "sharp").commutator_and_band_metrics()
            out[str(d)][ch] = {"algebra": alg, "spectral_bands": spec}
    return out
