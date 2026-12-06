"""Bounded SU(4)/SU(5) Lorentzian IKKT integral with independent volume draws.

Use time first, metric (-,+,...,+), and g^2=1. The nine symmetric real
spin matrices use the 24P Weyl basis (99925516); the temporal Weyl block
is I, with complementary block -I. For orthonormal Hermitian generators
the adjoint coefficients of -i[A,T] are real skew matrices. Spin-major
ordering fixes the Grassmann orientation. A common i in the fermion
matrix drops out since its Pfaffian picks up i**(8*(N*N-1)) = 1.

The estimands are ratios of finite integrals with weights Pf(M) exp(i S_b)
and exp(i S_b). Flat-volume draws over the two symmetric trace balls need
no gauge-fixing Jacobian. This pilot does not remove either cutoff.
"""
import numpy as np


SIZES = (4, 5)
# Each pair is (Tr A0^2/N maximum, sum_i Tr Ai^2/N maximum).
REGULATORS = ((0.5, 1.0), (1.0, 1.0))
METRIC = np.array([-1.0] + [1.0] * 9)


def generators(n):
    """Tr(T_a T_b) = delta_ab, in the 24P ordering."""
    basis = []
    for row in range(n):
        for col in range(row + 1, n):
            entry = np.zeros((n, n), dtype=complex)
            entry[row, col] = 1
            basis.extend([(entry + entry.T) / np.sqrt(2),
                          -1j * (entry - entry.T) / np.sqrt(2)])
    for k in range(1, n):
        diagonal = [1] * k + [-k] + [0] * (n - k - 1)
        basis.append(np.diag(diagonal) / np.sqrt(k * (k + 1)))
    return np.asarray(basis)


def weyl():
    pauli = [np.eye(2), np.array([[0, 1], [1, 0]]),
             np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
    words = [('2210', 1), ('2302', 1), ('3000', -1), ('2102', -1),
             ('2023', 1), ('1000', 1), ('2222', 1), ('2021', -1),
             ('2230', 1)]
    result = [np.eye(16)]
    for word, sign in words:
        block = np.array([[sign]])
        for letter in word:
            block = np.kron(block, pauli[int(letter)])
        result.append(block.real)
    return np.asarray(result)


def pf_skew(matrix):
    """Real pivoted Schur elimination returning (sign, log modulus)."""
    work = matrix.copy()
    sign, logabs = 1, 0.0
    for k in range(0, len(work), 2):
        partner = k + 1 + np.argmax(np.abs(work[k, k + 1:]))
        if work[k, partner] == 0:
            return 0, -np.inf
        if partner != k + 1:
            work[[k + 1, partner], k:] = work[[partner, k + 1], k:]
            work[k:, [k + 1, partner]] = work[k:, [partner, k + 1]]
            sign = -sign
        pivot = work[k, k + 1]
        sign *= 1 if pivot > 0 else -1
        logabs += np.log(abs(pivot))
        u = work[k, k + 2:] / pivot
        v = work[k + 1, k + 2:]
        work[k + 2:, k + 2:] += np.outer(v, u) - np.outer(u, v)
    return sign, float(logabs)


class Model:
    def __init__(self, n):
        self.basis = generators(n)
        commutators = self.basis[:, None] @ self.basis[None, :]
        commutators = commutators - commutators.swapaxes(0, 1)
        adjoint = np.einsum("kij,abji->akb", self.basis, commutators).imag
        self.adjoint = (adjoint - adjoint.swapaxes(1, 2)) / 2
        self.spin = weyl()

    def matrices(self, coefficients):
        return np.einsum("ma,aij->mij", coefficients, self.basis)

    def fermion(self, coefficients):
        adjoint = np.einsum("ma,abc->mbc", coefficients, self.adjoint)
        d = len(self.basis)
        return np.einsum("mij,mab->iajb", self.spin, adjoint).reshape(16 * d, 16 * d)


def bosonic_action(matrices):
    products = matrices[:, None] @ matrices[None, :]
    bracket = products - products.swapaxes(0, 1)
    norm2 = np.sum(abs(bracket) ** 2, axis=(2, 3))
    return float(METRIC @ norm2 @ METRIC / 4)


def uniform_ball(rng, shape, radius):
    direction = rng.standard_normal(shape)
    return direction * (radius * rng.random() ** (1 / direction.size)
                        / np.linalg.norm(direction))


def sample(rng, n, regulator):
    d = n * n - 1
    temporal, spatial = regulator
    time = uniform_ball(rng, (1, d), np.sqrt(n * temporal))
    space = uniform_ball(rng, (9, d), np.sqrt(n * spatial))
    return np.concatenate((time, space))


def spectral_windows(temporal):
    """Use the two lowest and two highest eigenvalues as disjoint clocks."""
    eigenvalues, vectors = np.linalg.eigh(temporal)
    scale = max(1.0, float(np.max(abs(eigenvalues))))
    for cut in {2, len(eigenvalues) - 2}:
        if eigenvalues[cut] - eigenvalues[cut - 1] <= 64 * np.finfo(float).eps * scale:
            raise FloatingPointError("unresolved temporal window boundary")
    frames = np.array([vectors[:, :2], vectors[:, -2:]])
    projectors = frames @ frames.conj().swapaxes(-1, -2)
    clock = np.array([eigenvalues[:2].mean(), eigenvalues[-2:].mean()])
    return frames, projectors, clock


def spatial_observables(spatial):
    width = spatial.shape[-1]
    inertia = np.einsum("iab,jba->ij", spatial, spatial).real / width
    quadrupole = inertia - np.eye(9) * np.trace(inertia) / 9
    inertia_eigenvalues = np.linalg.eigvalsh(inertia)[::-1]
    extent = inertia_eigenvalues.sum()
    gap = (inertia_eigenvalues[2] - inertia_eigenvalues[3]) / extent if extent > 0 else 0.0
    radial_eigenvalues = np.linalg.eigvalsh(np.sum(spatial @ spatial, axis=0))
    # Fraction outside the two strongest color directions in sum_i Ai^2.
    radial_extent = radial_eigenvalues.sum()
    tail = radial_eigenvalues[:-2].sum() / radial_extent if radial_extent > 0 else 0.0
    return quadrupole, np.array([gap, tail])


def observe(matrices):
    frames, projectors, clock = spectral_windows(matrices[0])
    early, late = [
        spatial_observables(frame.conj().T @ matrices[1:] @ frame)
        for frame in frames
    ]
    _, global_diagnostics = spatial_observables(matrices[1:])
    diagnostics = np.array([early[1][0], late[1][0], global_diagnostics[0],
                            global_diagnostics[1], clock[1] - clock[0]])
    return np.array([early[0], late[0]]), diagnostics, projectors


DIAGNOSTICS = (
    "early_inertia_gap_3_4_over_trace", "late_inertia_gap_3_4_over_trace",
    "global_inertia_gap_3_4_over_trace", "global_color_extent_outside_top_two",
    "time_centroid_separation",
)


def complex_json(value):
    return {"real": float(value.real), "imag": float(value.imag)}


def summarize(weights, quadrupoles, diagnostics, log_scale):
    """Complex weighted means and leave-one-draw-out connected error."""
    n = len(weights)
    denominator = weights.sum()
    abs_sum = np.abs(weights).sum()
    variance = np.sum(np.abs(weights - denominator / n) ** 2)
    stderr = np.sqrt(variance / (n * (n - 1)))
    snr = float(abs(denominator / n) / stderr) if stderr else None
    row = {
        "weight_log_scale": log_scale,
        "mean_scaled_weight": complex_json(denominator / n),
        "mean_scaled_weight_stderr": float(stderr),
        "average_phase": complex_json(denominator / abs_sum) if abs_sum else None,
        "absolute_weight_ess": float(abs_sum ** 2 / np.vdot(weights, weights).real)
        if abs_sum else 0.0,
        "weight_snr": snr,
        "connected_quadrupole": None,
        "connected_quadrupole_stderr": None,
        "weighted_diagnostics": None,
    }
    if not denominator:
        return row

    early, late = quadrupoles.transpose(1, 0, 2, 3).reshape(2, n, -1)
    cross = np.einsum("ni,ni->n", early, late)
    moments = np.column_stack((cross, early, late)) * weights[:, None]
    total = moments.sum(axis=0)

    split = 1 + early.shape[1]

    def connected(means):
        return means[..., 0] - np.sum(means[..., 1:split] * means[..., split:], axis=-1)

    row["connected_quadrupole"] = complex_json(connected(total / denominator))
    row["weighted_diagnostics"] = {
        label: complex_json(value)
        for label, value in zip(DIAGNOSTICS, weights @ diagnostics / denominator)
    }
    remaining = denominator - weights
    if np.all(remaining):
        leave_one_out = connected((total - moments) / remaining[:, None])
        errors = np.column_stack((leave_one_out.real, leave_one_out.imag))
        jackknife = np.sqrt((n - 1) / n * np.sum((errors - errors.mean(axis=0)) ** 2, axis=0))
        row["connected_quadrupole_stderr"] = {
            "real": float(jackknife[0]), "imag": float(jackknife[1]),
        }
    return row


def control_residual(model, coefficients):
    matrices = model.matrices(coefficients)
    fermion = model.fermion(coefficients)
    sign, logabs = pf_skew(fermion)
    n = matrices.shape[-1]
    row, col = np.indices((n, n))
    unitary = np.exp(2j * np.pi * row * col / n) / np.sqrt(n)
    rotated = unitary @ matrices @ unitary.conj().T
    rotated_x = np.einsum("aij,mji->ma", model.basis, rotated).real
    rotated_sign, rotated_logabs = pf_skew(model.fermion(rotated_x))
    q, diag, p = observe(matrices)
    rotated_q, rotated_diag, rotated_p = observe(rotated)

    direct_action = 0.0
    for mu in range(10):
        for nu in range(mu):
            a, b = matrices[[mu, nu]]
            commutator = a @ b - b @ a
            direct_action -= METRIC[mu] * METRIC[nu] * np.trace(commutator @ commutator).real / 2
    action = bosonic_action(matrices)
    residuals = {
        "fermion_skew": float(np.max(abs(fermion + fermion.T))),
        "pfaffian_sign_gauge": float(sign != rotated_sign or sign == 0),
        "pfaffian_logabs_gauge": abs(logabs - rotated_logabs) if sign and rotated_sign else 1.0,
        "projector_covariance": float(np.max(abs(rotated_p - unitary @ p @ unitary.conj().T))),
        "projector_orthogonality": float(np.max(abs(p[0] @ p[1]))),
        "quadrupole_gauge": float(np.max(abs(q - rotated_q))),
        "quadrupole_trace": float(np.max(abs(np.trace(q, axis1=1, axis2=2)))),
        "diagnostics_gauge": float(np.max(abs(diag - rotated_diag))),
        "action_gauge": abs(action - bosonic_action(rotated)),
        "action_commutator": abs(action - direct_action),
    }
    # Some LAPACK builds set floating-point flags while returning a valid log.
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        det_sign, det_logabs = np.linalg.slogdet(fermion)
    valid_det = sign and det_sign == 1 and np.isfinite(det_logabs)
    residuals["pfaffian_square"] = abs(2 * logabs - det_logabs) if valid_det else 1.0
    return residuals


def run(quick=False):
    draws = 4 if quick else 128
    rows = []
    for n in SIZES:
        model = Model(n)
        for regulator_index, regulator in enumerate(REGULATORS):
            rng = np.random.default_rng(np.random.SeedSequence([262, n, regulator_index]))
            coefficients = [sample(rng, n, regulator) for _ in range(draws)]
            control = control_residual(model, coefficients[0])
            signs, logs, phases, quadrupoles, diagnostics = [], [], [], [], []
            for x in coefficients:
                matrices = model.matrices(x)
                sign, logabs = pf_skew(model.fermion(x))
                q, diag, _ = observe(matrices)
                signs.append(sign)
                logs.append(logabs)
                phases.append(np.exp(1j * bosonic_action(matrices)))
                quadrupoles.append(q)
                diagnostics.append(diag)
            signs, logs, phases = map(np.asarray, (signs, logs, phases))
            quadrupoles, diagnostics = map(np.asarray, (quadrupoles, diagnostics))
            log_scale = float(np.max(logs)) if np.any(signs) else None
            magnitude = np.exp(logs - log_scale) if log_scale is not None else np.zeros(draws)
            rows.append({
                "size": n,
                "cutoffs": {"temporal": regulator[0], "spatial": regulator[1]},
                "draws": draws,
                "pfaffian_sign_counts": {str(s): int(np.sum(signs == s)) for s in (-1, 0, 1)},
                "fermionic": summarize(signs * magnitude * phases, quadrupoles, diagnostics, log_scale),
                "bosonic": summarize(phases, quadrupoles, diagnostics, 0.0),
                "controls": control,
            })
    snrs = [row[arm]["weight_snr"] for row in rows for arm in ("fermionic", "bosonic")]
    return {
        "sizes": list(SIZES),
        "signed_pfaffian": True,
        "bosonic_control": True,
        "two_regulators": True,
        "max_control_residual": max(value for row in rows for value in row["controls"].values()),
        "min_weight_snr": min(snrs) if all(snr is not None for snr in snrs) else None,
        "rows": rows,
        "scope": "Finite cutoffs and matrix sizes only. Quick mode is an interface check.",
        "pauli_rank_caveat": (
            "Rank-two temporal blocks cap local color rank at two by construction. "
            "The full-matrix color extent outside the top two is a diagnostic; "
            "a three-direction inertia gap alone cannot distinguish Pauli configurations."
        ),
    }
