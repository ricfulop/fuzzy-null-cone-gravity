"""Search for dual vectors, then verify over exact binary rationals from main."""
from fractions import Fraction as F
import json

import clarabel
import numpy as np
from scipy import sparse

from attack1_probe import HERE, primal, system


def exact_vector(value):
    return [F(float(entry)) for entry in value]


def exact_dual(ctx, sc, psd, sign, fixed, vector, bound=False):
    """Verify y·B(x) >= y·target would contradict the indicated case."""
    y = [entry if isinstance(entry, F) else F(float(entry)) for entry in vector]
    free = exact_vector(ctx["v_f0_f"])
    pivot = max(range(len(free)), key=lambda i: abs(free[i]))
    y[pivot] -= sum(a * b for a, b in zip(y, free)) / free[pivot]

    def apply(row):
        return sum(y[i] * F(float(entry)) for i, entry in enumerate(row) if entry)

    scalar = [apply(row) for row in ctx["M_sc_raw"][sc]]
    g0 = -apply(ctx["v_g0_f"])
    a, t = (-apply(ctx[k]) for k in ("v_a3_f", "v_a3sq_f"))
    pole = sign * apply(ctx["v_pole_f"])
    bs = [ctx[k][psd] for k in ("M_0p_raw", "M_4p_raw", "M_04_raw")]
    diag, determinant, bad_blocks = [], [], 0
    for row0, row4, row04 in zip(*bs):
        u, v, off = (apply(row) for row in (row0, row4, row04))
        det4 = 4*u*v - off*off
        diag.append(min(u, v))
        determinant.append(det4)
        bad_blocks += min(u, v, det4) < 0
    bad_scalars = sum(value < 0 for value in scalar)
    # For an upper-bound certificate use the support function with objective a.
    if bound:
        a -= 1
    if fixed is not None and not bound:
        lower = F(0)
        pole -= fixed * a + fixed**2 * t
    elif t > 0:
        lower = -a*a / (4*t)
    elif t == 0 and a == 0:
        lower = F(0)
    else:
        lower = None
    gap = None if lower is None else lower - pole
    certified = (bad_scalars == 0 and bad_blocks == 0 and g0 >= 0
                 and gap is not None and (gap + fixed > 0 if bound else gap > 0))
    return {
        "rational_separator": [str(v) for v in y],
        "target_margin": None if gap is None else str(gap),
        "target_margin_float": None if gap is None else float(gap),
        "raw_target_value": float(pole),
        "raw_a_coefficient": float(a),
        "raw_a_sq_coefficient": float(t),
        "scalar_count": len(scalar), "block_count": len(diag),
        "scalar_min": float(min(scalar)), "g0": float(g0),
        "block_diag_min": float(min(diag)), "block_4det_min": float(min(determinant)),
        "bad_scalar_count": bad_scalars, "bad_block_count": bad_blocks,
        "f0_dot": str(sum(a * b for a, b in zip(y, free))),
        "proved": certified,
        # A fixed-point separator extends to all a' >= fixed and t' >= a'^2
        # if c_a a' + c_t a'^2 is increasing there and c_t is nonnegative.
        "excludes_all_relaxed_a3_ge_fixed": bool(
            certified and fixed is not None and not bound and t >= 0 and a+2*t*fixed >= 0
        ),
        "bound_value": None if not bound or gap is None else float(-gap),
    }


def search(eq, sc, psd, sign, fixed, *, bound=False):
    m = len(eq["v_pole_s"])
    gs, fs, a, t = (-eq[k] for k in ("v_g0_s", "v_f0_s", "v_a3_s", "v_a3sq_s"))
    p = sign * eq["v_pole_s"]
    if fixed is not None and not bound:
        p -= float(fixed) * a + float(fixed)**2 * t

    # Eliminate the one free coupling. Scaled zero rows are left in the
    # search with a zero margin coefficient and still tested exactly later.
    pivot = np.argmax(np.abs(fs))
    embedding = np.delete(np.eye(m), pivot, axis=1)
    embedding[pivot] = -np.delete(fs / fs[pivot], pivot)

    def with_margin(rows, margin):
        return np.column_stack((rows @ embedding, margin))

    u, v, off = [eq[k][psd] for k in ("M_0p_s", "M_4p_s", "M_04_s")]
    raw_scalar = np.vstack((eq["M_sc_s"][sc], gs))
    scalars = with_margin(raw_scalar, -np.linalg.norm(raw_scalar @ embedding, axis=1))
    native_blocks = np.stack((u + v, u - v, off), axis=1).reshape(-1, m)
    block_margins = np.zeros(len(native_blocks))
    block_margins[::3] = -np.linalg.norm((u + v) @ embedding, axis=1)
    blocks = with_margin(native_blocks, block_margins)
    blocks = blocks.reshape(-1, m)
    lower_cones = [clarabel.NonnegativeConeT(len(scalars)), *[clarabel.SecondOrderConeT(3)] * int(psd.sum())]
    A, b = [-scalars, -blocks], [np.zeros(len(scalars)), np.zeros(len(blocks))]

    if fixed is None or bound:
        # For t' >= a'^2, a' c_a + t' c_t - p·y >= 0 for all a',t'
        # whenever [[-p·y, c_a/2], [c_a/2, c_t]] is PSD.
        # When bounding the objective a', replace c_a by c_a-1 and add upper to -p·y.
        schur = with_margin(np.vstack((t - p, -p - t, a)), [-1., 0., 0.])
        rhs = [float(fixed), float(fixed), -1.] if bound else [0., 0., 0.]
        A.append(-schur)
        b.append(np.array(rhs))
        lower_cones.append(clarabel.SecondOrderConeT(3))
    else:
        A.append(-with_margin(-p[None, :], [-1.]))
        b.append([0.])
        lower_cones.append(clarabel.NonnegativeConeT(1))

    # Keep the dual search bounded independently of the support-cone scale.
    norm_matrix = np.vstack((np.zeros(m), np.column_stack((embedding, np.zeros(m)))))
    A.append(-norm_matrix)
    b.append(np.r_[1., np.zeros(m)])
    lower_cones.append(clarabel.SecondOrderConeT(m+1))
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 2
    settings.max_iter = 350
    settings.tol_gap_abs = settings.tol_gap_rel = settings.tol_feas = 1e-10
    q = np.r_[np.zeros(m-1), -1.]
    if bound:
        # Rescale the search bound only (a numerical convenience).
        b[-1][0] = 1e5
    sol = clarabel.DefaultSolver(sparse.csc_matrix((m, m)), q, sparse.csc_matrix(np.vstack(A)),
                                 np.concatenate(b), lower_cones, settings).solve()
    return str(sol.status), sol.x[-1], embedding @ np.array(sol.x[:-1]) * eq["inv_c"]


def run():
    ctx, eq, bs, bp = system()
    cases = [
        ("b40_physical", 40, 1, None, False),
        ("full_inverted", np.inf, -1, None, False),
        ("b500_inverted", 500, -1, None, False),
        ("fixed_3.00625", np.inf, 1, F("3.00625"), False),
        ("fixed_3.009375", np.inf, 1, F("3.009375"), False),
        ("bound_3.01", np.inf, 1, F("3.01"), True),
    ]
    output = {}
    for name, cap, sign, fixed, bound in cases:
        sc, psd = bs <= cap, bp <= cap
        status, margin, vector = search(eq, sc, psd, sign, fixed, bound=bound)
        record = exact_dual(ctx, sc, psd, sign, fixed, vector, bound=bound)
        record.update(search_status=status, search_margin=margin)
        if name == "fixed_3.00625" and not record["proved"]:
            # Diagnose a status change under an invertible equality transform.
            # The new status matters only if the raw rational check succeeds.
            keys = ("M_sc_s", "M_0p_s", "M_4p_s", "M_04_s", "v_pole_s",
                    "v_g0_s", "v_f0_s", "v_a3_s", "v_a3sq_s")
            rows = np.vstack([eq[k] for k in keys])
            _, scales, rotation = np.linalg.svd(rows, full_matrices=False)
            transform = rotation / np.maximum(scales/scales[0], 1e-14)[:, None]
            whitened = {key: eq[key] @ transform.T for key in keys}
            whitened["inv_c"] = np.ones(len(scales))
            trial_status, trial_margin, trial_vector = search(whitened, sc, psd, sign, fixed)
            trial = exact_dual(ctx, sc, psd, sign, fixed,
                               (transform.T @ trial_vector) * eq["inv_c"])
            if not trial["proved"]:
                obs, candidate = primal(whitened, sc, psd, sign, fixed=float(fixed),
                                         mode="direct", tol=1e-9)
                direct = exact_dual(ctx, sc, psd, sign, fixed,
                                    (transform.T @ candidate) * eq["inv_c"])
                trial["direct_status"] = obs["status"]
                trial["direct_proved"] = direct["proved"]
                trial["direct_bad_scalars"] = direct["bad_scalar_count"]
                trial["direct_bad_blocks"] = direct["bad_block_count"]
                if direct["proved"]:
                    trial = direct | {"direct_status": obs["status"]}
            trial.update(search_status=trial_status, search_margin=trial_margin)
            if trial["proved"]:
                record = trial
            else:
                record["whitened_control"] = trial
        output[name] = record
        print(name, {k: record[k] for k in (
            "search_status", "search_margin", "proved", "target_margin_float",
            "bad_scalar_count", "bad_block_count", "g0", "bound_value")}, flush=True)
    with (HERE / "farkas_results.json").open("w") as handle:
        json.dump(output, handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    run()
