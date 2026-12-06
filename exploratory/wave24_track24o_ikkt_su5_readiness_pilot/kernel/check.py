"""Five fixed-point cross-checks against the explicit commutator reference."""
import time
import os

import numpy as np
from scipy.linalg.lapack import zgetrf

from kernel.model import Model, pf_skew, verlet
from kernel.reference import DenseReference
from storage import DESIGN, OUT, dump, ledger

FIELDS = {
    "matrix_max_abs": "matrix_action_phase_limit",
    "skew_max_abs": "matrix_action_phase_limit",
    "action_abs": "matrix_action_phase_limit",
    "phase_abs": "matrix_action_phase_limit",
    "anchor_unit_abs": "matrix_action_phase_limit",
    "pf_squared_det_relative": "det_relative_residual_limit",
    "pf_abs_squared_det_abs_relative": "det_relative_residual_limit",
    "pf_mod_evaluator_relative": "det_relative_residual_limit",
    "force_relative": "force_relative_residual_limit",
    "boson_force_relative": "force_relative_residual_limit",
    "richardson_force_relative_max": "force_relative_residual_limit",
    "reversal_relative": "force_relative_residual_limit",
    "reflection_phase_abs": "matrix_action_phase_limit",
}


def relative(a, b):
    return float(np.linalg.norm(a - b) / max(1., np.linalg.norm(b)))


def grade(result, conf=DESIGN["kernel"]):
    if result is None:
        return "OPEN"
    cases = result["cases"]
    qualified = (len(cases) == conf["fixed_cases"]
                 and result["dimension"] == DESIGN["model"]["D"]
                 and all(c[k] <= conf[v] for c in cases for k, v in FIELDS.items())
                 and result["missing_gamma_phase_residual"] > conf["matrix_action_phase_limit"])
    return "PASS" if qualified else "FAIL"


def run():
    conf = DESIGN["kernel"]
    rng = np.random.default_rng(conf["seed"])
    model = Model(5)
    reference = DenseReference(model.basis, model.reference)
    mutant = Model(5, drop_last=True)
    cases = []
    for i in range(conf["fixed_cases"]):
        x = rng.normal(0, .44 + .02 * i, (10, model.d))
        if i == 1:
            x *= .35
            x[:, -4:] += rng.normal(0, .8, (10, 4))
        if i == 2:
            x = model.reference + x * .23
        if i == 3:
            x[-3:] *= .25
        if i == 4:
            x = x * .25 + rng.normal(0, .6, (10, 1)) * model.reference
        state = model.evaluate(x)
        _, grad, matrix, sb, _ = state
        unit, logpf = pf_skew(matrix)
        phase = unit / model.phase0
        ref_matrix = reference.matrix(reference.to_matrices(x))
        sb_ref, ref_logpf, phase_ref, grad_ref = reference.evaluate(x)
        matrices = reference.to_matrices(x)
        product = matrices[:, None] @ matrices[None, :]
        comm = product - product.swapaxes(0, 1)
        gradient_matrix = np.sum(comm @ matrices[None, :] - matrices[None, :] @ comm, axis=1)
        grad_sb_ref = np.einsum("ikl,alk->ia", gradient_matrix, model.basis).real
        _, grad_sb = model.boson(x, model.adjoint(x))
        lu, pivot, info = zgetrf(ref_matrix)
        if info:
            raise FloatingPointError("reference determinant factorization failed")
        diagonal = lu.diagonal()
        magnitudes = np.abs(diagonal)
        swaps = np.count_nonzero(pivot != np.arange(len(pivot)))
        sign = (-1)**swaps * np.prod(diagonal / magnitudes)
        logdet = np.log(magnitudes).sum()
        errors = []
        for _ in range(conf["directions_per_case"]):
            v = rng.standard_normal(x.shape)
            v /= np.linalg.norm(v)

            def centered(h):
                plus = reference.evaluate(x + h * v, force=False)
                minus = reference.evaluate(x - h * v, force=False)
                return ((plus[0] - minus[0]) - (plus[1] - minus[1])) / (2 * h)

            h = conf["richardson_step"]
            fourth_order = (4 * centered(h / 2) - centered(h)) / 3
            errors.append(relative(np.vdot(grad, v), fourth_order))
        p = rng.standard_normal(x.shape)
        trial, q, end = verlet(model, x, p, state, .01, 7)
        back, back_p, _ = verlet(model, trial, -q, end, .01, 7)
        flip = x.copy()
        flip[-1] *= -1
        cases.append(dict(
            index=i, matrix_max_abs=float(np.max(np.abs(matrix - ref_matrix))),
            skew_max_abs=float(np.max(np.abs(matrix + matrix.T))),
            action_abs=float(abs(sb - sb_ref)), phase_abs=float(abs(phase - phase_ref)),
            anchor_unit_abs=float(abs(model.phase0 - reference.phase0)),
            pf_squared_det_relative=float(abs(unit**2 * np.exp(2*logpf - logdet) - sign)),
            pf_abs_squared_det_abs_relative=float(abs(np.expm1(2*logpf - logdet))),
            pf_mod_evaluator_relative=float(abs(np.expm1(logpf - ref_logpf))),
            force_relative=relative(grad, grad_ref),
            boson_force_relative=relative(grad_sb, grad_sb_ref),
            richardson_force_relative_max=max(errors), directional_errors=errors,
            reversal_relative=max(relative(back, x), relative(back_p, -p)),
            reflection_phase_abs=float(abs(model.phase(model.matrix(model.adjoint(flip))) -
                                           phase.conjugate())),
            determinant_unit_phase=[float(sign.real), float(sign.imag)],
        ))
    return dict(cases=cases, dimension=16 * model.d,
                missing_gamma_phase_residual=float(abs(phase - mutant.phase(mutant.matrix(mutant.adjoint(x))))))


if __name__ == "__main__":
    status = "error"
    load = os.getloadavg()[0]
    try:
        result = run()
        dump(OUT / "kernel.json", result)
        status = "complete"
        print(grade(result), {field: max(c[field] for c in result["cases"]) for field in FIELDS})
    finally:
        ledger("task0", None, time.process_time(), status, job="fixed_kernels", load1=load)
