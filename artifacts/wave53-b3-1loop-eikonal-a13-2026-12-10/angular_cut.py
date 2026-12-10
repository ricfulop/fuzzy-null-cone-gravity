"""Finite-spin right-hand absorptive sewing of the registered two-body states."""
import numpy as np

from phase_source import cinf_kernel as CK


def blocks(columns):
    for name, spin, born in CK.linear_blocks(columns):
        if name != "coupled":
            toy = np.array([[columns[name][spin][1]]])
        else:
            names = [("gg_pm","gg_to_psi_pm"),("gg_to_psi_pm","psipsi_pm")]
            if spin >= 8:
                names = [
                    ("hh_pm","hh_to_gg_pm","hh_to_psi_pm"),
                    ("hh_to_gg_pm",*names[0]),
                    ("hh_to_psi_pm",*names[1]),
                ]
            toy = np.array([[columns[key][spin][1] for key in row] for row in names])
        yield name, spin, born, toy


def run(alpha):
    """Projected exact angular cut in the adopted partial-wave normalization.

    For S=I+2i(x A+x² B), the registered two-body contribution to Im B
    is A†A. The separate tree-order coefficient is Im A. This computation
    uses full angular integration in each retained J, including phases,
    and omits any unavailable species and multiparticle intermediate states.
    """
    schemes = [list(blocks(CK.waves_cinf(alpha,level=level,limit=12))) for level in (1,2)]
    results = []
    for coarse,fine in zip(*schemes):
        name,spin,born,toy = fine
        if coarse[:2] != fine[:2]:
            raise ValueError("Angular projections disagree on their basis")
        cut = born.conj().T @ born
        cut_low = coarse[2].conj().T @ coarse[2]
        toy_imaginary = (toy-toy.conj().T)/(2j)
        toy_low = (coarse[3]-coarse[3].conj().T)/(2j)
        deficit = float(np.linalg.eigvalsh(toy_imaginary-cut)[0])
        error = np.linalg.norm(cut-cut_low,ord=2) + np.linalg.norm(toy_imaginary-toy_low,ord=2)
        results.append({"sector":name,"two_j":spin,
                        "retained_dimension":len(born),
                        "cut_min_eigenvalue":float(np.linalg.eigvalsh(cut)[0]),
                        "cut_operator_norm":float(np.linalg.norm(cut,ord=2)),
                        "toy_minus_cut_min_eigenvalue":deficit,
                        "difference_error":float(error),
                        "tree_imaginary_operator_norm":float(np.linalg.norm((born-born.conj().T)/(2j),ord=2)),
                        "max_transition_probability":float(np.max(np.sum(np.abs(born-np.diag(np.diag(born)))**2,axis=0)))})
    return {"alpha":alpha,"levels":[1,2],"max_two_j":12,"partial_waves":results}
