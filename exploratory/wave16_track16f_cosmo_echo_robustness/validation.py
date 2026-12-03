"""Check CAMB numerical sensitivity and the tangent likelihood around the null."""
import json
import numpy as np

from common import HERE, save
from cosmo import CMB, SNE, Likelihood, base_details, fit, to_pieces


def validate():
    data = json.loads((HERE / "cosmology_results.json").read_text())
    like = Likelihood()
    output = {}
    for sn in SNE:
        row = next(g for g in data["grid"] if g["sn"] == sn and g["cmb"] == CMB[0]
                   and not g["rsd"] and g["prior"] == "wave15")
        checks = {}
        for model in ("nonphantom","CPL"):
            fitted, _, _ = fit(like, model, sn, CMB[0], False, "wave15",
                               initial=row[model]["theta"], rounds=4, accuracy=1.4)
            checks[model] = fitted
        q_ref = checks["nonphantom"]["chi2"] - checks["CPL"]["chi2"]
        _, scale, _ = base_details("CPL","wave15")
        theta = np.asarray(row["nonphantom"]["theta"])
        def residual(x):
            v, _ = like.evaluate("CPL",tuple(x))
            return np.concatenate(to_pieces(v, sn, CMB[0], False))
        r = residual(theta)
        steps = np.diag(scale*.035)
        jac = np.column_stack([(residual(theta+step)-r)/.035 for step in steps])
        # Scan the two eigenvectors of the local marginalized w covariance, with
        # the other seven parameters moved to their local conditional optima.
        cov = np.asarray(row["simulation"]["w_covariance"])
        vals, vec = np.linalg.eigh(cov)
        comparisons = []
        for eigenvalue, eigenvector in zip(vals,vec.T,strict=True):
            for strength in (-1.,1.,2.):
                ew = strength * np.sqrt(eigenvalue) * eigenvector / scale[7:]
                yn, _, _, _ = np.linalg.lstsq(jac[:,:7], -(jac[:,7:]@ew),rcond=None)
                step = np.r_[yn,ew]
                actual = residual(theta+scale*step)
                pred = r + jac @ step
                comparisons.append({"w":(theta[7:]+scale[7:]*ew).tolist(),
                                    "actual_change":float(actual@actual-r@r),
                                    "tangent_change":float(pred@pred-r@r),
                                    "deviance_error":float(actual@actual-pred@pred),
                                    "residual_model_error_norm":float(np.linalg.norm(actual-pred))})
        output[sn] = {"baseline_Q":row["q"],"accuracy_1_4_Q":q_ref,
                      "difference":q_ref-row["q"],"accuracy_1_4_profiles":checks,
                      "tangent_validation":comparisons}
        print("Accuracy check",sn,q_ref,row["q"],"max tangent discrepancy",
              max(abs(x["deviance_error"]) for x in comparisons),flush=True)
        save("validation_results.json",output)


if __name__ == "__main__":
    validate()
