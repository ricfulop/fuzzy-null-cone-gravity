"""Polish the tabulated freezing fits with the exact local-derivative constraint."""
import json

from common import HERE, save
from cosmo import Likelihood, fit, freezing_slack


def main():
    output = json.loads((HERE/"cosmology_results.json").read_text())
    like = Likelihood()
    for sn, model_records in output["base"].items():
        previous = model_records["freezing"]
        fit_record, _, _ = fit(like,"freezing",sn,"TTTEEE+low",False,"wave15",
                               initial=previous["theta"],rounds=16,strict_freezing=True)
        fit_record["freezing_condition_slack"] = float(freezing_slack(fit_record["theta"],fit_record["derived"]["H0"]))
        assert fit_record["freezing_condition_slack"] >= 0
        fit_record["initial_profile"] = previous
        model_records["freezing"] = fit_record
        print(sn,previous["chi2"],fit_record["chi2"],fit_record["theta"],
              "constraint slack",fit_record["freezing_condition_slack"],flush=True)
    output["freezing_refinement_evaluations"] = like.calls
    save("cosmology_results.json",output)


if __name__ == "__main__":
    main()
