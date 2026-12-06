"""Exact rank obstruction and local charge checks for frozen Stage 1 survivors."""

from fractions import Fraction as F
from hashlib import sha256
from geometry import rank
from stage1 import ROOT, dump, open_frozen, read
from verdict import flux_grade, quiver_grade, stage1_grade, stage2_grade


def local_charge_lattice(degree, restricted_rank):
    """Mukai vectors for a numerical K_0 basis, separate from stable quiver simples."""
    blown_up = 9-degree
    rho = blown_up+1
    # Intersection lattice H^2=1, E_i^2=-1. K_S=-3 H + sum E_i.
    canonical = [-3]+[1]*blown_up
    chi = 3+blown_up
    def pairing(a,b):
        return a[0]*b[0]-sum(x*y for x,y in zip(a[1:],b[1:]))
    def mukai(rank0,c1,ch2):
        d5 = [F(c)-F(rank0*k,2) for c,k in zip(c1,canonical)]
        d3 = ch2-F(pairing(c1,canonical),2)+rank0*(F(degree,8)+F(chi,24))
        return [rank0,*d5,d3]
    h = [1]+[0]*blown_up
    basis = [mukai(1,[j*x for x in h],F(j*j,2)) for j in range(3)]
    for i in range(1,rho):
        e = [int(j==i) for j in range(rho)]
        basis.append(mukai(0,e,F(-1,2)))
    if len(rank(basis)) != rho+2 or pairing(canonical,canonical) != degree:
        raise ValueError("numerical charge lattice basis failed")
    parity_diagonal = [1]+[-1]*rho+[1]
    # Reconstruct the maximum number of odd node differences in any involutive
    # permutation. One charged diagonal U(1) per exchanged pair.
    n = len(basis)
    candidate_fi_rows = [[int(j==2*i)-int(j==2*i+1) for j in range(n)]
                         for i in range(n//2)]
    fi_cap = min(restricted_rank,len(rank(candidate_fi_rows)))
    return {
        "rho_S":rho,"K_S":canonical,"K_S_squared":degree,"chi_top_S":chi,
        "charge_basis_labels":["O_S","O_S(H)","O_S(2H)"]+[f"i_E{i}* O_E{i}(-1)" for i in range(1,rho)],
        "cover_basis_rank_d5_d3":[list(map(str,row)) for row in basis],
        "parity_diagonal":parity_diagonal,"parity_trace":sum(parity_diagonal),
        "basis_sized_permutation_possible":sum(parity_diagonal) >= 0,
        "max_unitary_node_pairs":len(rank(candidate_fi_rows)),
        "basis_sized_fractional_FI_rank_upper_bound":fi_cap,
        "Freed_Witten_w2_in_blowup_basis":[x%2 for x in canonical],
    }


def ray_checks(design,seed):
    out = {}
    for name,phase in seed["phases"].items():
        audited = {row["ray"]:row for row in read(f"inputs/orome_{name}.json")["marks"]}
        for mark in phase["marks"]:
            ray=mark["ray"]
            required=phase["h11"]-mark["r"]
            combined=mark["r"]+mark["neutral_rank"]
            lattice=local_charge_lattice(mark["surface_degree"],mark["r"])
            checks={
                "contraction":"PASS" if mark["contraction"]=="CERTIFIED" else "OPEN",
                "neutral_rank":"PASS" if mark["neutral_rank"]==required else "FAIL",
                "combined_stencil_rank":"FAIL" if combined<phase["h11"] else "PASS",
                "local_fractional_D_term_rank":"FAIL" if (
                    lattice["basis_sized_fractional_FI_rank_upper_bound"] < mark["r"]) else "OPEN",
                "projected_gauge_group_and_fractional_assignment":"OPEN",
                "nonabelian_anomalies":"OPEN",
                "Freed_Witten_global_B_and_flux":"OPEN",
                "fractional_condenser_charged_Ext":"PASS" if (
                    not set(mark["neutral_support"]).intersection(
                        audited[ray]["gram_rays"])) else "FAIL",
                "flavor_condenser_charged_Ext":"OPEN",
            }
            out[f"orome/{name}/{ray}"] = {
                "ray":ray,"chamber":name,"rank_restriction":mark["r"],"required_neutral_rank":required,
                "neutral_rank":mark["neutral_rank"],"neutral_rank_per_target_only":mark["native_neutral_rank"],
                "neutral_rank_deficit":required-mark["neutral_rank"],
                "combined_rank_upper_bound":combined,
                "basis_sized_combined_rank_upper_bound":mark["neutral_rank"]+lattice["basis_sized_fractional_FI_rank_upper_bound"],
                "O7_rays_meeting_S":mark["fixed_O7_rays"],"local_numeric_lattice":lattice,
                "grades":checks,
            }
    return out


def calculate(design,seeds,stage1,stage1_sha):
    computed_stage1 = stage1_grade(stage1["seeds"],stage1["control"]["passed"])
    if computed_stage1 != stage1["verdict"] or computed_stage1 != "A2-PFV-FOUND":
        raise ValueError("Stage 2 requires a committed Stage 1 PASS")
    if any(seed["passes"] != sum(flux_grade(row["checks"])=="PASS" for row in seed["rows"])
           for seed in stage1["seeds"]):
        raise ValueError("Stage 1 passes disagree with flux records")
    rays=ray_checks(design,seeds["orome"])
    cap=design["tadpole"]["charge_allowance_planning_interval"][-1]
    rows=[]
    secondary=[]
    for seed in stage1["seeds"]:
        for flux in seed["rows"]:
            if flux_grade(flux["checks"])!="PASS":
                continue
            margin=F(flux["margin"])
            charge={"remaining_mobile_margin":str(margin),"planning_ceiling":cap,
                    "fits_entire_planning_interval":margin >= cap,
                    "max_nonnegative_draw_that_fits":str(margin),"actual_draw":None}
            if seed["seed"]=="aule":
                checks={"frozen_candidate_ray":"OPEN","charge_fractional_and_flavor":"OPEN"}
                grade,failures=quiver_grade(checks)
                secondary.append({"flux_id":flux["id"],"charge":charge,"grade":grade,"grades":checks})
                continue
            for key,ray in rays.items():
                checks=ray["grades"] | {"charge_fractional_and_flavor":"OPEN"}
                grade,failures=quiver_grade(checks)
                rows.append({"flux_id":flux["id"],"ray_check":key,"charge":charge,
                             "grade":grade,"failed_checks":failures})
    expected = sum(s["passes"] for s in stage1["seeds"] if s["seed"]=="orome")*len(rays)
    return {"stage1_sha256":stage1_sha,"rays":rays,"orome_flux_ray_rows":rows,
            "aule_flux_rows":secondary,"expected_orome_rows":expected,
            "verdict":stage2_grade(computed_stage1,rows,expected)}


def run(verify_commit=True):
    path=ROOT/"pfv_stage1.json"
    if verify_commit:
        import subprocess
        rel = subprocess.check_output(["git","ls-files","--full-name","pfv_stage1.json"],cwd=ROOT,
                                      text=True).strip()
        if not rel:
            raise ValueError("Commit Stage 1 before computing quiver checks")
        committed = subprocess.check_output(["git","show",f"HEAD:{rel}"],cwd=ROOT)
        if committed != path.read_bytes():
            raise ValueError("Stage 1 changed after its PASS checkpoint")
    design,seeds=open_frozen()
    output=calculate(design,seeds,read("pfv_stage1.json"),sha256(path.read_bytes()).hexdigest())
    dump("quiver_stage2.json",output)
    print(output["verdict"],len(output["orome_flux_ray_rows"]),"orome rows",
          len(output["aule_flux_rows"]),"aule flux rows")


if __name__ == "__main__":
    run()
