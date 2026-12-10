"""Generate and audit the pure-Init finite arithmetic certificate."""
import argparse
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

from toe_unified_verify import HERE, REPO, RESULTS, json_file
from verdict import DESIGN, parse, read_sources, require

LEAN = HERE / "lean" / "ToEUnifiedMaster.lean"
INTRO = """/- Finite arithmetic for the pinned benchmark.
   Floating measurements are converted to outward-rounded integer intervals.
   On-shell selection rules, algebraic residues and array bounds enter via
   their own predicates. Transport and numerical solver parity are checked
   by the replay, independently of this certificate.
-/
namespace ToEUnifiedMaster

def weight (realScalars weyl vectors : Nat) : Nat := realScalars + 3 * weyl + 12 * vectors

def speciesOK (addedScalars addedWeyl bosons fermions : Nat) : Bool :=
  decide (weight 4 48 12 = 292 ∧ weight (4 + addedScalars) (48 + addedWeyl) 12 = 411 ∧
    8 * bosons + 7 * fermions = 8 * 186 ∧ (bosons : Int) - fermions = -129)

def smAnomalies (q u d l e nu : Int) : Bool :=
  decide (6*q + 3*u + 3*d + 2*l + e + nu = 0 ∧
    6*q^3 + 3*u^3 + 3*d^3 + 2*l^3 + e^3 + nu^3 = 0 ∧
    2*q + u + d = 0 ∧ 3*q + l = 0)

def charmFcncBelow (numerator bound : Nat) : Bool :=
  decide (0 < numerator ∧ numerator < bound)

def chargeSafe (hypercharge baryon lepton : Int) : Bool :=
  decide (hypercharge = 0 ∧ baryon = 0 ∧ lepton = 0)

def diracProtected (leptonCharge : Nat) : Bool :=
  decide ((2 * leptonCharge) % 3 ≠ 0)

def psdDet (a b d denom targetNum targetDen : Int) : Bool :=
  decide (0 ≤ a ∧ 0 ≤ d ∧ 0 < denom ∧ 0 < targetDen ∧
    0 ≤ targetNum ∧ (a*d-b*b)*targetDen = targetNum*denom)

def reggeBound (sectorWeight slopeMillionths : Nat) : Bool :=
  decide (sectorWeight = 411 ∧ slopeMillionths ≤ 1998067)

def thermalSurvival (lowerTemp mass : Nat) : Bool := decide (mass < lowerTemp)

def horizonRoot (areaFloor firstArea mass energySq alphaTwice : Nat) : Bool :=
  decide (areaFloor < firstArea ∧ 0 < mass ∧ alphaTwice * mass * mass ≤ 2 * energySq)

def compactDecrease (area₁ area₂ defect₁ defect₂ : Nat) : Bool :=
  decide (area₂ = 2 * area₁ ∧ 3 * defect₂ < defect₁ ∧ defect₁ < 5 * defect₂)

def scaleWindow (floor mass ceiling : Nat) : Bool := decide (floor < mass ∧ mass < ceiling)

def onePqWall (left right field : Int) : Bool :=
  decide (field - left + right = 0 ∧ (left - right).natAbs = 1)

def beforeAnnihilation (form ann domination : Nat) : Bool :=
  decide (domination < ann ∧ ann < form)

def signVariation (lower upper : Int) : Bool := decide (lower < 0 ∧ 0 < upper)

def boundedOffshell (phase radiation : Nat) : Bool :=
  decide (0 < phase ∧ phase ≤ 1000000 ∧ 0 < radiation ∧ radiation < 170000)
"""


def ceil_scaled(value, scale=1):
    return int((Decimal(str(value))*scale).to_integral_value(rounding=ROUND_CEILING))


def floor_scaled(value, scale=1):
    return int((Decimal(str(value))*scale).to_integral_value(rounding=ROUND_FLOOR))


def statements(sources, card):
    out = []

    def claim(name, expr, mutant):
        require(expr != mutant, f"unchanged mutant {name}")
        out.append((name,expr,mutant))

    def apply(name, function, args, index, changed):
        def expr(values):
            return function+" "+" ".join(f"({v})" if v < 0 else str(v) for v in values)
        mutant = list(args)
        mutant[index] = changed
        claim(name,expr(args),expr(mutant))

    sp = card["uv_spectrum"]
    apply("common_uv_species_and_thermodynamics","speciesOK",
          (11, 36, sp["UV_bosonic_dof"],sp["UV_fermionic_dof"]),1,35)
    apply("SM48_hypercharge_anomalies_cancel","smAnomalies",(1,-4,2,-3,6,0),2,3)
    apply("SM48_B_minus_L_anomalies_cancel","smAnomalies",(1,-1,-1,-3,3,3),5,0)
    apply("spurion_FCNC_below_registered_bound","charmFcncBelow",
          (ceil_scaled(card["pillars"]["6_Coupled_Audit"]["spurion_max_FCNC_ratio"],10**28),193000),1,190000)
    proton = card["pillars"]["1_INV1"]["exact_proton"]
    charges = tuple(map(int, next(iter(proton["charge_histogram_6Y_3B_L"])).strip("()").split(", ")))
    apply("checked_current_proton_neutrality","chargeSafe",charges,1,3)
    apply("exact_lepton_triality_protects_dirac","diracProtected",(1,),0,0)
    q = sources["desert"]["parameters"]["PQ_charges"]
    apply("pq_vertex_implies_single_wall","onePqWall",(q["D1L"],q["D1R"],q["P"]),0,2)
    klt = sources["horizon"]["h2"]["four"]["fixed"][0]["blocks"][2]["exact"]
    a,b,d = Fraction(klt[0][0]),Fraction(klt[0][1]),Fraction(klt[1][1])
    den = math.lcm(a.denominator,b.denominator,d.denominator)
    # The normalized determinant is the unscaled determinant times 40/9.
    klt_args = (int(a*den),int(b*den),int(d*den),9*den*den,1,72*40)
    apply("normalized_klt_residue_positivity","psdDet",klt_args,1,0)

    for idx,row in enumerate(sources["horizon"]["h2"]["regge"]["rows"],1):
        upper = ceil_scaled(max(row["local_slopes"]),1_000_000)
        apply(f"registered_regge_row_{idx:02}","reggeBound",(sp["W"],upper),1,1998068)

    reheat = sources["desert"]["cosmology"]["reheating"]["tfrag_2to2_sensitivity"]
    m_phi = ceil_scaled(sources["desert"]["parameters"]["M_Phi1"])
    for idx,row in enumerate(reheat["rows"]+[reheat["no_2to2_control"]],1):
        apply(f"thermal_dirac_window_{idx:02}","thermalSurvival",
              (floor_scaled(row["T_frag_GeV"]),m_phi),0,m_phi)

    horizon = card["pillars"]["2_Horizon_Page"]
    for idx,row in enumerate(card["pillars"]["4_Eikonal_3PM"]["W292_finite_horizon_roots"],1):
        mass_upper = ceil_scaled(row["mass_over_MP"],1_000_000)
        twice_alpha = int(2*row["alpha"])
        # Round the collision energy upward to a fixed dimensionless grid.
        energy_upper = ceil_scaled(row["collision_energy_over_MP"],1_000_000)+math.isqrt(twice_alpha)+1
        apply(f"cavity_admission_and_species_energy_{idx:02}","horizonRoot",
              (horizon["inherited_A_min_ellP2"],horizon["first_counting_area_ellP2"],
               mass_upper,energy_upper**2,twice_alpha),1,horizon["inherited_A_min_ellP2"])
    by_area = {row["A"]:row for row in horizon["rotation"]}
    for area in sorted(by_area):
        if 2*area in by_area:
            r,s = by_area[area],by_area[2*area]
            lo = floor_scaled(r["comm_defect"],10**28)
            hi = ceil_scaled(s["comm_defect"],10**28)
            apply(f"compact_area_scaling_{area}","compactDecrease",(area,2*area,lo,hi),3,lo)

    for i,(low,high) in enumerate(horizon["step7_signed_intervals"],1):
        apply(f"rotated_page_step7_signs_{i}","signVariation",
              (ceil_scaled(low,10**9),floor_scaled(high,10**9)),0,0)
    wall = sources["desert"]["cosmology"]["wall"]
    for name,row in wall["histories"].items():
        apply(f"{name}_walls_collapse_before_domination","beforeAnnihilation",
              (floor_scaled(row["T_form_GeV"]),ceil_scaled(wall["T_ann"]),ceil_scaled(wall["T_dom"])),
              1,floor_scaled(row["T_form_GeV"]))
    off = card["pillars"]["6_Coupled_Audit"]["CP_normalized_off_shell_Phi2"]
    apply("offshell_phase_and_radiation_viable","boundedOffshell",
          (ceil_scaled(off["sin_delta"],10**6),ceil_scaled(off["Delta_N_eff_FD"],10**6)),1,170000)
    for name in ("W48","Cinf"):
        limits = card["calibration"]
        apply(f"unification_below_{name}_species_scale","scaleWindow",
              (11_100_000,floor_scaled(card["pillars"]["5_Desert_Cosmo"]["M_U_GeV"],Decimal("1e-9")),
               floor_scaled(limits[name+"_W411_GeV"],Decimal("1e-9"))),2,11_100_000)
    return out


def source_text(rows, mutate=False, axioms=False):
    lines = [INTRO]
    linenos = {}
    for name, good, bad in rows:
        linenos[name] = len("\n".join(lines).splitlines())+1
        lines.extend([f"theorem {name} : {bad if mutate else good} = true := by decide",""])
    if axioms:
        lines.extend(f"#print axioms {name}" for name, *_ in rows)
    lines.append("end ToEUnifiedMaster\n")
    return "\n".join(lines), linenos


def lean_binary():
    command = shutil.which("lean")
    if not command:
        candidate = Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
        command = str(candidate) if candidate.is_file() else "lean"
    return command


def audit(rows, checking=False):
    command = lean_binary()
    version = subprocess.check_output([command,"--version"],text=True)
    require("version 4.36.0," in version, "Lean version")
    source, _ = source_text(rows, axioms=True)
    require(not re.search(r"(?m)^\s*import\b|\bsorry\b",source),"Lean source closure")
    if checking:
        require(LEAN.read_text() == source,"Lean source drift")
    else:
        LEAN.write_text(source)
    result = subprocess.run([command,"-j1",str(LEAN)],text=True,capture_output=True)
    require(result.returncode == 0 and "warning:" not in result.stdout+result.stderr,result.stdout+result.stderr)
    axiom_lines = result.stdout.splitlines()
    require(len(axiom_lines) == len(rows), "Lean axiom print coverage")
    axioms = set()
    for line in axiom_lines:
        if "depends on axioms:" in line:
            match = re.search(r"\[([^\]]*)\]",line)
            require(match is not None, "Lean axiom parse")
            axioms.update(x.strip() for x in match[1].split(","))
        else:
            require("does not depend on any axioms" in line, "Lean unexpected output")
    require(axioms <= set(DESIGN["lean"]["allowed_axioms"]), "Lean disallowed axioms")
    mutated, _ = source_text(rows,mutate=True)
    declaration_by_line = {i: re.match(r"theorem (\w+)",line)[1]
                           for i,line in enumerate(mutated.splitlines(), 1) if line.startswith("theorem ")}
    with TemporaryDirectory(prefix="wave52-lean-") as tmp:
        path = Path(tmp)/"Mutations.lean"
        path.write_text(mutated)
        test = subprocess.run([command,"-j1",str(path)],text=True,capture_output=True)
    errors = re.findall(r":(\d+):\d+: error: (.*)",test.stdout+test.stderr)
    killed = {declaration_by_line[int(line)] for line,message in errors
              if int(line) in declaration_by_line and ("decide" in message or "false" in message)}
    require(test.returncode != 0 and killed == {name for name,*_ in rows} and len(errors)==len(rows),
            "Lean live mutation coverage: " + str((len(killed),len(errors),len(rows))))
    require(len(rows) >= DESIGN["lean"]["min_theorems"], "Lean theorem coverage")
    return {"version":"4.36.0","theorems":len(rows),"axioms":sorted(axioms),"warnings":0,
            "external_imports":0,"sorry":0,"semantic_mutations_killed":len(killed),
            "mutations":{name:{"original":good,"mutation":bad,"rejected":True} for name,good,bad in rows},
            "source_sha256":sha256(source.encode()).hexdigest()}


def main(checking=False):
    card = parse((RESULTS/"toe_parameter_card.json").read_bytes())
    rows = statements(read_sources(REPO),card)
    record = audit(rows,checking)
    json_file(RESULTS/"lean_audit.json",record,checking)
    print(f"Lean 4.36.0: {record['theorems']} theorems and {record['semantic_mutations_killed']} killed mutants")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check",action="store_true")
    main(p.parse_args().check)
