"""Exercise the pinned public evaluator in a fresh isolated Python process."""
import ast
from fractions import Fraction as Q
import json
import math
import random
import subprocess
import sys

from audit_data import read

INVALID = "FAIL_CLOSED_INVALID"
YES = "ADMISSIBLE"
REJECT = "REJECT_SINGLE_CHANNEL"
BASE = dict(M_s=10000,M_KK=100000,g_2=0,f_2=0,g_3=0,beta=0,c_R2=0,c_hpsi=0,units="dimensionless_M")
LIMIT_PRODUCT = BASE | {"units":"physical_GeV","M_s":"1e40","M_KK":"1e40","M_P_GeV":"1e60","g_2":"1e100"}
CHILD = """
import json
from pathlib import Path
import runpy
import sys
gate_path = Path(sys.argv[1])
sys.path.insert(0, str(gate_path.parent))
evaluate = runpy.run_path(str(gate_path))["evaluate_uv_vacuum"]
for label, raw in json.load(sys.stdin):
    try:
        if raw == "__huge_units__":
            value = dict(M_s=1, M_KK=1, g_2=0, f_2=0, g_3=0, beta=0, c_R2=0, c_hpsi=0, units=10**5000)
        else:
            value = json.loads(raw)
    except (ValueError, RecursionError) as e:
        result = {"parser_rejected":type(e).__name__}
    else:
        try:
            result = evaluate(value, lane_dir=Path(sys.argv[2]))
            json.dumps(result,allow_nan=False)
        except Exception as e:
            result = {"exception":type(e).__name__}
    print(json.dumps([label,result],allow_nan=False))
"""


def historical():
    code=read("probe_gate.py","e2d770bdc731b905e33f803d614655a3b22b1958",
              "exploratory/wave26_audit_x26_1_coupled_multichannel_eft_sdp")
    # Historical literals are represented explicitly below. The AST comparison
    # guards case membership without executing the historical audit.
    rows = [
        ("ordinary",BASE,YES),
        ("planck_exact_threshold",BASE|{"M_s":5,"M_KK":5,"M_P_GeV":10},INVALID),
        ("planck_above",BASE|{"M_s":6,"M_KK":8,"M_P_GeV":10},INVALID),
        ("just_below_threshold",BASE|{"M_s":math.nextafter(5,0),"M_KK":5,"M_P_GeV":10},YES),
        ("min_scale_binds",BASE|{"M_s":3,"M_KK":100,"M_P_GeV":10},YES),
        ("not_mapping",[],INVALID),("missing_key",{k:v for k,v in BASE.items() if k!="c_hpsi"},INVALID),
        ("boolean",BASE|{"f_2":False},INVALID),("nan",BASE|{"g_2":"NaN"},INVALID),
        ("infinite",BASE|{"c_R2":"Inf"},INVALID),("bad_rational",BASE|{"c_hh":"1/0"},INVALID),
        ("invalid_unit",BASE|{"units":"hats"},INVALID),("negative_scale",BASE|{"M_KK":-1},INVALID),
        ("zero_ir",BASE|{"m_IR_over_M":0},INVALID),("invalid_c0_switch",BASE|{"include_ir_const_c0":1},INVALID),
        ("single_channel_rejection",BASE|{"g_2":-1000},REJECT),
        ("only_coupled_pure_g2",BASE|{"g_2":-23*math.log(1e6),"include_ir_const_c0":False},"REJECT_COUPLED_SDP"),
        ("only_coupled_cross",BASE|{"c_hpsi":-1e9},"REJECT_COUPLED_SDP"),
        ("float_conversion_overflow",BASE|{"g_2":10**400},INVALID),
        ("ratio_overflow_false_admission",BASE|{"m_IR_over_M":5e-324,"g_2":-1e6},REJECT),
        ("product_overflow",BASE|{"beta":1e308,"g_3":1e308},INVALID),
    ]
    cases=next(n.value for n in ast.walk(ast.parse(code)) if isinstance(n,ast.Assign)
               and isinstance(n.targets[0],ast.Name) and n.targets[0].id=="cases")
    assert [r[0] for r in rows]==[ast.literal_eval(n.elts[0]) for n in cases.elts]
    return [(label,json.dumps(value),expect) for label,value,expect in rows]


def new_cases():
    cases={
        "positive_subnormal": ({"m_IR_over_M":5e-324},YES),
        "negative_subnormal": ({"m_IR_over_M":-5e-324},INVALID),
        "negative_zero_ir": ({"m_IR_over_M":-0.0},INVALID),
        "negative_zero_scale": ({"M_s":-0.0},INVALID),
        "negative_zero_coupling": ({"g_2":"-0e-999"},YES),
        "601_bit": ({"g_2":2**600},INVALID),
        "max_exponent": ({"m_IR_over_M":"1e-1000"},YES),
        "outside_exponent": ({"m_IR_over_M":"1e-1001"},INVALID),
        "tiny_effective_scale": ({"M_s":"1e-1000","M_P_GeV":"3e-1000","units":"physical_GeV"},YES),
        "huge_scale_ratio": ({"M_s":"1e-1000","M_P_GeV":"1e150","M_KK":"1e150","units":"physical_GeV"},YES),
        "raw_nan": ({"beta":float("nan")},INVALID),
        "raw_inf": ({"c_R2":float("inf")},INVALID),
        "raw_negative_inf": ({"M_KK":float("-inf")},INVALID),
        "limits_positive_below": (LIMIT_PRODUCT | {"g_2":"0.999999999e100"},YES),
        "limits_positive_exact": (LIMIT_PRODUCT,INVALID),
        "limits_positive_above": (LIMIT_PRODUCT | {"g_2":"1.000000001e100"},INVALID),
        "beta_squared_exact": ({"beta":"1e150","g_3":"1e150"},INVALID),
        "guard_trim_length": ({"m_IR_over_M":" "*65+"1e-6"},INVALID),
    }
    rows=[(k,json.dumps(BASE|v),expected) for k,(v,expected) in cases.items()]
    rows.extend([("unterminated",'{"M_s":',"PARSE_REJECT"),("bad_trailer","{}null","PARSE_REJECT"),
                 ("overlong_json_integer",'{"units":'+ '9'*5000+'}',"PARSE_REJECT"),
                 ("direct_oversize_units","__huge_units__",INVALID)])
    generator=random.Random(42261)
    # An exact-sign oracle for positive/negative g2 with all other Wilson inputs
    # zero. Negative 10^6 dominates all pole terms on the chosen eps interval.
    for i in range(192):
        k=generator.randint(2,1000)
        eps=f"1e-{k}"
        v=generator.choice((0,10**40,-10**6))
        rows.append((f"seeded_{i:03}",json.dumps(BASE|{"m_IR_over_M":eps,"g_2":v}),YES if v>=0 else REJECT))
    return rows


def probe(target, scratch):
    def run(cases, lane):
        p=subprocess.run([sys.executable,"-I","-B","-c",CHILD,str(target/"uv_eft_gate.py"),str(lane)],
                         input=json.dumps([(k,raw) for k,raw,_ in cases]),text=True,capture_output=True,
                         check=True,timeout=120)
        actual=dict(json.loads(line) for line in p.stdout.splitlines())
        assert set(actual)=={k for k,_,_ in cases}
        out=[]
        for k,_,expected in cases:
            r=actual[k]
            corridor=r.get("finite_ir_corridor",{})
            given=r.get("status","PARSE_REJECT" if "parser_rejected" in r else "EXCEPTION")
            ok=given==expected
            if given not in {"PARSE_REJECT","EXCEPTION"}:
                ok &= bool(corridor.get("statement")) and corridor.get("evaluated") is (given != INVALID)
            if expected=="REJECT_COUPLED_SDP":
                ok &= r.get("excluded_only_by_coupled_sdp") is True
            info={"case":k,"expected":expected,"status":given,"pass":ok}
            if not ok or k in {"positive_subnormal","limits_positive_below","limits_positive_exact",
                               "limits_positive_above","tampered_bytes","missing_bounds"}:
                info["details"]=r
            out.append(info)
        return out
    historical_rows=run(historical(),target)
    extra=run(new_cases(),target)
    with_bounds=scratch/"tampered"
    (with_bounds/"results").mkdir(parents=True,exist_ok=True)
    bounds=with_bounds/"results"/"gate_bounds.json"
    bounds.write_bytes((target/"results"/bounds.name).read_bytes()+b" ")
    extra+=run([("tampered_bytes",json.dumps(BASE),INVALID)],with_bounds)
    bounds.unlink()
    extra+=run([("missing_bounds",json.dumps(BASE),INVALID)],with_bounds)
    subnormal=next(r for r in extra if r["case"]=="positive_subnormal")["details"]
    assert abs(subnormal["log_M_over_m_IR"]-(324*math.log(10)-math.log(5))) < 1e-9
    assert Q(subnormal["finite_ir_corridor"]["certified_for_m_IR_over_M_le"]) >= Q("5e-324")
    return {"historical":historical_rows,"new":extra}
