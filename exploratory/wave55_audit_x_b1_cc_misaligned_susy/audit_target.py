"""Isolated fixture and counterfactual probes against the unmodified target."""
import argparse
from copy import deepcopy
import importlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import zlib

HERE=Path(__file__).resolve().parent
TARGET=HERE.parents[1]/"exploratory/wave54_b1_cc_misaligned_susy_holographic"
NAMES=dict(spark_replay="spark_replay",b1a="b1a_misaligned_susy",
           b1b="b1b_holographic_desi",lean_audit="lean_audit",
           gigalean="gigalean_pins",figure_data="figure_data")


def write(path,obj):
    path.write_text(json.dumps(obj,indent=2,sort_keys=True)+"\n")


def target_modules():
    sys.path.insert(0,str(TARGET))
    return importlib.import_module("verdict"), importlib.import_module("gigalean_pins")


def rebind(v,data):
    sp=data["spark_replay"]
    ledger=sp["ledger"]
    admission=json.loads(sp["transport"][0].split(" ",1)[1])
    for k in v.SPARK_REPLAY_KEYS:
        admission[k]=ledger[k]
    raw={"b1a_misaligned_susy":data["b1a"],"b1b_holographic_desi":data["b1b"]}
    lines=["W54_ADMISSION "+v.canonical(admission).decode().strip()]
    for k,payload in raw.items():
        blob=v.canonical(payload)
        chars=zlib.compress(blob).hex()
        spans=[chars[i:i+800] for i in range(0,len(chars),800)]
        lines.extend(f"W54_DATA {k} {i} {v.digest(s.encode())} {s}" for i,s in enumerate(spans))
        ledger["packets"][k].update(chunks=len(spans),bytes=len(blob),sha256=v.digest(blob))
    lines.append("W54_LEDGER "+v.canonical(ledger).decode().strip())
    sp.update(transport=lines,transport_sha256=v.digest(("\n".join(lines)+"\n").encode()),
              payload_sha256=v.digest(v.canonical(raw)))


def rebind_model(v,data,key):
    b=data["b1b"]
    m=b["models"][key]
    specs=v.DESIGN["b1b"]["desi_dr2_published_projections"]
    m["desi_proj_dchi2"]={k:v._gauss_2d_dchi2(m["w0"],m["wa"],specs[k])
                         for k in m["desi_proj_dchi2"]}
    s=v.verify_b1b(b)
    fig=data["figure_data"]["b1b_anchors"]
    fig.update({k:s[k] for k in ("max_w2_tests_passed","min_w4_traps_fired")})
    row=fig["model_w0_wa_dchi2"][key]
    row.update({k:s["models"][key][k] for k in row})
    rebind(v,data)


def lean_bin():
    import shutil
    exe=shutil.which("lean")
    return exe or str(Path.home()/".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")


def probe(name):
    v,g=target_modules()
    data={k:json.loads((TARGET/"results"/f"{n}.json").read_text()) for k,n in NAMES.items()}
    s,a,b,lean,pins,fig = (data[k] for k in NAMES)
    model="H3_future_event_HDE_c1"
    notes={}
    if name=="B1-T01":
        s["ledger"]["paid_usd"]=False
        rebind(v,data)
        desc="Boolean in both paid-spend integer fields with recomputed hashes"
    elif name=="B1-T02":
        lean["warnings"]=False
        desc="Boolean substituted for integer Lean warning count"
    elif name=="B1-T03":
        a["friedrichs"]["unexpected_extra"]={"nested":1}
        rebind(v,data)
        desc="Nested extra B1a key with recomputed transport"
    elif name=="B1-T04":
        b["models"][model]["wа"]=b["models"][model]["wa"]
        rebind(v,data)
        desc="Cyrillic a homoglyph next to ASCII wa with recomputed transport"
    elif name=="B1-T05":
        first,second=lean["mutations"][:2]
        k="mutated_sha256"
        first[k],second[k]=second[k],first[k]
        desc="Swapped mutation digests with original theorem names"
    elif name=="B1-T06":
        raw=(TARGET/lean["source_file"]).read_text()
        pattern=r"(theorem (\w+) : )([^\n]+)( = true := rfl)"
        match=re.search(pattern,raw)
        assert match
        mutant=raw[:match.start(3)]+"true"+raw[match.end(3):]
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/"Mutant.lean"
            p.write_text(mutant)
            result=subprocess.run([lean_bin(),"-j1","-DwarningAsError=true",str(p)],capture_output=True)
        assert result.returncode==0
        row=next(r for r in lean["mutations"] if r["theorem"]==match[2])
        row["mutated_sha256"]=v.digest(mutant.encode())
        notes=dict(live_mutant_exit=result.returncode,declared_exit=row["returncode"],theorem=match[2])
        desc="Known surviving true = true Lean mutant presented as killed"
    elif name=="B1-T07":
        s["experiment_id"]="12345678-1234-4234-8234-123456789abc"
        s["archive_gzip_bytes"]=1
        s["snapshot_verification"]={"unverified":"forged"}
        desc="Forged experiment UUID, standalone gzip count, and snapshot receipt"
    elif name=="B1-T08":
        s["ledger"]["hidden_receipt"]={"runtime_attested":False}
        rebind(v,data)
        desc="Nested extra key in decoded Spark ledger"
    elif name=="B1-T09":
        a["modular_4d_c1a_n1_tower"]["C4_integral_base"] *= -1
        rebind(v,data)
        desc="B1a fundamental-domain integral sign flip with rebound transport"
    elif name=="B1-T10":
        b["models"][model]["wa"] *= -1
        rebind_model(v,data,model)
        desc="B1b H3 wa sign flip with rebound projections and figure anchors"
    elif name=="B1-T11":
        fig["b1a_anchors"]["log10_rho_uv_cinf_over_rhoL"] *= -1
        desc="Figure UV anchor contradicts B1a payload"
    elif name=="B1-T12":
        pins["records"][0]["sha"]="1"*40
        desc="Forged GigaLean head SHA"
    elif name=="B1-T13":
        rec=pins["records"][0]
        rec["declarations"][0]["signature_sha256"]="9"*64
        rec["declarations_sha256"]=v.digest(v.canonical(rec["declarations"]))
        desc="Forged GigaLean declaration digest with internally rebound list SHA"
    elif name=="B1-T14":
        model="H1_rigid_II1_kdS"
        b["models"][model]["T5_q0"] *= -1
        rebind_model(v,data,model)
        desc="B1b H1 deceleration sign flip with rebound hashes and scorecard"
    elif name=="B1-T15":
        first,second=fig["figures"][:2]
        for k in ("pdf","png","pdf_sha256","png_sha256"):
            first[k],second[k]=second[k],first[k]
        desc="Swapped figure file references and hashes under original basenames"
    else:
        selected={"F0":"","F1":"1","F2":"2","F3":"3","F123":"123"}[name]
        for m in b["models"].values():
            for f,value,flag in (
                ("1","radiative_stability_max_log10_leak","graviton_trap_fires"),
                ("2","model_log10_P_zeta_max","eternal_inflation_trap_fires"),
                ("3","n_fitted_params","non_circularity_trap_fires"),
            ):
                if f in selected:
                    m[value]=0 if f in "13" else -1
                    m[flag]=False
        if selected:
            for key in b["models"]:
                rebind_model(v,data,key)
        desc="Synthetic removal of W4 structural traps " + (selected or "(control)")
    result=v.evaluate(**data,root=TARGET)
    if name in {"B1-T12","B1-T13"}:
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/"pins.json"
            write(p,pins)
            try:
                g.verify_saved(p,TARGET.parents[1])
            except ValueError as exc:
                notes["pins_checker"]=str(exc)
            else:
                notes["pins_checker"]="accepted"
    return dict(id=name,fixture=desc,status="accepted" if result["integrity"]["ok"] else "rejected",
                verdict=result["verdict"],b1b=result.get("b1b",{}).get("label"),
                detail=result["integrity"]["error"],**notes)


def campaign():
    names=[f"B1-T{i:02d}" for i in range(1,16)]+["F0","F1","F2","F3","F123"]
    rows=[json.loads(subprocess.check_output([sys.executable,"-B",__file__,"--case",n])) for n in names]
    return dict(fixtures=rows[:15],counterfactuals=rows[15:],
                accepted=sum(r["status"]=="accepted" for r in rows[:15]),
                rejected=sum(r["status"]=="rejected" for r in rows[:15]))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--case")
    args=parser.parse_args()
    if args.case:
        print(json.dumps(probe(args.case)))
    else:
        write(HERE/"results/target_audit.json",campaign())
