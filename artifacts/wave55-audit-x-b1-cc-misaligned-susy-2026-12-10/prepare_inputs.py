"""Extract only the numerical inputs from the pinned target tree."""
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
TARGET = "cf04139566261d6428af2814a7c61aab6569cca3"
W54 = "exploratory/wave54_b1_cc_misaligned_susy_holographic/"
W49 = "exploratory/wave49_moonshot_cc_dynamical_p3d/"


def get(path):
    return subprocess.check_output(["git","show",f"{TARGET}:{path}"],cwd=HERE,text=True)


def prepare():
    design=json.loads(get(W54+"design_gate.json"))
    data="exploratory/wave25_E_bao_cpl/data/desi_gaussian_bao_ALL_GCcomb_"
    rows=[l.split() for l in get(data+"mean.txt").splitlines() if l.strip() and not l.startswith("#")]
    cov=[[float(x) for x in l.split()] for l in get(data+"cov.txt").splitlines() if l.strip() and not l.startswith("#")]
    roots=[]
    w49=json.loads(get(W49+"results/w2_ckn_regulator.json"))
    for p in w49["profiles"]:
        if (p["shape"],p["argument"],p["dof"],p["gamma"]) != ("Q","omega","free",.25):
            continue
        for row in p["rows"]:
            if row["root"] and row["rho_GeV4"] > 0 and .1 <= row["kappa"] <= 10 and row["T5"]:
                roots.append(dict(row,scope=p["class"]))
    table=json.loads(get(W49+"design_gate.json"))
    return dict(data=[[float(z),float(y)] for z,y,_ in rows],labels=[k for _,_,k in rows],cov=cov,
                constants=design["constants"],gates=design["b1b"],roots=roots,
                fields=table["w2"]["field_table"],constants_w49=table["constants"])


if __name__=="__main__":
    path=HERE/"inputs"
    path.mkdir(exist_ok=True)
    (path/"likelihood.json").write_text(json.dumps(prepare(),indent=2)+"\n")
