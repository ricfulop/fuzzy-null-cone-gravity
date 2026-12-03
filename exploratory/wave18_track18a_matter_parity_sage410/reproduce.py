"""Replay the frozen Wave 18A calculation or verify the shipped evidence."""
import argparse
import os
import subprocess
import sys
from pathlib import Path

HERE=Path(__file__).resolve().parent
ENV=os.environ | {"OMP_NUM_THREADS":"2","OPENBLAS_NUM_THREADS":"2","MKL_NUM_THREADS":"2",
                  "TORCH_NUM_THREADS":"4","ELAN_OFFLINE":"1","PYTHONDONTWRITEBYTECODE":"1"}
SELECTED=((410,4,6,1),(410,4,6,5),(410,2,3,1),(356,1,0,4))
ROWS=((410,4,6),(410,6,4),(410,2,3),(356,1,0),(420,0,4))


def run(*args,save=None):
    cmd=[str(a) for a in args]
    if save is None:
        subprocess.run(cmd,cwd=HERE,env=ENV,check=True)
    else:
        with (HERE/save).open("w") as f:
            subprocess.run(cmd,cwd=HERE,env=ENV,stdout=f,check=True)


def singular(*args):
    run("uv","run","--isolated","--no-project","--with","sympy==1.14.0","--with",
        "passagemath-singular==10.8.15","python",*args)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true",help="verify the committed certificate package")
    opt=parser.parse_args()
    if not opt.check:
        run("uptime")
        while os.getloadavg()[0]>24:
            subprocess.run(["sleep","30"],check=True)
        run(sys.executable,"base.py",save="base_screen.json")
        run(sys.executable,"screening.py")
        run(sys.executable,"decisions.py")
        for index,a,b,h in SELECTED:
            singular("charts.py",index,a,b,"--graph",h)
        singular("charts.py",410,6,4,"--graph",1)
        for prefix in ("charts","geometry"):
            (HERE/f"{prefix}_410_6_4_graph1.json").replace(
                HERE/"evidence"/f"rejected_410_6_4_{prefix}.json")
        for row in ROWS:
            singular("intersection.py",*row)
        for row in ROWS:
            singular("graphs.py",*row)
        singular("base_incidence.py")
        singular("witness.py")
        singular("probes.py")
        run(sys.executable,"hodge.py",410,4,6)
        run(sys.executable,"euler_formula.py")
        run(sys.executable,"lean_check.py")
        run(sys.executable,"handoff.py")
    run(sys.executable,"-m","pytest","-p","no:cacheprovider","-W","error","-v")


if __name__=="__main__":
    main()
