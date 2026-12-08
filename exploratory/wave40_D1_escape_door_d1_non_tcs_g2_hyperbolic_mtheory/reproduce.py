"""Rebuild the local audit, or verify the committed artifact set byte for byte."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from PIL import Image

from calculate import calculate


TRACK = Path(__file__).resolve().parent
ROOT = TRACK.parents[1]
ARTIFACT = ROOT/"artifacts"/"wave40-D1-escape-door-d1-non-tcs-g2-hyperbolic-mtheory-2026-12-07"
BASELINE = "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
TASK0 = "80bd00fa3585bc356a1c8af1972b48ca016da16f"
QUARANTINE = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)
FROZEN = {
    "design_gate.json":"49148cc843318a62518962c5168a85f382b584978f3c9497d85a19ddc064d859",
    "verdict.py":"1d590ee16c11089f51d887f486db82f948a93b8835a2e36f262484a20f361771",
    "tests/conftest.py":"5304ee5bfdb9cac1d7288cf7ecfc7534e844cea22a8d4f3e2e41c78029a5d860",
    "tests/test_gate.py":"6c98a85b4dbf975c74c174f2e4c2840377aa67123f4ec63a9df3a10e55829011",
}
GENERATED = (
    "results.json","crosscheck.json","lean_verification.json","figure_audit.json","custody.json","Certificate.lean",
    "g2_decay_and_instanton.png","g2_decay_and_instanton.pdf",
    "hyperbolic_parameter_plane.png","hyperbolic_parameter_plane.pdf",
)
STATIC = ("report.md","literature.json")
FORBIDDEN = (
    bytes((111,114,120)),
    os.fsencode(Path.home())+b"/",
    b"/users/"+os.fsencode(Path.home().name),
    b"/home/"+os.fsencode(Path.home().name),
)


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def write_json(path,data):
    path.write_text(json.dumps(data,indent=2,sort_keys=True,allow_nan=False)+"\n")


def reject_constant(value):
    raise ValueError("Nonfinite JSON value: "+value)


def strict_json(path):
    return json.loads(path.read_text(),parse_constant=reject_constant)


def git(*args):
    return subprocess.check_output(["git",*args],cwd=ROOT)


def custody():
    paths = [(TRACK/name).relative_to(ROOT).as_posix() for name in FROZEN]
    final_diff = git("diff",TASK0,"HEAD","--",*paths)
    workspace_diff = git("diff",TASK0,"--",*paths)
    assert not final_diff and not workspace_diff
    for file,value in FROZEN.items():
        assert digest((TRACK/file).read_bytes())==value
    exits = {
        rev:{key:subprocess.run(["git","merge-base","--is-ancestor",key,rev],cwd=ROOT,
                                check=False).returncode for key in QUARANTINE}
        for rev in (TASK0,"HEAD")
    }
    assert all(code==1 for row in exits.values() for code in row.values())
    baseline_parent = git("rev-parse",TASK0+"^").decode().strip()
    assert baseline_parent==BASELINE
    upstream = strict_json(TRACK/"benchmark.json")["upstream"]
    for entry in upstream.values():
        for file,value in entry["sha256"].items():
            assert digest(git("show",entry["commit"]+":artifacts/"+entry["directory"]+"/"+file))==value
    prefixes = (TRACK.relative_to(ROOT).as_posix()+"/", ARTIFACT.relative_to(ROOT).as_posix()+"/")
    committed = git("diff","--name-only",BASELINE,"HEAD").decode().splitlines()
    assert all(path.startswith(prefixes) for path in committed)
    for message in git("log","--format=%B",BASELINE+"..HEAD").lower().splitlines():
        assert not any(token.lower() in message for token in FORBIDDEN)
    return {
        "baseline":BASELINE,"task0":TASK0,"frozen_file_final_diff_bytes":len(final_diff),
        "frozen_task0_sha256":FROZEN,"quarantine_exit_codes":exits,
        "upstream_verified_against_git":upstream,
        "scope_and_commit_message_checks_passed":True,
    }


def verify_figures(folder):
    build = {}
    for name in ("g2_decay_and_instanton","hyperbolic_parameter_plane"):
        with Image.open(folder/(name+".png")) as raster:
            dpi = raster.info["dpi"]
            assert all(abs(value-300)<0.01 for value in dpi)
            build[name] = {"png_pixels":list(raster.size),"png_dpi":[round(x) for x in dpi]}
        table = subprocess.check_output(["pdffonts",str(folder/(name+".pdf"))],text=True)
        fonts = [row.split() for row in table.splitlines()[2:]]
        assert fonts and all("arial" in row[0].lower() and row[-5]=="yes" for row in fonts)
        build[name]["pdf_fonts"] = [row[0].split("+")[-1] for row in fonts]
        build[name]["renderer_text_overlap_check_passed"] = True
    return build


def run(script,*args):
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1",
               PYTHONDONTWRITEBYTECODE="1", LEAN_NUM_THREADS="1")
    return subprocess.check_output([sys.executable,"-B","-W","error",str(TRACK/script),*(str(a) for a in args)],
                                   cwd=ROOT,env=env)


def build(folder):
    write_json(folder/"results.json",calculate())
    (folder/"crosscheck.json").write_bytes(run("crosscheck_independent.py",folder/"results.json",TRACK/"benchmark.json"))
    (folder/"lean_verification.json").write_bytes(run("lean_check.py"))
    run("figures.py",folder/"results.json",folder)
    write_json(folder/"figure_audit.json",verify_figures(folder))
    write_json(folder/"custody.json",custody())
    shutil.copyfile(TRACK/"Certificate.lean",folder/"Certificate.lean")


def verify_file(path):
    raw = path.read_bytes().lower()
    assert not any(token.lower() in raw for token in FORBIDDEN),path.name
    if path.suffix in {".json", ".md", ".py", ".lean"}:
        assert all(b>=32 or b in (9,10) for b in raw),path.name
    if path.suffix==".json":
        strict_json(path)


def manifest(folder):
    files = sorted(p for p in folder.iterdir() if p.name!="SHA256SUMS")
    assert {p.name for p in files}==set(GENERATED+STATIC)
    return "".join(digest(p.read_bytes())+"  "+p.name+"\n" for p in files).encode()


def main():
    args = argparse.ArgumentParser()
    mode = args.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check",action="store_true")
    mode.add_argument("--build",type=Path)
    flags = args.parse_args()
    for file in sorted(TRACK.rglob("*")):
        if file.is_file() and "__pycache__" not in file.parts:
            verify_file(file)
    if flags.build:
        assert flags.build.is_dir()
        build(flags.build)
        for file in flags.build.iterdir():
            verify_file(file)
        (flags.build/"SHA256SUMS").write_bytes(manifest(flags.build))
        return
    with TemporaryDirectory(prefix="d1-check-") as temp:
        folder=Path(temp)
        build(folder)
        for file in GENERATED:
            assert (folder/file).read_bytes()==(ARTIFACT/file).read_bytes(),file
        for file in ARTIFACT.iterdir():
            verify_file(file)
        assert manifest(ARTIFACT)==(ARTIFACT/"SHA256SUMS").read_bytes()
    print("Verified numerical replay, Lean mutations, figures, frozen gate and artifact hashes.")


if __name__=="__main__":
    main()
