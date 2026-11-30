"""Wave 0: Modal SDPB (3.1.0-amd64) + B200/H100 GPU & Volume Smoke Tests."""

from __future__ import annotations

import json
import os
import subprocess
import time
from pathlib import Path

import modal

APP_NAME = "nonstring-4d-graviton-smoke"
ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/nonstring-4d-graviton-finish-2026-11-29"
)

app = modal.App(APP_NAME)
vol = modal.Volume.from_name("nonstring-4d-graviton-vol", create_if_missing=True)

sdpb_image = (
    modal.Image.from_registry("bootstrapcollaboration/sdpb:3.1.0-amd64")
    .run_commands(
        "apk add --no-cache python3 py3-pip py3-numpy py3-scipy",
        "pip3 install --no-cache-dir --break-system-packages mpmath sympy",
        "ln -sf /usr/bin/python3 /usr/local/bin/python",
    )
)

gpu_image = (
    modal.Image.debian_slim(python_version="3.12")
    .uv_pip_install("torch", "numpy", "scipy", "cvxpy", "clarabel", "mpmath", "matplotlib")
)


def _run(cmd: list[str], cwd: str | None = None) -> tuple[int, str]:
    p = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return p.returncode, p.stdout


@app.function(image=sdpb_image, cpu=8.0, memory=16384, timeout=600, volumes={"/results": vol})
def sdpb_smoke() -> dict:
    info: dict = {}
    for tool in ("pmp2sdp", "sdpb", "mpirun", "python3"):
        rc, out = _run(["which", tool])
        info[f"which_{tool}"] = out.strip() if rc == 0 else f"ERR:{out.strip()}"

    _, pmp_help = _run(["pmp2sdp", "--help"])
    _, sdpb_help = _run(["sdpb", "--help"])
    info["pmp2sdp_help"] = pmp_help[:2000]
    info["sdpb_help"] = sdpb_help[:2000]

    # Locate any test/example files bundled in image for exact schema confirmation
    _, find_ex = _run(["sh", "-c", "find / -maxdepth 4 \\( -name '*pmp*' -o -name '*sdp*' -o -name '*.json' \\) 2>/dev/null | head -n 40"])
    info["bundled_hints"] = find_ex

    # Try standard SDPB 3.x PMP JSON format:
    # Minimize b . y subject to norm . y = 1 and M_j(x) >= 0 for x >= 0.
    # Problem: Maximize (-y0) = Minimize y0, with norm=[0, 1] -> y1 = 1,
    # M_0(x): [y0 - y1 + 0.5*x >= 0] => min y0 = 1.0 (achieved at x=0 since y1=1).
    # M_1(x): [y1 >= 0] -> constant block.
    work = Path("/tmp/sdpb_smoke")
    work.mkdir(parents=True, exist_ok=True)
    pmp_json = {
        "objective": ["0", "-1", "0"],  #Wait: test convention carefully below!
    }
    # In SDPB dual formulation (standard bootstrap):
    # Maximize b . y subject to n . y = 1 and M_j(x) >= 0
    # Dualize: if objective = [0, 1] and normalization = [1, 0], let y = (y0, y1):
    # n . y = y0 = 1; maximize y1 subject to (2 - y1) + x >= 0  -> y1_max = 2.0!
    pmp_json = {
        "objective": ["0", "1"],
        "normalization": ["1", "0"],
        "PositiveMatrixWithPrefactorArray": [
            {
                "prefactor": {"base": "0.5", "constant": "1", "poles": []},
                "polynomials": [[[["2", "1"], ["-1", "0"]]]],
            }
        ],
    }
    pmp_path = work / "test_pmp.json"
    pmp_path.write_text(json.dumps(pmp_json))
    sdp_dir = work / "sdp"
    rc_p, out_p = _run(["pmp2sdp", "-p", "256", "-i", str(pmp_path), "-o", str(sdp_dir)])
    info["pmp2sdp_rc"] = rc_p
    info["pmp2sdp_out"] = out_p[:2000]

    out_dir = work / "out"
    rc_s = -1
    out_s = ""
    out_txt = ""
    if rc_p == 0:
        rc_s, out_s = _run([
            "mpirun", "--allow-run-as-root", "-n", "4",
            "sdpb", "--precision=256", f"--sdpDir={sdp_dir}", f"--outDir={out_dir}",
            "--dualityGapThreshold=1e-40", "--primalErrorThreshold=1e-40", "--dualErrorThreshold=1e-40",
        ])
        out_file = out_dir / "out.txt"
        if out_file.exists():
            out_txt = out_file.read_text()
    info["sdpb_rc"] = rc_s
    info["sdpb_stdout"] = out_s[:2000]
    info["sdpb_out_txt"] = out_txt

    with open("/results/smoke_sdpb.json", "w") as f:
        json.dump(info, f, indent=2)
    vol.commit()
    return info


@app.function(
    image=gpu_image,
    gpu=["B200", "H100"],
    cpu=8.0,
    memory=32768,
    timeout=600,
    volumes={"/results": vol},
)
def gpu_smoke() -> dict:
    import clarabel
    import cvxpy as cp
    import mpmath as mp
    import numpy as np
    import torch

    t0 = time.time()
    cuda_ok = torch.cuda.is_available()
    dev_name = torch.cuda.get_device_name(0) if cuda_ok else "CPU"
    vram_gb = (torch.cuda.get_device_properties(0).total_memory / (1024**3)) if cuda_ok else 0.0

    # Benchmark FP64 matmul throughput
    n = 4096
    A = torch.randn((n, n), dtype=torch.float64, device="cuda" if cuda_ok else "cpu")
    B = torch.randn((n, n), dtype=torch.float64, device="cuda" if cuda_ok else "cpu")
    if cuda_ok:
        torch.cuda.synchronize()
    tm0 = time.time()
    for _ in range(5):
        C = A @ B
    if cuda_ok:
        torch.cuda.synchronize()
    dt = time.time() - tm0
    tflops_fp64 = (5.0 * 2.0 * (n ** 3) / dt) / 1e12

    # Clarabel quick SOCP check
    x = cp.Variable(2)
    prob = cp.Problem(cp.Minimize(x[0] + 2 * x[1]), [cp.norm(x) <= 1])
    prob.solve(solver=cp.CLARABEL)

    info = {
        "cuda_ok": cuda_ok,
        "device_name": dev_name,
        "vram_gb": round(vram_gb, 2),
        "fp64_tflops": round(tflops_fp64, 2),
        "clarabel_status": str(prob.status),
        "clarabel_opt": float(prob.value),
        "mpmath_pi_digits": len(str(mp.mpf(mp.pi))),
        "elapsed_sec": round(time.time() - t0, 3),
    }
    with open("/results/smoke_gpu.json", "w") as f:
        json.dump(info, f, indent=2)
    vol.commit()
    return info


@app.local_entrypoint()
def main():
    ART_DIR.mkdir(parents=True, exist_ok=True)
    h_sdpb = sdpb_smoke.spawn()
    h_gpu = gpu_smoke.spawn()
    res_sdpb = h_sdpb.get()
    res_gpu = h_gpu.get()
    (ART_DIR / "smoke_sdpb.json").write_text(json.dumps(res_sdpb, indent=2))
    (ART_DIR / "smoke_gpu.json").write_text(json.dumps(res_gpu, indent=2))
    print("=== GPU SMOKE ===")
    print(json.dumps(res_gpu, indent=2))
    print("=== SDPB SMOKE ===")
    print("which_sdpb:", res_sdpb.get("which_sdpb"))
    print("pmp2sdp_rc:", res_sdpb.get("pmp2sdp_rc"), res_sdpb.get("pmp2sdp_out", "")[:400])
    print("sdpb_rc:", res_sdpb.get("sdpb_rc"))
    print("out.txt:\n", res_sdpb.get("sdpb_out_txt", ""))
