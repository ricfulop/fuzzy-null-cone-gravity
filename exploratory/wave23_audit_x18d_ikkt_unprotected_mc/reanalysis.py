"""Audit the immutable 18D data objects and summarize independent runs."""
import csv
from collections import defaultdict
from hashlib import sha256
from io import BytesIO, StringIO
from pathlib import Path
import json
import math
import subprocess
import zipfile

import numpy as np
from scipy.integrate import quad

HERE = Path(__file__).resolve().parent
TRACK = "6d56f1291719e46f6a39fdf8567534863c80eb33"
SOURCE = "exploratory/wave18_track18d_ikkt_unprotected_mc/"
LOC = "8cdf148:exploratory/wave17_audit_x17d_ikkt_polarized_localization/sector_table.tsv"
NAMES = ("X3", "X10", "gate", "W1", "W2", "cos", "sin", "gate_imag",
         "X3_literal", "X10_literal", "gate_literal", "SB", "cross")
PUBLIC_NAMES = ("TrX3sq_sym", "TrX10sq_sym", "Trphi2_sym",
                "W1_SB_plus_3Om2_128_Trphi2", "W2_virial_plus_tm", "cos_theta",
                "sin_theta", "Trphi2_sin_over_cos", "TrX3sq_lit", "TrX10sq_lit",
                "Trphi2_lit", "SB", "TrX3X10_cos")


def blob(ref):
    return subprocess.check_output(["git", "show", ref], cwd=HERE)


def archived(path):
    return blob(TRACK + ":" + SOURCE + path)


def write_json(path, payload):
    path.write_text(json.dumps(payload, allow_nan=False, indent=2) + "\n")


def localization():
    groups = defaultdict(list)
    for r in csv.DictReader(StringIO(blob(LOC).decode()), delimiter="\t"):
        groups[r["N"], float(r["omega"])].append((r["sector"], float(r["z_audit"]),
                                                float(r["trphi2_audit"])))
    out = {}
    for (n, omega), terms in sorted(groups.items()):
        z = math.fsum(x[1] for x in terms)
        out[f"{n}:{omega:g}"] = {"mean": math.fsum(w*c for _, w, c in terms)/z,
                                "fractions": {k: w/z for k, w, _ in terms},
                                "conditional": {k: c for k, _, c in terms}}
    return out


def su2_target(omega):
    # Eq. (4.2) of 2411.18678v2: x is three times the relative trivial-sector modulus.
    def density(x):
        y = x*x
        saddle_measure = (4+y)**3 * y / ((1+y)**3 * (9+y))
        return saddle_measure * math.exp(-3*omega**4*y/16384)

    z = 2*quad(density, 0, math.inf)[0]
    second = 2*quad(lambda x: x*x*density(x), 0, math.inf)[0]
    irrep = 375*math.pi/256 * math.exp(27*omega**4/16384)
    return (omega**2/128) * (9*irrep-second) / (irrep+z)


def ips(x):
    centered = x - np.mean(x)
    fft = np.fft.rfft(centered, n=2**(2*len(x)-1).bit_length())
    cov = np.fft.irfft(fft * fft.conj())[:len(x)] / len(x)
    if cov[0] < 1e-32:
        return 0.0, 0.5
    # Initial monotone positive adjacent pairs of autocovariances.
    end = 2 * (len(cov)//2)
    pair = cov[:end:2] + cov[1:end:2]
    stops = np.flatnonzero(pair <= 0)
    pair = np.minimum.accumulate(pair[:stops[0] if len(stops) else len(pair)])
    lr = max(cov[0] * 0.02, -cov[0] + 2 * pair.sum())
    return float(lr), float(lr / (2 * cov[0]))


def jackknife(blocks):
    if len(blocks) < 2:
        return None
    stays = blocks.sum(axis=0) - blocks
    theta = stays[:, 0] / stays[:, 1]
    return float(np.sqrt((len(theta)-1) * np.var(theta)))


def estimate(parts):
    sizes = [len(p) for p in parts]
    total = np.concatenate(parts).sum(axis=0)
    value = total[0] / total[1]
    lr, tau = zip(*(ips(p[:, 0] - value*p[:, 1]) for p in parts))
    corr_err = np.sqrt(np.dot(lr, sizes)) / abs(total[1])
    whole = jackknife(np.array([p.sum(axis=0) for p in parts]))
    curve = {}
    for b in (16, 32, 64, 128, 256, 512, 937, 1024, 1875, 2048, 3750, 4096):
        if min(sizes) // b < 2:
            break
        blocks = np.concatenate([p[:len(p)//b*b].reshape(-1,b,2).sum(axis=1)
                                 for p in parts])
        if len(blocks) >= 8:
            curve[str(b)] = jackknife(blocks)
    primary = max(corr_err, whole or 0)
    return {"mean": float(value), "se": float(primary), "ips_se": float(corr_err),
            "tau": list(tau), "whole_chain_jk": whole, "block_jk": curve,
            "count": sum(sizes)}


def pairs(phase, x3, x10, w1, w2, extras=None):
    weight = phase.real
    xdiff = x3-x10
    all_o = {"X3": x3, "X10": x10, "gate": xdiff, "W1": w1, "W2": w2}
    if extras:
        all_o.update(extras)
    result = {k: np.column_stack([(o*phase).real, weight]) for k, o in all_o.items()}
    result.update({"cos": np.column_stack([weight, np.ones(len(weight))]),
                   "sin": np.column_stack([phase.imag, np.ones(len(weight))]),
                   "gate_imag": np.column_stack([xdiff * phase.imag, weight]),
                   "W2_drop_imag": np.column_stack([w2.real * weight, weight]),
                   "gate_unweighted": np.column_stack([xdiff, np.ones(len(weight))])})
    return result


def combine(groups, name):
    a, b = (groups[s][name] for s in ("A", "B"))
    va, vb = a["se"]**2, b["se"]**2
    return {"mean": (a["mean"]*vb + b["mean"]*va)/(va+vb),
            "se": math.sqrt(va*vb/(va+vb)),
            "z_ab": (a["mean"]-b["mean"]) / math.sqrt(va+vb),
            "a_weight": vb/(va+vb)}


def summarize(chains):
    return {key: estimate([p[key] for p in chains]) for key in chains[0]}


def ranges(marker):
    transitions = np.flatnonzero(np.diff(np.r_[False, marker, False]))
    return [[int(s)+1, int(e)] for s, e in transitions.reshape(-1,2) if e-s >= 20]


def stable_intervals(marker):
    changes = sorted([(start, True) for start, _ in ranges(marker)] +
                     [(start, False) for start, _ in ranges(~marker)])
    intervals = []
    current = None
    for start, inside in changes:
        if inside and current is None:
            current = start
        elif not inside and current is not None:
            intervals.append([current, start-1])
            current = None
    if current is not None:
        intervals.append([current, len(marker)])
    return intervals


def archive_results():
    manifest = json.loads(archived("runs/manifest.json"))
    published = json.loads(archived("results/results.json"))["omegas"]
    cpu = 0
    listed = {}
    raw = defaultdict(list)
    validation = {}
    starts = {}
    d32 = []
    for run in manifest["runs"]:
        data = archived(run["file"])
        with np.load(BytesIO(data), allow_pickle=False) as z:
            meta = json.loads(str(z["meta"]))
            assert meta["nmeas_done"] == meta["nmeas_target"] == run["nmeas"]
            cpu += meta["cpu_s"]
            phase = z["phase"]
            tr2 = z["tr2"]
            x3, x10 = tr2[:, :3].mean(axis=1), tr2[:, 3:].mean(axis=1)
            s4, s3, s2 = z["S4"], z["S3"], z["S2"]
            sb = s4+s3+s2
            w1 = sb + 3*run["Omega"]**2/128 * (x3-x10)
            w2 = 4*s4+3*s3+2*s2+z["tm"]
            u, v = tr2[:,2], tr2[:,9]
            obs = pairs(phase, x3, x10, w1, w2, dict(
                X3_literal=u, X10_literal=v, gate_literal=u-v, SB=sb, cross=z["x3x10"]))
            k = f'{run["Omega"]:g}'
            listed[run["id"]] = {"role": run["role"], "seed": run["seed"],
                                "omega": k, "start": run["start"], "cpu_s": meta["cpu_s"],
                                "sha256": sha256(data).hexdigest(),
                                "zip_date": list(zipfile.ZipFile(BytesIO(data)).infolist()[0].date_time)}
            if run["role"] == "production":
                raw[k, run["sampler"]].append(obs)
            elif run["role"] == "validation_su2":
                validation[k, run["sampler"]] = summarize([obs])
                target = su2_target(run["Omega"])
                validation[k,run["sampler"]]["target"] = target
                gate = validation[k,run["sampler"]]["gate"]
                gate["z_target"] = (gate["mean"]-target)/gate["se"]
            elif run["role"] == "sector_start":
                radial = x3 > 10
                sustained = ranges(radial)
                starts[run["id"]] = {"runs_over_X3_10": sustained,
                                    "first_half_gate": estimate([obs["gate"][:len(x3)//2]]),
                                    "last_half_gate": estimate([obs["gate"][len(x3)//2:]])}
                if sustained and sustained[-1][1] == len(x3):
                    first = sustained[-1][0]
                    start = first-1 + 100
                    starts[run["id"]]["settled_tail"] = {
                        key:estimate([values[start:]]) for key,values in obs.items()}
                if run["id"].startswith("d2_"):
                    d32.append(run["id"])
            else:
                raise ValueError(run["role"])
    loc = localization()
    results = {}
    for k in ("2", "4.2", "8"):
        g = {s: summarize(raw[k,s]) for s in ("A", "B")}
        common = [n for n in NAMES if min(g[s][n]["se"] for s in ("A", "B")) > 0]
        summary = {n: combine(g, n) for n in common + ["W2_drop_imag", "gate_unweighted"]}
        targets = {"gate": loc["3:"+k]["mean"], "W1": 36, "W2": 144}
        for n, t in targets.items():
            for group in (*g.values(), summary):
                group[n]["z_target"] = (group[n]["mean"]-t)/group[n]["se"]
        error_rel = {s: {n: g[s][n]["se"] / published[k]["samplers"][s]["estimates"][old]["error"]
                         for n, old in zip(NAMES, PUBLIC_NAMES)} for s in ("A","B")}
        corr = {}
        for s in ("A", "B"):
            joint = [np.column_stack([r[n][:,0] - g[s][n]["mean"]*r[n][:,1]
                                      for n in ("gate", "W1", "W2")])
                     for r in raw[k,s]]
            block = 256
            batch = np.concatenate([p[:len(p)//block*block].reshape(-1,block,3).mean(axis=1)
                                    for p in joint])
            corr[s] = np.corrcoef(batch.T).tolist()
        results[k] = {"by_sampler":g, "combined":summary,
                      "se_relative_to_18d":error_rel, "joint_block_corr":corr}
    paths = subprocess.check_output(["git","ls-tree","--full-tree","-r","--name-only",
                                    TRACK,"--",SOURCE+"pilots",SOURCE+"runs/superseded"],
                                    cwd=HERE, text=True).splitlines()
    ancillary = defaultdict(float)
    for path in paths:
        if path.endswith(".npz"):
            with np.load(BytesIO(blob(TRACK+":"+path)),allow_pickle=False) as z:
                ancillary["pilots" if "/pilots/" in path else "superseded"] += json.loads(str(z["meta"]))["cpu_s"]
    return {"targets":loc, "results":results, "n_runs":len(listed), "runs":listed,
            "cpu_hours_from_active_runs":cpu/3600,
            "cpu_hours_active_and_pilots":(cpu+ancillary["pilots"])/3600,
            "cpu_hours_superseded":ancillary["superseded"]/3600,
            "sector_starts":starts, "d32":d32,
            "validation": {k+":"+s:r for (k,s),r in validation.items()}}


def independent_results(directory):
    results, pool = {}, []
    for path in sorted(directory.glob("o*.npz")):
        with np.load(path,allow_pickle=False) as z:
            rows = z["rows"]
            meta = json.loads(str(z["metadata"]))
        used = rows[800:]
        if len(used) < 200:
            continue
        phase = used[:,3]+1j*used[:,4]
        obs = pairs(phase, used[:,0], used[:,1], used[:,5], used[:,6]+1j*used[:,7])
        bad = ~np.isfinite(rows[:, -1])
        assert (rows[bad, -2] == 0).all() and np.isfinite(rows[:, :-1]).all()
        normalized = rows.astype("<f8", copy=True)
        normalized[bad, -1] = np.inf
        result = {"metadata":meta["config"], "cpu_seconds":meta["cpu_seconds"],
                  "sha256":sha256(path.read_bytes()).hexdigest(), "n":len(rows),
                  "rows_sha256":sha256(normalized.tobytes()).hexdigest(),
                  "nonfinite_rejected_dH":int(bad.sum()),
                  "acceptance":float(used[:,-2].mean()), "estimates":summarize([obs]),
                  "irrep_proxy_ranges":stable_intervals((rows[:,8:11] > 1.2).all(axis=1))}
        if meta["config"]["omega"] == 8 and meta["config"]["block"] != 3:
            bands = result["irrep_proxy_ranges"]
            if (bands and bands[-1][1] == len(rows)
                    and 1000 < bands[-1][0] < len(rows)-400):
                first = bands[0][0]-1-800
                settled = bands[-1][0]-1-800+200
                if first >= 200:
                    result["marker_before"] = {k:estimate([v[:first]]) for k,v in obs.items()}
                result["marker_after"] = {k:estimate([v[settled:]]) for k,v in obs.items()}
        results[path.name] = result
        if meta["config"]["omega"] == 4.2:
            pool.append(obs)
    return {"chains":results, "pool_4p2":summarize(pool) if pool else {}}


if __name__ == "__main__":
    write_json(HERE/"archive_results.json", archive_results())
    if (HERE/"chains").exists():
        write_json(HERE/"independent_results.json", independent_results(HERE/"chains"))
