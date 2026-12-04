"""Verify the archived source tree, dossier chronology, and live handoff mutations."""
import copy
import json
import subprocess
import sys
from datetime import datetime, timezone

import numpy as np

from audit_io import BASE, CACHE, SCRATCH, SNAPSHOT, TIP, TRACK, digest, load, pinned, save

DOSSIERS = {
    "8216e2a": "falsifier_dossier_v2.json",
    "fb28edf": "falsifier_dossier_v2_1_addendum.json",
    "c094be6": "falsifier_dossier_v2_2_addendum.json",
}

def git(*args):
    return subprocess.check_output(["git",*args],text=True).strip()


def verify_registered_calibration():
    archive = load("cosmo_calibration_results.json")
    threshold = load("falsifier_dossier_v2.json")["entries"][1]["thresholds"]["A_L_robust_preference_one_sided_p"]
    complement = .0228
    output = {}
    for sn in ("Union3","DES-SN5YR","Pantheon+"):
        marginal, emulator = {}, {}
        for combo in ("C2","C3","C4","C5","C6"):
            ref = archive[f"{combo}|{sn}"]
            observed = ref["Q_exact_fit"]
            grid_observed = ref["Q_emulator"]
            with np.load(CACHE/"cosmo"/f"qsim_{combo}_{sn}.npz",allow_pickle=False) as draws:
                tails, conservative = [], []
                for null,reg in ref["nulls"].items():
                    q = draws[null]
                    assert len(q)==20000
                    c = int(np.sum(q>=observed))
                    ce = int(np.sum(q>=grid_observed))
                    assert c==reg["Q_exact"]["exceed"]
                    assert ce==reg["Q_emulator"]["exceed"]
                    tails.append((c+1)/(len(q)+1))
                    conservative.append((max(c,ce)+1)/(len(q)+1))
            marginal[combo] = max(tails)
            emulator[combo] = max(conservative)
            assert marginal[combo] == ref["sup_p"]["p"]
        def verdict(values):
            p = min(values)
            return "preference" if p<=threshold else "falsified" if p>complement else "undetermined"
        output[sn] = {
            "registered_p":marginal,
            "conservative_p":emulator,
            "registered_decision":verdict(marginal.values()),
            "conservative_decision":verdict(emulator.values()),
            "registered_decision_without_C6":verdict(v for k,v in marginal.items() if k!="C6"),
        }
    return output


def check_revival_bounds():
    bank = load("bank_summary.json")
    posterior = load("remnant_posterior.json")
    relay = load(DOSSIERS["c094be6"])["window_caveat"]["injection_train_check"]
    prereg_bank = load(DOSSIERS["8216e2a"])["entries"][0]["bank"]
    output = {}
    for event, fid_spin in (("GW150914",.69),("GW190519_153544",.79)):
        info = bank["events"][event]
        draws = posterior[event]["draws"]
        scale = np.array(draws["Mf_det"])/info["Mf_det_median"]
        spin = np.array(draws["af"])
        def frequency(a):
            return 1.5251-1.1568*(1-a)**.1292
        def wall(eps,a):
            gap = np.sqrt(1-a*a)
            outer,inner = 1+gap,1-gap
            x = eps*outer
            return np.abs(outer+x+outer/gap*np.log(x/2)-inner/gap*np.log(gap+x/2))
        stretch = scale*frequency(fid_spin)/frequency(spin)
        latest = 0.
        for family, classification in (("primary_family","conditional_injection"),
                                       ("thermal_family","separate_threshold_sensitive"),
                                       ("null_controls","null_control")):
            rows = [r for r in bank["rows"] if r["event"]==event and r["use"]==classification]
            assert [r["id"] for r in rows]==prereg_bank[family]["rows"][event]
            if classification=="null_control":
                continue
            for row in rows:
                delta = wall(row["epsilon"],spin)-wall(row["epsilon"],fid_spin)
                for pulse in row["pulses"]:
                    end = (scale*info["sec_per_M"]*(pulse["delay_M"]+2*pulse["n"]*delta)
                           + stretch*pulse["support_rel_delay_s"][1])
                    latest = max(latest,float(end.max()))
        revival = relay[event]["first_revival_s"]
        assert latest+.05<revival
        output[event]={"posterior_draws":len(spin),"end_over_all_draws_including_50ms_margin_s":latest+.05,
                       "revival_s":revival}
    return output


def verify(pristine):
    for target in (TIP,"HEAD"):
        assert subprocess.run(["git","merge-base","--is-ancestor",BASE,target]).returncode==0
        for bad in ("c3c4dca","a0a5f68","417c8be"):
            assert subprocess.run(["git","merge-base","--is-ancestor",bad,target]).returncode==1
    mirror = SCRATCH / "wave17-track17f-calibrated-echo-cosmo-2026-12-03"
    if pristine:
        subprocess.run(["diff","-r",str(SNAPSHOT),str(mirror)],check=True)
    controls = {}
    source_text_count = 0
    for p in SNAPSHOT.rglob("*"):
        if p.is_file() and p.suffix in (".txt",".json",".jsonl",".tsv",".lean",".py",".md",".sh"):
            source_text_count += 1
            contents = p.read_text()
            found = [i for i,c in enumerate(contents) if ord(c)<32 and c not in {"\n","\t"} or 127<=ord(c)<=159]
            if found:
                controls[str(p.relative_to(SNAPSHOT))]=found[:10]
    frozen = {}
    for ref,name in DOSSIERS.items():
        frozen[ref]={"file":name,"sha256":digest(SNAPSHOT/name),
                     "unchanged_at_tip":git("rev-parse",f"{ref}:{TRACK}/{name}")==git("rev-parse",f"{TIP}:{TRACK}/{name}"),
                     "commit_utc":datetime.fromisoformat(git("show","-s","--format=%cI",ref)).astimezone(timezone.utc).isoformat()}
    assert all(v["unchanged_at_tip"] for v in frozen.values())
    v21,v22 = [load(name) for name in list(DOSSIERS.values())[1:]]
    assert v21["amends"]["sha256"]==frozen["8216e2a"]["sha256"]
    assert [p["sha256"] for p in v22["amends"]]==[frozen[ref]["sha256"] for ref in ("8216e2a","fb28edf")]
    results = ("echo_onsource.json","echo_results.json","cosmo_fit_results.json","cosmo_calibration_results.json")
    first_commits={r:git("log","--diff-filter=A","--format=%h",TIP,"--",":(top)"+TRACK+"/"+r) for r in results}
    assert set(first_commits.values())=={TIP[:7]}
    logs={}
    for stage in ("background","onsource","cosmo_lcdm","calib_c1c5","supp_c1c5","cosmo_lcdm_c6","calib_c6"):
        p=CACHE/"logs"/f"{stage}.log"
        logs[stage]=datetime.fromtimestamp(p.stat().st_mtime,timezone.utc).isoformat()
    dataset_keys=[name for name in load("data_manifest.json")["inputs"] if name.startswith(
        ("desy","desi","pantheon","sn_data","pr4_","camspec","act_dr6","plik_","simall"))]
    verified={name:digest(pinned(name)) for name in dataset_keys}

    root = SNAPSHOT / "track17f_handoff.json"
    original = root.read_bytes()
    track = json.loads(original)
    fields = [(val,c,f) for c, block in track["cosmology"]["combinations"].items()
              for f,val in block["A_L"].items() if f in ("CPL","nonphantom")]
    min_val,min_combo,min_fit = min(fields)
    max_val,max_combo,max_fit = max(fields)
    targets = [("echo","analyses","primary","events","GW150914","P_primary"),
               ("cosmology","combinations","C4|Union3","sup_p"),
               ("cosmology","combinations",min_combo,"A_L",min_fit),
               ("cosmology","combinations",max_combo,"A_L",max_fit)]
    mutations = []
    try:
        for addr in targets:
            mutated = copy.deepcopy(track)
            endpoint = mutated
            for key in addr[:-1]:
                endpoint=endpoint[key]
            old = endpoint[addr[-1]]
            replacement = old + (.05 if old<1 else -.05 if old==max_val else .05)
            endpoint[addr[-1]] = replacement
            root.write_text(json.dumps(mutated,allow_nan=False))
            run = subprocess.run([sys.executable,"-s","-m","pytest","-p","no:cacheprovider","-W","error","-q",
                                  "test_track17f.py::test_handoff_equals_recomputation"],
                                 cwd=SNAPSHOT,capture_output=True,text=True)
            assert run.returncode==1 and "1 failed" in run.stdout,"Mutation not caught: "+str(addr)+"\n"+run.stdout
            mutations.append({"path":list(addr),"frozen":old,"mutated":replacement,"caught":True})
    finally:
        root.write_bytes(original)
    save("source_audit.json",{"tip":TIP,"base":BASE,"quarantined_ancestors":False,
                             "source_mirror_byte_identical":True,"source_text_files_checked":source_text_count,
                             "text_control_characters":controls,"dossiers":frozen,
                             "bank_and_revival_bounds":check_revival_bounds(),
                             "result_first_commits":first_commits,"local_log_mtimes_utc":logs,
                             "cosmology_input_sha256":verified,"mutations":mutations,
                             "registered_calibration_recount":verify_registered_calibration(),
                             "A_L_CPL_and_nonphantom_actual_range":[min_val,max_val]})


if __name__=="__main__":
    verify("--pristine" in sys.argv)
