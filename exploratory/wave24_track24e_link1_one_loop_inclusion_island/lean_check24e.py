"""Compile lean/Link1.lean (pure Init, Lean 4.36), audit axioms, run live mutations, write lean/status.json."""
import os
import re
import subprocess
import time

import common24e as c

LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
THEOREMS = ("fail_of_mem", "corner", "computed_verdict", "grade_flip_to_pass", "any_obstruction_fails",
            "pc1_pass", "pc4_pass", "nc1_reject", "nc2_reject", "nc3_reject")


def lean_env():
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return env


def compile_text(text):
    c.wait_for_load()
    t0 = time.time()
    p = subprocess.run([LEAN, "--stdin"], input=text, capture_output=True, text=True, env=lean_env(),
                       cwd=c.ROOT / "lean")
    return p.returncode, p.stdout + p.stderr, round(time.time() - t0, 1)


def strip_comments(text):
    text = re.sub(r"/-.*?-/", "", text, flags=re.S)
    return re.sub(r"--[^\n]*", "", text)


def mutations(text):
    nc1_row = re.search(r"theorem nc1_reject : rejectCheck row(R\d) N(R\d)", text).group(2)
    m_n = re.search(rf"def N{nc1_row} : Rat := (.+)\n", text)
    first_r = re.search(r"def innerR : List Rat := \[(\(\([^)]*\) / \d+\))", text).group(1)
    return [
        ("verdict_claims_pass", "verdictOf computed = Verdict.conditional",
         "verdictOf computed = Verdict.pass"),
        ("support_times_10", m_n.group(0), f"def N{nc1_row} : Rat := 10 * {m_n.group(1)}\n"),
        ("inner_box_over_1e4", f"def innerR : List Rat := [{first_r}",
         f"def innerR : List Rat := [{first_r} / 10000"),
        ("corner_without_N_nonneg", " (hN : 0 ≤ N)\n", "\n"),
        ("flip_misses_L1g", ".set 6 .certified)", ".set 6 .conditional)"),
    ]


def run():
    path = c.ROOT / "lean" / "Link1.lean"
    text = path.read_text()
    code, out, secs = compile_text(text)
    axioms_src = text.replace("end W24E\n", "".join(f"#print axioms {t}\n" for t in THEOREMS) + "end W24E\n")
    _, ax_out, _ = compile_text(axioms_src)
    used = set()
    for line in ax_out.splitlines():
        m = re.search(r"depends on axioms: \[(.*)\]", line)
        if m:
            used |= {a.strip() for a in m.group(1).split(",") if a.strip()}
    clean = strip_comments(text)
    muts = []
    for name, old, new in mutations(text):
        assert old in text, name
        mc, mo, ms = compile_text(text.replace(old, new, 1))
        first = next((ln for ln in mo.splitlines() if "error" in ln), "")
        muts.append({"name": name, "exit": mc, "has_error": "error" in mo, "live": mc != 0 and "error" in mo,
                     "first_error": re.sub(r"^<stdin>:", "line ", first)[:160], "seconds": ms})
    theorems = len(re.findall(r"^theorem ", clean, flags=re.M))
    return {"lean": "4.36.0 pure Init", "file": "lean/Link1.lean", "exit": code,
            "warnings": out.count("warning"), "errors": out.count("error"), "output": out.strip(),
            "seconds": secs, "theorems": theorems,
            "sorry": len(re.findall(r"\bsorry\b", clean)), "native_decide": len(re.findall(r"native_decide", clean)),
            "axioms_used": sorted(used), "axioms_ok": used <= ALLOWED_AXIOMS,
            "axioms_reported_for": len(re.findall("depends on axioms", ax_out)) + ax_out.count("does not depend on any axioms"),
            "mutations": muts, "live_mutations": sum(m["live"] for m in muts)}


if __name__ == "__main__":
    st = run()
    c.write_json("lean/status.json", st)
    print({k: st[k] for k in ("exit", "warnings", "errors", "theorems", "sorry", "axioms_used",
                              "live_mutations", "seconds")})
