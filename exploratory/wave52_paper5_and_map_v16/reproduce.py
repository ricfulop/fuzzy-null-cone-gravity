"""Verify the documentation, rebuild the PDF and compile the Lean ledger locally."""
import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

import verify_facts as v

THREAD_LIMITS = {name: "1" for name in (
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS",
)}
ENV = dict(os.environ, **THREAD_LIMITS, SOURCE_DATE_EPOCH="1796860800", FORCE_SOURCE_DATE="1")


def run(*arguments, cwd=None, expected=None):
    result = subprocess.run(arguments, cwd=cwd, env=ENV, timeout=60,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if expected is not None and result.returncode != expected:
        raise ValueError(f"{arguments[0]} exited {result.returncode}\n{result.stdout}")
    return result


def lean_tool():
    installed = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    command = str(installed) if installed.exists() else shutil.which("lean")
    v.require(command is not None, "Lean 4.36.0 must be installed")
    v.require("version 4.36.0," in run(command, "--version", expected=0).stdout, "wrong Lean version")
    return command


def check_lean():
    lean = lean_tool()
    source = (v.HERE / "lean/Wave52DocsLedger.lean").read_text()
    v.require(not re.search(r"^\s*import\b|\bsorry\b", source, re.M), "Lean imports or sorry")
    theorems = list(re.finditer(r"^theorem (\w+).*? = (\d+) := by decide$", source, re.M))
    v.require(len(theorems) == len(re.findall(r"^theorem ", source, re.M)), "missing mutant")
    with TemporaryDirectory() as directory:
        draft = Path(directory) / "Ledger.lean"
        audit = "\n".join(f"#print axioms Wave52DocsLedger.{match[1]}" for match in theorems)
        draft.write_text(source + audit + "\n")
        output = run(lean, "-j1", "-DwarningAsError=true", draft.name, cwd=directory, expected=0).stdout
        v.require(output.count("does not depend on any axioms") == len(theorems),
                  "unexpected axiom dependency")
        for match in theorems:
            left, right = match.span(2)
            draft.write_text(source[:left] + str(int(match[2]) + 1) + source[right:])
            result = run(lean, "-j1", "-DwarningAsError=true", draft.name, cwd=directory)
            v.require(result.returncode == 1 and "is false" in result.stdout,
                      f"mutant did not fail semantically: {match[1]}\n{result.stdout}")
    return len(theorems)


def pdf_build(write=False):
    source = v.HERE / "paper5"
    with TemporaryDirectory() as directory:
        tmp = Path(directory)
        for name in ("paper5_preprint.tex", "references.bib", "figures"):
            if (source / name).is_dir():
                shutil.copytree(source / name, tmp / name)
            else:
                shutil.copyfile(source / name, tmp / name)
        arguments = ("pdflatex", "-shell-restricted", "-interaction=nonstopmode", "-halt-on-error", "paper5_preprint.tex")
        run(*arguments, cwd=tmp, expected=0)
        run("bibtex", "paper5_preprint", cwd=tmp, expected=0)
        run(*arguments, cwd=tmp, expected=0)
        run(*arguments, cwd=tmp, expected=0)
        log = (tmp / "paper5_preprint.log").read_text()
        diagnostics = re.findall(r"^.*(?:Overfull|undefined references?|(?:LaTeX|Package \w+) Warning).*$|^!.*$", log, re.M)
        v.require(not diagnostics, "unresolved TeX diagnostics: " + "\n".join(diagnostics))
        for name in v.FIGURES:
            output = run("pdffonts", f"figures/{name}", cwd=tmp, expected=0).stdout
            fonts = output.splitlines()[2:]
            v.require(fonts and all("Arial" in line.split()[0] and line.split()[-5] == "yes"
                                     for line in fonts), f"figure font: {name}")
        pdf = (tmp / "paper5_preprint.pdf").read_bytes()
        if write:
            (source / "paper5_preprint.pdf").write_bytes(pdf)
        else:
            v.require(pdf == (source / "paper5_preprint.pdf").read_bytes(),
                      "compiled PDF differs from delivery copy")


def check_browser():
    chrome = (shutil.which("chromium") or shutil.which("google-chrome")
              or "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome")
    v.require(Path(chrome).exists(), "Chrome or Chromium is needed to exercise map controls")
    with TemporaryDirectory() as directory:
        root = Path(directory)
        doc = (v.HERE / v.MAP).read_text()
        browser_test = (v.HERE / "tests/browser_check.js").read_text()
        doc = doc.replace("</script>\n</body>", f"\n{browser_test}\n</script>\n</body>")
        probe = root / "probe.html"
        probe.write_text(doc)
        result = run(chrome, "--headless", "--disable-gpu", "--disable-background-networking",
                     "--disable-component-update", "--host-resolver-rules=MAP * ~NOTFOUND", "--no-first-run", "--no-default-browser-check",
                     f"--user-data-dir={root / 'profile'}", "--dump-dom", probe.as_uri(), expected=0)
        v.require('data-browser-check="passed"' in result.stdout,
                  "browser controls failed: " + "\n".join(
                      line for line in result.stdout.splitlines() if "browser-test" in line)[:2000])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--build-pdf", action="store_true")
    args = parser.parse_args()
    if args.build_pdf:
        pdf_build(write=True)
        return
    v.check()
    lean_count = check_lean()
    pdf_build()
    check_browser()
    print(f'{v.facts()["lean_total"]} campaign theorems. Ledger {lean_count}/{lean_count} theorems, '
          f'{lean_count}/{lean_count} semantic mutations rejected. PDF and browser replay passed.')


if __name__ == "__main__":
    main()
