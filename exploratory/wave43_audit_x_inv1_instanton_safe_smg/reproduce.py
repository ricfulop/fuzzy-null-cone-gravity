"""Regenerate the independent audit records and figures, or compare with --check."""
import os

THREAD_LIMITS = ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS",
                 "NUMEXPR_NUM_THREADS","BLIS_NUM_THREADS")
for key in THREAD_LIMITS:
    os.environ[key] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
os.environ["ELAN_OFFLINE"] = "1"

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
RECORDS = ("custody","mechanism_1a","mechanism_1b","lean","verdict")
FIGURES = ("mirror-gap-and-ward","slab-gap-and-solvers")
COMPUTED = [f"results/{name}.json" for name in RECORDS]+[f"figures/{name}.{ext}"
              for name in FIGURES for ext in ("pdf","png")]


def dump(value):
    return json.dumps(value,indent=2,sort_keys=True,allow_nan=False)+"\n"


def produce(directory, a, b, lean):
    import custody
    import evaluate
    import figures
    from verdict import decide

    a,b = (json.loads(dump(x)) for x in (a,b))
    static = custody.static()
    live = custody.check_live(HERE/"results/target")
    flags = evaluate.score(static,live,a,b)
    verdict = {"frozen_verdict":decide(flags),"evidence":flags,"remote_spend_usd":0}
    results = dict(zip(RECORDS,({**static,"target_live":live},a,b,lean,verdict)))
    (directory/"results").mkdir(parents=True,exist_ok=True)
    for name,data in results.items():
        (directory/"results"/f"{name}.json").write_text(dump(data))
    figures.draw(directory/"figures",a,b)
    return verdict["frozen_verdict"]


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    action = cli.add_mutually_exclusive_group()
    action.add_argument("--check",action="store_true")
    action.add_argument("--target-live",action="store_true",help="Repeat only the pinned target commands.")
    args = cli.parse_args()
    with TemporaryDirectory(dir=HERE,prefix=".audit-tmp-") as scratch:
        os.environ["TMPDIR"] = scratch
        os.environ["MPLCONFIGDIR"] = str(Path(scratch)/"mpl")
        if args.target_live:
            import custody
            custody.target_live(HERE/"results/target",os.environ.copy())
            print(dump(custody.check_live(HERE/"results/target")),end="")
            return
        import lean_verify
        import mirror
        import slab
        a = mirror.audit()
        b = slab.audit()
        lean = lean_verify.audit()
        output = Path(scratch)/"regen" if args.check else HERE
        verdict = produce(output,a,b,lean)
        if args.check:
            changes = [name for name in COMPUTED if (output/name).read_bytes() != (HERE/name).read_bytes()]
            if changes:
                raise SystemExit(f"Regenerated files differ: {changes}")
            print(f"{len(COMPUTED)}/{len(COMPUTED)} computed files verified byte for byte. {verdict}.")
        else:
            print(verdict)


if __name__ == "__main__":
    main()
