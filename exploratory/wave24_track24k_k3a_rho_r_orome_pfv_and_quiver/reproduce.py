"""Replay numerical stages or rebuild report data from the archived evidence."""

import argparse
import subprocess
import sys

from job import ROOT


def command(label,script):
    subprocess.run([sys.executable,str(ROOT/"job.py"),label,sys.executable,
                    str(ROOT/script)],cwd=ROOT,check=True)


def archives():
    from figures import main as figures
    from summarize import run as summarize
    result=summarize(make_handoff=True)
    figures(result,ROOT)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument("--prepare",action="store_true",help="Rebuild inputs from pinned raw downloads")
    mode.add_argument("--stage1",action="store_true",help="Repeat the bounded local enumeration")
    mode.add_argument("--stage2",action="store_true",help="Replay against the committed Stage 1 checkpoint")
    args=parser.parse_args()
    if args.prepare:
        subprocess.run([sys.executable,str(ROOT/"job.py"),"prepare",sys.executable,"-I",
                        str(ROOT/"prepare_inputs.py")],cwd=ROOT,check=True)
    elif args.stage1:
        command("stage1","stage1.py")
    elif args.stage2:
        command("stage2","stage2.py")
    else:
        from job import main as guarded
        sys.exit(guarded("artifacts",[sys.executable,"-c","from reproduce import archives; archives()"]))


if __name__=="__main__":
    main()
