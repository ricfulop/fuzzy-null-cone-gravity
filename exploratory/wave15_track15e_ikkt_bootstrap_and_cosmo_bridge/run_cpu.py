"""Replay all outputs with the audited local data cache and pinned Git inputs."""

import argparse
from pathlib import Path

import cosmology15
import diamond15
import ikkt15
import ikkt_limits15
import kerr_pde15
import make_figures
import pfaffian15
import phantom15
import verify_lean
from common import HERE, dump, repo


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path)
    parser.add_argument("--out",type=Path,default=HERE)
    args = parser.parse_args()
    root = args.root or repo()
    args.out.mkdir(parents=True,exist_ok=True)
    ikkt15.run(root,args.out,power=12)
    ikkt_limits15.run(root,args.out)
    pfaffian15.run(root,args.out)
    diamond15.run(root,args.out)
    kerr_pde15.run(root,args.out)
    cosmology15.run(root,args.out,steps=4800)
    phantom15.run(root,args.out)
    make_figures.make(args.out)
    dump(args.out/"lean_verification.json",verify_lean.verify())


if __name__=="__main__":
    main()
