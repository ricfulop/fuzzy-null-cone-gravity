"""Optional CPU fallback verification of the original 24P production prefixes."""
import argparse
from pathlib import Path

from density import archived_refinement
from reproduce import RESULTS, encode

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--stride", type=int, default=8)
    args = parser.parse_args()
    try:
        result = archived_refinement(ROOT / "p12_checkpoints", stride=args.stride)
    except ValueError as error:
        (RESULTS / f"archive_replay_stride{args.stride}_diagnostic.json").write_text(
            encode({"replay_verified": False, "stride": args.stride, "diagnostic": str(error)}))
        print(str(error), flush=True)
        return
    result["replay_stride"] = args.stride
    (RESULTS / "refinement_verified.json").write_text(encode(result))
    print("Verified archived production prefixes and 24 distinct paired positions per start", flush=True)


if __name__ == "__main__":
    main()
