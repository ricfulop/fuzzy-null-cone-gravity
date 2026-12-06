"""Optional CPU fallback verification of the original 24P production prefixes."""
from pathlib import Path

from density import archived_refinement
from reproduce import RESULTS, encode

ROOT = Path(__file__).resolve().parent


def main():
    try:
        result = archived_refinement(ROOT / "p12_checkpoints")
    except ValueError as error:
        (RESULTS / "archive_replay_diagnostic.json").write_text(
            encode({"replay_verified": False, "diagnostic": str(error)}))
        print(str(error), flush=True)
        return
    (RESULTS / "refinement_verified.json").write_text(encode(result))
    print("Verified archived production prefixes and 48 distinct paired positions", flush=True)


if __name__ == "__main__":
    main()
