"""Run strict checks after a simulated squash between two unrelated commits."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from reproduce import ENV, GATE, LANE, MIRROR, REPO, git, require


def main():
    patch = git("diff", "--binary", GATE["baseline"], "HEAD", "--", LANE, MIRROR)
    with TemporaryDirectory(prefix="w53-squash-") as temp:
        clone = Path(temp) / "clone"
        subprocess.run(["git", "clone", "--quiet", "--no-local", "--single-branch",
                        "--branch", "main", str(REPO), str(clone)], check=True, env=ENV)

        def command(*args, input=None):
            subprocess.run(["git", *args], cwd=clone, env=ENV, input=input, check=True)

        def sibling(name):
            path = f"unrelated-{name}.txt"
            (clone / path).write_text(f"Independent change {name}\n")
            command("add", path)
            command("commit", "--quiet", "-m", f"Simulate unrelated commit {name}")

        command("switch", "--quiet", "--create", "simulated-main", GATE["baseline"])
        command("config", "user.name", "Local Audit")
        command("config", "user.email", "local-audit@example.invalid")
        sibling("before")
        command("apply", "--index", "--binary", input=patch)
        command("commit", "--quiet", "-m", "Simulate Wave 53 audit squash")
        sibling("after")
        order = git("log", "-3", "--format=%s", repo=clone).decode().splitlines()
        require(order == ["Simulate unrelated commit after", "Simulate Wave 53 audit squash",
                          "Simulate unrelated commit before"], "simulation commit order")
        for directory in (LANE, MIRROR):
            root = clone / directory
            subprocess.run([sys.executable, "-B", "-m", "pytest", "-W", "error", "-p",
                            "no:cacheprovider"], cwd=root, env=ENV, check=True)
            subprocess.run([sys.executable, "-B", "reproduce.py", "--check"],
                           cwd=root, env=ENV, check=True)
        print("Both copies passed after the three-commit simulation.")


if __name__ == "__main__":
    main()
