"""Order-two boundary conditions in real-fermion coordinates."""
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
NAMES = ("1", "S", "b1", "b2", "b3", "alpha", "beta", "gamma", "delta")


def fields(prefix, digits):
    return {prefix + str(i) for i in digits}


LEFT = fields("p", "12") | fields("c", "123456") | fields("y", "123456") | fields("w", "123456")
RIGHT = fields("Y", "123456") | fields("W", "123456")
GAUGE = tuple(fields for group, count in (("P", 5), ("E", 3), ("F", 8))
              for fields in (f"{group}{i}" for i in range(1, count + 1)))
RIGHT |= {f + sign for f in GAUGE for sign in "ab"}
FERMIONS = tuple(sorted(LEFT) + sorted(RIGHT))


def gauge(p="", e="", f=""):
    return {x + s for x in fields("P", p) | fields("E", e) | fields("F", f) for s in "ab"}


def internal(y="", w="", ry="", rw=""):
    return fields("y", y) | fields("w", w) | fields("Y", ry) | fields("W", rw)


def symmetric(digits):
    return internal(digits, digits, digits, digits)


PSI = fields("p", "12")
ALPHA = internal("24", "24", "12346", "5") | gauge("123", "", "1234")
BASIS = [
    LEFT | RIGHT,
    PSI | fields("c", "123456"),
    PSI | fields("c", "12") | internal("3456", "", "3456") | gauge("12345", "1"),
    PSI | fields("c", "34") | internal("12", "56", "12", "56") | gauge("12345", "2"),
    PSI | fields("c", "56") | internal("", "1234", "", "1234") | gauge("12345", "3"),
    ALPHA,
    internal("15", "15", "356", "124") | gauge("123", "", "1234"),
    internal("36", "36", "1", "23456") | gauge("123", "", "1234"),
    internal("123456", "123456", "245", "136") | gauge("123", "", "1278"),
]
PHASES = (
    "-+--++-+-",
    "++--+++--",
    "-+----++-",
    "-+-----++",
    "+---++--+",
    "++-----++",
    "-+++--+++",
    "+--+-++--",
    "--+--++--",
)


def read_gate():
    return json.loads((ROOT / "design_gate.json").read_text())


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n")

