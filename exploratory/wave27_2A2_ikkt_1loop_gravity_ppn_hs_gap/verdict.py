"""Frozen evidence classifier for the three Lorentzian branches."""

from dataclasses import dataclass

BRANCHES = ("A", "B", "C")
GATES = ("stationarity", "newton", "exchange", "higher_spin", "dispersive")
SAVE = "SAVE_IKKT_ONE_LOOP_GRAVITY"
OBSTRUCTION = "SCOPED_OBSTRUCTION_IKKT_ONE_LOOP"
HOLD = "HOLD_EXACT_OPEN_GAP"


@dataclass(frozen=True)
class Evidence:
    passes: frozenset[str] = frozenset()
    hard_failure: str | None = None
    exact_algebra: bool = False
    exact_finite_n: bool = False
    lean_checked: bool = False
    open_input: str = ""

    def disposition(self) -> str:
        if not self.passes <= set(GATES) or (
            self.hard_failure is not None and self.hard_failure not in GATES
        ):
            raise ValueError("unknown gate")
        if self.hard_failure in self.passes:
            raise ValueError("contradictory evidence")
        if self.passes == set(GATES):
            return "pass"
        if (
            self.hard_failure is not None
            and self.exact_algebra is True
            and self.exact_finite_n is True
            and self.lean_checked is True
        ):
            return "fail"
        if not self.open_input.strip():
            raise ValueError("undecided branch requires an explicit open input")
        return "open"


def classify(branches: dict[str, Evidence], *, fabricated_proxy_spectrum_used: bool) -> str:
    if fabricated_proxy_spectrum_used is not False:
        raise ValueError("proxy spectra are inadmissible")
    if set(branches) != set(BRANCHES):
        raise ValueError("all three audited branches must be supplied")
    states = [branches[branch].disposition() for branch in BRANCHES]
    if "pass" in states:
        return SAVE
    if states == ["fail"] * len(BRANCHES):
        return OBSTRUCTION
    return HOLD
