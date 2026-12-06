"""Certify exact integer upper bounds for the ledger prefix used at closeout."""
from decimal import Decimal, ROUND_CEILING
from hashlib import sha256

from lean_verify import lean
from reproduce import validate_ledger
from storage import OUT, ROOT, dump, DESIGN


def snapshot():
    ledger = OUT / "cpu_ledger.jsonl"
    prefix = ledger.read_bytes()
    time = validate_ledger()
    upper = {key:int(value.to_integral_value(rounding=ROUND_CEILING)) for key,value in time.items()}
    caps = DESIGN["cpu_caps_s"]
    source = ROOT / "ObservedBudget.lean"
    source.write_text(f"""import Init
set_option warningAsError true

theorem observedPrefixUpperBounds :
    {upper['task0']} ≤ {caps['task0']} ∧
    {upper['spread']} ≤ {caps['start']} ∧
    {upper['near-commuting']} ≤ {caps['start']} ∧
    {upper['analysis']} ≤ {caps['analysis']} ∧
    {sum(upper.values())} ≤ {caps['total']} := by decide

#print axioms observedPrefixUpperBounds
""")
    outcome = lean(source)
    print(outcome.stdout + outcome.stderr, end="")
    assert outcome.returncode == 0 and "does not depend on any axioms" in outcome.stdout
    assert "warning:" not in outcome.stderr + outcome.stdout
    dump(OUT / "observed_budget.json", dict(ledger_prefix_byte_count=len(prefix),
                                           ledger_prefix_sha256=sha256(prefix).hexdigest(),
                                           observed_ceiling_s=upper,
                                           analysis_remainder_checked_by="reproduce.py"))
    return Decimal(sum(time.values()))


if __name__ == "__main__":
    print("Ledger prefix CPU seconds", snapshot())
