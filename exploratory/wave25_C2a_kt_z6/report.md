# C2a G0: F1 Table V chiral-index audit

## Frozen question

Does an exact transcription of the SU(5)-charged entries in the F1 column of Table V reproduce three net SU(5) families and cancel the cubic SU(5) anomaly? The frozen slice includes eight entries: the neutral adjoint control and seven charged rows with sector, multiplicity, conjugation, and four integral U(1) coordinates.

## Primary source

Kakushadze and Tye, *A Classification of 3-Family Grand Unification in String Theory II. The SU(5) and SU(6) Models*, hep-th/9701057v3, Table V (human page 25). [arXiv PDF](https://arxiv.org/pdf/hep-th/9701057). The F1 construction uses the relative phase \(\phi(T^3,A^6)=0\), equivalent to \(1/3\), and has gauge group \(SU(3)_1\times SU(5)_3\times U(1)^4\).

The table gives 6 left-handed \(10\)'s and 3 \(\overline{10}\)'s; its five-dimensional representations give 9 \(5\)'s and 12 \(\overline{5}\)'s. Thus the frozen arithmetic predicts \(I_{10}=3\), \(I_{\overline 5}=3\), nine vectorlike \(5+\overline 5\) pairs, and cubic anomaly coefficient \((6-3)+(9-12)=0\), using \(A(5)=A(10)=1\).

## Limits

This is a bounded source-table arithmetic check, not a new spectrum derivation. A pass advances only this slice of G0. The complete spectrum, U(1) Green–Schwarz/Stueckelberg mass map, exact matter parity, symmetry-breaking VEVs, and C1 modulus stabilization remain OPEN. No dimension-five proton-safety claim follows.

Gate amendment 03 routes the tracked run explicitly to `--backend local` while Spark SSH is paused. The runner caps itself at one CPU thread (hard limit two) and checks Darwin arm64, CPU idle of at least 15% from `top -l 1 -n 0`, and system-wide free memory of at least 25% from `memory_pressure` before the audit. The live swarm slot count and B1 v2/B5 priority must be checked immediately before submission. It records both telemetry values and peak RSS in the strict-JSON handoff; raw macOS load average is not an admission metric. No run has been launched under revision 4; no GPU or cloud spend is used.

## Run status

Gate revision 4 is frozen at commit `4910453`; the local preflight implementation now passes 32 tests with 0 failures, skips, or warnings, including guard mutations and handoff-tamper checks. No tracked run has been launched. Submission remains behind the Director's B1 v2/B5 priority and requires a fresh `swarm_who` slot check plus CPU-idle and memory-pressure thresholds. The frozen expected integers are not a measured run outcome.
