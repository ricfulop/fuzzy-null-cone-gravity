# C2a G0: F1 Table V chiral-index audit

## Frozen question

Does an exact transcription of the SU(5)-charged entries in the F1 column of Table V reproduce three net SU(5) families and cancel the cubic SU(5) anomaly? The frozen slice includes eight entries: the neutral adjoint control and seven charged rows with sector, multiplicity, conjugation, and four integral U(1) coordinates.

## Primary source

Kakushadze and Tye, *A Classification of 3-Family Grand Unification in String Theory II. The SU(5) and SU(6) Models*, hep-th/9701057v3, Table V (human page 25). [arXiv PDF](https://arxiv.org/pdf/hep-th/9701057). The F1 construction uses the relative phase \(\phi(T^3,A^6)=0\), equivalent to \(1/3\), and has gauge group \(SU(3)_1\times SU(5)_3\times U(1)^4\).

The table gives 6 left-handed \(10\)'s and 3 \(\overline{10}\)'s; its five-dimensional representations give 9 \(5\)'s and 12 \(\overline{5}\)'s. Thus the frozen arithmetic predicts \(I_{10}=3\), \(I_{\overline 5}=3\), nine vectorlike \(5+\overline 5\) pairs, and cubic anomaly coefficient \((6-3)+(9-12)=0\), using \(A(5)=A(10)=1\).

## Limits

This is a bounded source-table arithmetic check, not a new spectrum derivation. A pass advances only this slice of G0. The complete spectrum, U(1) Green–Schwarz/Stueckelberg mass map, exact matter parity, symmetry-breaking VEVs, and C1 modulus stabilization remain OPEN. No dimension-five proton-safety claim follows.

The tracked run uses one CPU thread on Spark host `spark-0808` and backs off unless its in-process 1-minute load is at most 24 and `MemAvailable` is at least twice the frozen 64 MiB estimated peak RSS. Peak RSS is included in the strict-JSON handoff. No GPU or cloud spend is used.

## Run status

Gate revision 3 is frozen. The required local preflight suite reports 14 passed, 0 failed, 0 skipped, and 0 warnings, including live mutations and handoff tamper checks. The source data, run plan, runner, and suite are committed before the tracked run. Awaiting its result; this report does not treat the frozen expected values as a measured run outcome.
