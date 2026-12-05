# C2a design-gate amendment 1

Date: 2026-12-04

## Change

Revision 1 (`design_gate.json` at commit `3d2eee9`) targeted the first SO(10) construction in Kakushadze–Tye, arXiv:hep-th/9607138v3. Its 5 left-handed minus 2 right-handed families correctly give net chirality 3, but it is the SO(10) parent model.

Before any sweep, an independent source cross-check identified the more direct F1 daughter in Kakushadze–Tye, arXiv:hep-th/9701057v3. Section III and Table V specify the F1 model with gauge algebra `SU(3)_1 x SU(5)_3 x U(1)^4`, an adjoint 24, and net three chiral SU(5) families. F1 is constructed by an order-three Wilson line from the SO(10) parent. The revised gate fixes this single model and tests its four-U(1) charge lattice for an exact matter-parity remnant.

## Why

The F1 model is a more direct candidate for the Link 3 C2 question because the primary source reports an SU(5) spectrum with net three families. Revision 1's Spin(10)-center parity hypothesis is therefore replaced by a test of discrete remnants of the F1 U(1) charge lattice after Green-Schwarz/Stueckelberg masses and symmetry-breaking VEVs. No parity is assumed to exist.

The primary paper states that model-specific analysis is needed to determine whether supersymmetry breaking stabilizes the dilaton. It does not establish finite-coupling modulus stabilization or an exact matter parity. C1 and C2 remain separate gates.

## Preservation and status

Revision 1 remains available in the preceding git commit. This amendment records a source-based scope correction, not a computed result. No numerical sweep, candidate scan, or tracked run has occurred. The revised gate must be committed before any such work.

## Sources

- Kakushadze and Tye, [hep-th/9701057](https://www.alphaxiv.org/abs/hep-th/9701057), especially section III and Table V.
- Kakushadze and Tye, [hep-th/9607138](https://www.alphaxiv.org/abs/hep-th/9607138), parent SO(10) construction.
- Link 3 Decision Memo 2 and binding Errata 1–67.
