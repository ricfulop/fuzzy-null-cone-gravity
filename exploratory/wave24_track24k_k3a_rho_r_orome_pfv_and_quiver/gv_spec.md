# Conditional GV and small-W₀ specification

This stage requires a separately authorized freeze and a compact stencil with full
neutral and FI rank, a specified fractional and flavor completion, and nonnegative
residual D3 charge. Preserve each candidate's chamber, conifold period frame, flux
lattice, and positive throat offset. Keep zero mobile D3 distinct from a mobile-D3
sector with extra moduli. The target is a supersymmetric AdS vacuum. Uplift is a
separate question.

| Step | Inputs and calculation | Proposed CPU cap |
|---|---|---:|
| Period and data preflight | Pin a public mirror curve and genus-zero GV table, version, hash, licence and completeness depths. Validate the integral basis and charge transformation against the selected seed. Replay the MMNS 5.4/5.5 and DKMMR 6.1 source controls before touching new fluxes. | 0.5 core-hours |
| Ranked two-exponential prefilter | For up to 16 surviving fluxes, group effective curve contributions at exact rational action q·p, sum their signed amplitudes, retain all degeneracies, and check balancing signs and the inferred Im τ. Include the conifold variation and record whether the leading solution survives the Kähler derivative. | 1 core-hour |
| Coupled complex-structure solve | Solve the τ, four bulk, and conifold F-terms with complex phases, at ≥80 digits where cancellation requires it. Compare successive action cutoffs, account for multiplicities, and bound omitted terms on a box. | 2 core-hours |
| Compact F/D and stability | Solve the coupled Kähler and open-string problem with the projected quiver and neutral condensers and the same total charge. Check gauge quotient, bulk curve areas, leading corrections and physical scalar Hessian. | 4–8 core-hours, planning estimate |

Keep g_s ≤ 0.3 and a positive physical Hessian as necessary control gates.
Derive the candidate-specific admissible W₀ window from the Kähler F-terms and bulk
control requirements before opening the GV scan. A leading racetrack estimate
does not validate the instanton tail, moduli hierarchy, species/KK scale or that
window. Record separate numerical and certified grades. If the input table has
no reproducible coverage or remainder bound, return INCOMPLETE. If no candidate
survives prefilter and cutoff tests inside the frozen windows, stop before the
compacted F/D solve.

Proposed early pilot cap is 3.5 local CPU core-hours at $0. Review the measured
cost before any expansion or remote proposal. Remote execution would need Gate i
with a separate measured estimate, a metered cap and a teardown plan. No GPU
requirement follows from this pilot. Full compact F/D and stability would need its
own authorization.
