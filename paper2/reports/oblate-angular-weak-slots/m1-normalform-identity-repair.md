# Exact scalar identity repair for the m=1 arithmetic probe

Status: independently source-reviewed repair; no retry has executed.

The first m=1 attempt is preserved in [its failure archive](m1-half-root-first-attempt/README.md). It completed three control batches, all 473 component identities and nine complete density pairs before the 300-second wall stop during the tenth raw scalar normalization. It produced no full probe result. Peak sampled RSS was 514.75 MiB; the evidence points to symbolic CPU time rather than memory exhaustion.

## Exact comparison

The existing actual-profile raw density and component-compacted density each pass through their own strict final-scalar normalizer and 24/48/96 quadrature ladder. The normalizer certifies real and imaginary parts as rational functions in x over QQ, with numerator/denominator polynomial checks, no endpoint/interior denominator roots, and an exact residual check of the complex split. The two numerical arms remain separate and unchanged.

The repair captures the exact real and imaginary expressions returned by each order-24 normalization. If a raw part is p_r/q_r and the compact part is p_c/q_c, their equality is checked by the exact QQ[x] polynomial identity p_r*q_c-p_c*q_r=0. Both parts must pass. All four denominators must be nonzero polynomials, and every numerator and denominator must pass the exact rational-coefficient guard. The endpoint/interior guard remains mandatory in the preceding normalization; the comparator does not substitute a numerical or sampled test.

This proves the same raw-density equality while avoiding a third cancellation of the larger pre-normalized raw-minus-compact expression. In the nine completed pairs that third step consumed 94.272579331 seconds. Reusing exact forms does not use the exported slots, replace the independent raw density, remove component identities, or relax a gate. Runtime improvement is unmeasured until the retry; previous timings are diagnostic, with shared-process caching caveats.

## Preserved and new controls

The half-root component helper and all three physics modules remain byte-identical. Actual fields are still coefficient times radial profile times angular tensor, differentiated before exact r/epsilon substitution. The fixed slice remains L=2, m=1, r=3/2, epsilon=1/4, left C_polar ell=2 at index 8, families 0/0 and all ten right columns. All 473 component equalities, ten exact scalar identities, nonzero witnesses, raw/compact quadrature ladders and 2e-10 scaled gates remain required.

Only the m=1 probe opts into normalized rational cross-products. The older m=0 arithmetic path retains the pre-normalized subtraction method by default. The first existing control batch gains known real and imaginary rational identities, exact nonzero real/imaginary offsets and sign changes, and typed malformed/nonexact-input rejection controls. The method, two exact-part results and polynomial-degree metadata are recorded in each new pair partial. Success still requires a final result write followed by m1_half_root_arithmetic_probe_passed.

## Execution and interpretation

The same provisional experiment will run from a newly reviewed immutable commit, freshly reconstructing all objects. No failed partial is loaded as a checkpoint or certificate. The fixed command, one local scientific child, 300-second wall cap, sampled 2-GiB RSS threshold and 15:00 UTC / 10am America/New_York standing-approval cutoff remain unchanged.

A pass would establish only this fixed row arithmetic comparison. It would not establish an angular snapshot, actual real-field oracle, full profile block, six-case export, radial operator or endpoint domain, finite K/E/D, kernel preservation, spectrum, seed or nonlinear result. The original coefficient-Galerkin regulator remains separate from the reduction-first Gaunt candidate.

The algebraic design was reviewed in `msg_a97a5738`; the frozen source and final method annotations received GO in `msg_89f94b0a`. Static checks are recorded in `m1-normalform-preflight.json`; no scientific module was imported or executed in preflight. The wrapper and its nine previously passing mocked supervisor controls are byte-identical to the first attempt.
