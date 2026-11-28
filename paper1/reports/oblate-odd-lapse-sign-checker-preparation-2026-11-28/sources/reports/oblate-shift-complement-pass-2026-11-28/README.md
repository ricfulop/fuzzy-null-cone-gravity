# Shift-complement fixed-shell certificate archive

**Accepted after independent scientific and provenance review.** This archive preserves the completed local run `ad98cd8e-b973-43be-acb3-801fa9a400d5` for the fixed-shell $N=3$ oblate shift-complement certificate. The child exited successfully at source `a4fc1ecaf90ad73a1d93ed052c9f935c41c473ff` and wrote one final certificate. The reviews and their precise scope are recorded in `review-notes.json`; `root-audit.json` records an independent audit of the stored rational bounds and interval geometry.

The final certificate is stored only as deterministic gzip:

- compressed file: `outputs/shift-complement-certificate.json.gz`
- original raw payload: `outputs/shift-complement-certificate.json`
- raw byte count: `75535359`
- raw SHA-256: `c3db8bb6cfb2fe47cdfa00a12850504482161e16cdcee88c327b00bcc962dc7e`
- gzip encoding: `mtime=0`, no original filename

The archive verifier decompressed the gzip stream while building this package and rechecked byte count and SHA-256 against the raw certificate. The uncompressed 75 MB JSON is not copied here.

## Result boundary

The preserved run reports:

- status: `passed`
- exit code: `0`
- source commit: `a4fc1ecaf90ad73a1d93ed052c9f935c41c473ff`
- supervisor elapsed seconds: `330.20435345801525`
- resource samples: `1111`
- sampled peak RSS: `250167296` bytes
- scientific invocations: `1`
- certified magnetic blocks: `3`
- covered cells: `251`
- manufactured controls: `16`

The pass covers the fixed-background shell $r\in[1,2]$ at $\epsilon=1/100$ for the selected shift complement. It does not establish a common boundary domain, Hamiltonian trace preservation, nonlinear stabilization, a physical null-boundary action, or a final Dirac/degree-of-freedom classification.

## Mathematical conclusion

Each magnetic block has its own complete, gap-free cover of
$a=1/(10r)\in[1/20,1/10]$. The exact rational residual bounds are
strictly below one on every cell:

| Block | Augmented dimension | Cells | Conservative upper bound on the largest recorded norm |
| --- | ---: | ---: | ---: |
| $m=0$ | 16 | 181 | 0.999266 |
| $m=1$ | 14 | 57 | 0.979484 |
| $m=2$ | 9 | 13 | 0.919293 |

The displayed decimal bounds round upward; acceptance used the exact
rationals. All 3,811 recorded row bounds were nonnegative, each cell's
maximum equaled its exported strict bound, and every bound was below one.
These are norms of the preconditioned augmented-Gram residuals, not a
physical norm bound for $A_R^{-1}$.

The tested columns are $[T,(D_R-TC_0)/\delta]$, with
$\delta=\epsilon/r^2>0$. Tangent subtraction and the nonzero column
scaling transfer nonsingularity to the unscaled augmented Gram. The
separately proved spatial-Gram regularity then gives

$$
\det\operatorname{Gram}(T,D_R)=\det W\,\det(-2A_R)\ne0.
$$

Thus $A_R(r)$ is nonsingular throughout the fixed shell. Its selected
complex ranks are $4,4,3$, giving real rank $4+2(4)+2(3)=18$.
Together with the seven exact retained kernel directions, this gives
rank 18 and nullity 7 for the full 25-dimensional shift block at this
background. This statement is restricted to $N=3$ and the fixed shell;
it does not extend the certificate to $N=4$ or a nonlinear neighborhood.

## Replay and audit scope

The proof is replayable from the frozen source and inputs. The JSON stores
the exact midpoint matrices $Q$, their inverses, row-sum bounds, strict
cell bounds, interval endpoints, refinement depths and moment term counts.
It stores only summary counts for the angular entry specifications.
The actual moment integrands, entrywise interval enclosures and residual
matrices must be reconstructed from the frozen checker.

The independent audits authenticated the source and run lifecycle, inspected
the proof path, and checked stored interval geometry and row-bound
comparisons. They did not recompute the angular integrands, interval
matrices, inverse products or row-bound derivations. Those calculations
were performed in the recorded scientific invocation, with 24 moment
terms and maximum angular denominator power two.

## Payloads

The run-output payloads copied verbatim are `launch.json`, `execution.json`, `metrics.json`, `resource-samples.json`, `terminal-evidence.json`, and `verification.log`. The exact engine log from the persisted run log is stored as `engine.log`. Parent-level `exit.json` and `wrapper.json` were reviewed for keys and copied under `parent/`; parent launch, lock, and environment files were deliberately excluded.

The `sources/` tree contains the 11 frozen files authenticated by the run: eight local checker/supervisor files, the two historical leading/kernel JSON references, and the accepted spatial-Gram regularity report. Source SHA-256 dictionaries in `launch.json` and `execution.json` match before and after the child invocation.

No scientific checker was imported or executed while preparing this archive, no experiment was launched, and no source file was edited.
