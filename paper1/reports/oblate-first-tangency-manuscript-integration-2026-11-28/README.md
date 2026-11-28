# First-tangency manuscript checkpoint

Both Paper I layouts now include Proposition 7, the [analytical shell construction](../oblate-odd-dirichlet-first-tangency-preparation-2026-11-28/README.md) showing failure of first tangency for the specified value traces. The hypotheses are full metric Dirichlet values, the free-shift momentum annihilator and Dirichlet lapse values, at original $N=3$, $m=0$, odd polar $\epsilon=1/100$ on $[1,2]$. The same smooth nonzero datum satisfies the compact-bulk constraints and admits smooth Dirichlet multipliers satisfying their instantaneous consistency through $\dot{\mathcal T}=0$, but every such choice fails first momentum-trace preservation.

Read the [31-page technical PDF](paper.pdf) or [53-page reading PDF](paper_reading.pdf). The proposition gives the actual half-normalized scalar row, explicit cubic angular-trace profile, its mixed-vector completion and the same-data lapse existence argument using the [accepted odd Dirichlet inverse](../oblate-odd-lapse-sign-pass-2026-11-28/README.md). The [endpoint momentum-row identity](../oblate-constrained-trace-preservation-preparation-2026-11-28/README.md) gives the contradiction. Compact-support locality is stated explicitly; no endpoint extension of the compact Green identity is assumed.

## Validation

Independent source review accepted SHA-256 a9b92082432563d67ad17803b34326bb26e179f732f12576545db565ac3bfb11. The final section matches those bytes. The change adds 50 lines and removes none, including the definitions of the reduced kinetic operator, lapse tertiary and Hamiltonian equations. All earlier section lines remain in their original order. The main manuscript, reading wrapper, nonlinear-action section, canonical-rank section and local-obstruction section are byte-identical to the base revision.

Each layout completed two pdfLaTeX passes, all exit zero. First-pass label rerun requests resolved on pass two. Both final logs have no overfull boxes, unresolved references, multiply defined labels, rerun requests or fatal errors. Existing package/PDF-string and technical deferred-float warning classes remain. All four raw console logs and exact command/timing records are preserved under the build directory; [validation](validation.json) records the warning counts and PDF hashes.

Poppler verified both page counts and extracted the proposition and profile argument. Root visually inspected technical pages 19-20 and reading pages 38-40; the new equations, proposition, scope statement and report paths fit. This is a focused inspection of the changed pages, not a new visual audit of the entire manuscript. [Review record](review-notes.json).

## Provenance and scope

Base revision: c61784ebf710da41f1431f8d3978bd5a64585392. The analytical theorem was reviewed independently before manuscript integration. It uses previously accepted inverse certificates; no new scientific checker was imported or executed, no experiment was launched and no frozen source was changed for this checkpoint. Six supporting report pins and eight owning manuscript/navigation snapshots are recorded in the validation file. The base repository supplies unchanged figures and other dependencies.

This conclusion concerns the specified value-trace class and instantaneous compact-bulk equations. Stronger traces may exclude the datum. A common strong generator domain, subsequent constrained evolution, nonlinear stabilization, physical null-boundary theory and final Dirac/physical degree counting remain open. No journal or remote action was performed. The [manifest](archive-manifest.json) covers all package payloads, and the durable mirror is byte-identical.
