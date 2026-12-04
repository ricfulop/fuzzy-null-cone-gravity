# Wave 18 handoff from Audit X17E

**Status: HOLD.** There is no derived echo and no new bank rows. The 112-row bank from `7ae8031` passes through unchanged: 64 conditional injections, 16 separate thermal rows, 8 null controls and 24 gain-flagged exclusions. The machine-readable version is `wave18_handoff.json`.

## Caveats to carry forward

- **Port and spin dependence of the local count.** In the adopted port, the 2,2 local small-gap count is 0 below the critical spin and 1 above it. The critical spin is certified to lie in $(0.748, 0.7495)$. GW190519's 90% interval [0.66, 0.86] contains it; under a split-normal surrogate, the probability of the opposite count is 0.30. The port flip $B\to-B$ swaps the counts. Quote neither event's count as a property of the event.
- **Window.** The finite-bath bound is for an $e^{-\eta t}$-windowed response, which weights the last echoes by about 0.5. The first, sign-reversed revival comes at $2\pi/\Delta$: 17.4 s and 36.9 s.
- **Scaling theorem scope.** The scaling non-uniqueness holds only for hypotheses invariant under $F\mapsto uF$, which is X16E T5. Paper II's Proposition 1 self-energy is outside that class.

## Recommendation

Keep echoes as a low-priority phenomenological conditional search, and move Gate 5 falsifier weight to w(z)/BAO with the A_L caveat attached to that track. Whether to kill or pivot remains the orchestrator's decision.

## Most decisive bridge computation

The bridge computation is to derive the projected force from Paper II: compute $\Sigma_P(z)=PHQ(z-QHQ)^{-1}QHP$ for the spin-2 probe sector of $H=H_0+g\,\widehat{\mathcal V}_3^{(N)}$ (`paper2/paper2_einstein_gravity.tex`, lines 75–78, 86, 170–176 and 189).

1. Fix $g$ by $\kappa^2=32\pi G_R$ at diamond radius $R$, or state that it is free.
2. Take the anti-Hermitian part on the real axis as the dissipative density $g(\nu)$.
3. Map $\nu$ to the Kerr port frequency $k_{\ell m}$.
4. Fit or derive $\gamma$, or the Drude pair $C, W$.
5. Sweep $Q_*$ and $B_{\rm ext}$.

**Go:** $\gamma$ is finite as $B_{\rm ext}\to\infty$ and independent of $Q_*$, up to a power that a Paper II relation fixes.

**No-go:** $\gamma$ depends on $Q_*$ or $B_{\rm ext}$, and no Paper II equation fixes them. In that case, retire the derived-echo line.

Do not equate this regulator with Paper I's nonlinear regulator.
