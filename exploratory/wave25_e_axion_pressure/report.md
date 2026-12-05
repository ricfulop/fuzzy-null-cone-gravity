# Pressure validity for nonthermal axions from two-body decay

**OPEN pending the tracked sweep.** This experiment tests the background approximation that treats collisionless decay axions as radiation. The 1% and 10% pressure criteria are study choices. They give no ACT likelihood thresholds and Gate 5 remains open.

Let $x=\Gamma t$ and take a prescribed production-era expansion $a(t)\propto t^\alpha$. A nonrelativistic parent of mass $M$ decaying to equal-mass daughters of mass $m$ supplies $p_* = \sqrt{M^2/4-m^2}$. Comoving number in each cohort is proportional to $e^{-x}\,dx$, so at a late epoch the cohort momentum is $p(x)=p_1 x^\alpha$ with $p_1=p_*a(\Gamma^{-1})/a_{\rm eval}$. Define $q=m/p_1$ and $E(x)=\sqrt{x^{2\alpha}+q^2}$ in units of $p_1$. Then

$$
1-3w=\frac{\int_0^\infty e^{-x}q^2/E(x)\,dx}
              {\int_0^\infty e^{-x}E(x)\,dx}.
$$

The numerator increases with $q$, which alone would give no monotonicity of the ratio. Equivalently, $3w$ is the ratio of $\int e^{-x}x^{2\alpha}/E(x)\,dx$ to $\int e^{-x}E(x)\,dx$. Its numerator decreases and denominator increases for positive $q$. This gives a unique pressure cutoff in the bracket when the endpoints straddle the threshold. The massless energy shift divided by true energy is bounded by $1-3w$, since $E-p=m^2/(E+p)\le m^2/E$ in common physical units. A single momentum at $x=1$ instead gives $q^2/(1+q^2)$ for the pressure deficit.

For a given candidate, supply the masses, parent width and expansion history, or supply the resolved decay momentum distribution if the power-law setting fails. Evaluate over the epochs that matter to the chosen probe. [Nonthermal light massive relics and distributions](https://www.alphaxiv.org/pdf/2505.22775?page=3)

## Honest Open Limits

These are prescribed backgrounds with negligible daughter backreaction. The model covers a parent initially at rest and constant width without later axion production or scattering. The cutoff bounds an equation-of-state error for the distribution and caps the background energy error relative to the massive result. A full perturbation calculation is required to validate an observational likelihood. The result supplies no compactification-specific population.
