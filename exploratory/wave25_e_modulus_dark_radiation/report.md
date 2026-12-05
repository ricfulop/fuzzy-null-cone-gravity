# Nonthermal axions from continuous late-modulus decay

**OPEN pending the tracked sweep.** This is a class-level sensitivity calculation. It compares a decay-only radiation bath with histories carrying pre-existing visible radiation. Gate 5 stays open.

## Branching corridor

Let $x=\Gamma_\phi(t-t_0)$ and $a(t_0)=1$. Normalize energy densities by the initial modulus energy density. Let $r$ be initial visible radiation and $W=\int_0^x a(u)e^{-u}\,du$ the injected comoving radiation. At branching fraction $B$ into relativistic free-streaming axions, the visible and hidden comoving radiation densities are $r+(1-B)W$ and $BW$. The Friedmann equation for $y=a^2$ becomes

$$
y' = \frac{2(H_0/\Gamma_\phi)}{\sqrt{1+r}}
      \sqrt{e^{-x}\sqrt y+r+W}, \qquad W'=e^{-x}\sqrt y.
$$

For equal visible energy and entropy degrees of freedom $g$ at the decay plateau, entropy conservation through neutrino decoupling gives $\Delta N_{\rm eff}=C B\eta/(1-B\eta)$, where $C=(43/7)(10.75/g)^{1/3}$ and $\eta=W/(W+r)$. A ceiling $L$ therefore restricts $B<L/[(C+L)\eta]$. With $r=0$ the standard pure-modulus formula is exact within the constant-$g$ model, including during continuous decay once $W$ is positive. With $r>0$ the ceiling increases by the factor $1+r/W$. [Late-modulus radiation transfer](https://www.alphaxiv.org/pdf/1208.3562?page=4), [ACT DR6 positive-excess fit](https://www.alphaxiv.org/pdf/2503.14454?page=29)

The frozen 12 histories use two time resolutions and two late checkpoints. The six scalar thermal plateau and the nonthermal cutoff are separate physical histories. When combining contributions, apply the published total excess bound only after verifying the common likelihood assumptions and accounting for the complete entropy history.

## Honest Open Limits

Both grid ranges and degree counts are synthetic. No compactification, cosmological history, branching fraction or decay temperature follows from the run. The model assumes an adiabatic perturbation history compatible with the ACT likelihood, stable relativistic free streaming, and a single decaying pressureless species. It does not cover decays spanning a visible thermal threshold, post-neutrino entropy injection, changes to the neutrino temperature, or dark species that become nonrelativistic. Agreement of two resolutions and late checkpoints is a numerical diagnostic. The run does not formally certify the ODE or survey likelihood.
