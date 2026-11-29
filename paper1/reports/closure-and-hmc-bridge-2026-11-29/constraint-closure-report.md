# Certified Oblate Odd-Sector Constraint Closure ($r_0 = 3/2$)

**Scope:** Paper I original unreduced $N=3,4$ coefficient-Galerkin bulk action (`eq:explicit_IFSG`), strictly distinct from Paper II's reduction-first Bondi--Sachs regulator and from the sampled Euclidean matrix models.  
**Reproducibility script:** `paper1/verification/closure_20261129/paper1_constraint_closure.py`  
**Saved certified JSON:** `paper1/verification/closure_20261129/paper1_constraint_closure_results.json`

## Summary Verdict

Combining the already-certified `PR #20` (`7c23f98`) results with new 128-bit rational-interval and 80-digit directed-rounding `mpmath.iv` interval computations at $N=3$, $m=0$, $\ell=1$, $\epsilon=1/100$, $r_0=3/2$, the original unreduced coefficient-Galerkin bulk formulation is decisively falsified as a closed first-class finite-rank gravitational constraint system:

1. **Fourth-order configuration obstruction & no finite stabilization ($m=2, 3$):** Extending the six-column compact tensor recursion and independently assembling $(W, D_0, D_1, A_R, K_{\mathrm{eff}}, \mathscr C, \mathscr C^*, P, K_c, H, \mathcal E_{\mathrm{loc}})$ certifies $W_3(\Delta_0, \Delta_1, \Delta_2)(3/2) > 0$ and $W_4(\Delta_0, \dots, \Delta_3)(3/2) > 0$, establishing $\operatorname{codim}_{\mathcal Q_c(J)} E_4(J) = 4$ and ruling out finite stabilization at $m=2$ and $m=3$.
2. **Nonzero initial momentum ($p_0 \ne 0$) doubles the obstruction to codimension 8:** Using $\mathscr C K_{\mathrm{eff}} \mathscr C^* = P > 0$, the local projection $\Pi_C^* = I - \mathscr C^* P^{-1} \mathscr C K_{\mathrm{eff}}$ surjects $C_c^\infty(J;\mathbb R^3)$ onto $\mathcal P_c(J)$, turning $\ell_j^{(p)}(\Pi_C^* u)$ into $\langle K_c w_j, u\rangle$. Direct interval evaluation certifies $\det[v_0^{(p)}, v_1^{(p)}, v_2^{(p)}](3/2) > 0$, all three component $3\times 3$ Wronskians strictly negative, and $W_4(v_0^{(p)}, \dots, v_3^{(p)})_\lambda(3/2) > 0$, establishing $\operatorname{codim}_{\mathcal Q_c(J) \times \mathcal P_c(J)}(E_4(J) \times E_4^{(p)}(J)) = 8$ through time order $8$.
3. **Compact invariant graph identity falsified:** Direct evaluation of $G = (1, -\mathscr T)\mathcal E_f \binom{\mathscr T}{1}$ proves $G$ is a third-order differential operator ($A_4, A_5, A_6$ enclose zero within $\le 1.83 \times 10^{-55}$) whose four surviving normal-ordered coefficients $A_0, A_1, A_2, A_3$ are all strictly nonzero at $r_0 = 3/2$ and invariant under homogeneous shifts $w_1 \mapsto w_1 + 7 w_0$ within $2.79 \times 10^{-32}$.

## Structural Operator Identities and Controls

- Cross-method agreement between 128-bit rational tensor recursion and 80-digit `mpmath.iv` differential-operator assembly on $\Omega_{01}(3/2)$ and $W_3(3/2)$: relative difference `0.0` in IEEE 754 float64.
- Shift derivative identity: $S_1^{(b)} = 2 T_\lambda$, $S_1^{(\omega)} = T_V$ identically over $\mathbb Q(r, x)$.
- Exact lapse Schur identity: $\mathscr C K_{\mathrm{eff}} \mathscr C^* = P(r)$, with orders $1..4$ enclosing zero ($\le 1.76 \times 10^{-55}$) and order $0$ enclosing $P(3/2) = 7.174536030285349 \times 10^{-7}$ (width radius $7.30 \times 10^{-62}$).
- Exact order drops: $K_c$ is strictly 2nd-order ($\mathscr C K_c = 0$ within $3.47 \times 10^{-46}$); $\mathcal E_{\mathrm{loc}} = K_c H$ is strictly 3rd-order (order 4 bound $6.51 \times 10^{-55}$).
- Negative tamper control: flipping the sign of $A_R$ reverses $P(3/2)$ to $-1.355294964763 \times 10^{-5} < 0$.

## Certified Interval Enclosure Table ($r_0 = 3/2$, $\epsilon = 1/100$)

| Quantity | Interval midpoint | Certified radius | Certified sign | Role |
|---|---:|---:|---:|---|
| $\Delta_0(3/2)$ (128-bit / 80-digit iv) | $-5.291082856217228$ | $1.38 \times 10^{-31}$ (w) / $8.53 \times 10^{-53}$ | $-1$ | Reproduces `PR #20` $(-5.292,-5.291)$ |
| $\Omega_{01}(3/2)$ | $+266.85574811752025$ | $1.72 \times 10^{-26}$ (w) / $5.76 \times 10^{-39}$ | $+1$ | Reproduces `PR #20` $(266.855,266.856)$ |
| $W_3(\Delta_0,\Delta_1,\Delta_2)(3/2)$ | $+471{,}253.27042767435$ | $1.51 \times 10^{-19}$ (w) / $1.78 \times 10^{-23}$ | $+1$ | $\operatorname{codim}_{\mathcal Q_c} E_3 = 3$ |
| $W_4(\Delta_0,\dots,\Delta_3)(3/2)$ | $+1.000735339602 \times 10^{10}$ | $2.30 \times 10^{-5}$ | $+1$ | $\operatorname{codim}_{\mathcal Q_c} E_4 = 4$ |
| $\det[v_0^{(p)},v_1^{(p)},v_2^{(p)}](3/2)$ | $+5.862539409592 \times 10^{24}$ | $3.15 \times 10^{-4}$ | $+1$ | Independent $p_0\ne 0$ conditions $j=0,1,2$ |
| $W_3(v^{(p)})_{\lambda, X, V}(3/2)$ | $-8.67\times 10^{25}, -1.48\times 10^{25}, -8.09\times 10^{23}$ | $41.58, 7.64, 0.25$ | $-1,-1,-1$ | Independent component Wronskians |
| $W_4(v_0^{(p)},\dots,v_3^{(p)})_\lambda(3/2)$ | $+2.067999541070 \times 10^{38}$ | $6.51 \times 10^{26}$ | $+1$ | $\operatorname{codim}_{\mathcal P_c} E_4^{(p)} = 4$ |
| Graph $A_0(3/2)$ | $+879.460048441328$ | $1.40 \times 10^{-32}$ | $+1$ | Graph identity falsified |
| Graph $A_1(3/2)$ | $-727.492360808777$ | $1.63 \times 10^{-34}$ | $-1$ | Graph identity falsified |
| Graph $A_2(3/2)$ | $+248.317369695027$ | $9.42 \times 10^{-37}$ | $+1$ | Graph identity falsified |
| Graph $A_3(3/2)$ | $-50.752941645025$ | $2.30 \times 10^{-39}$ | $-1$ | Graph identity falsified |
| Graph $A_4, A_5, A_6(3/2)$ | $0$ (encloses zero) | $\le 1.83 \times 10^{-55}$ | $0$ | Operator order is strictly $3$ |
