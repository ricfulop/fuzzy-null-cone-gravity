# S3-Beta22

Use the 16C cf3 moment with reference transfer $q$ varying. Integrate against
$w(q)=30t^2(1-t)^2/(b-a)$ where $t=(q-a)/(b-a)$, $b=1/4$, and baseline
$a=4E^2=1/2500$. Zero-extend $w$ outside $[a,b]$. The two separators are the
positive and negative orientations of this moment. The projected model keeps this one row.

The exact bare column is
$(1,2\langle q^2\rangle,0,4\langle q^4\rangle)$.
For $z=1-2q/x$ the equal and opposite row pairings are Wigner coefficients
$a_J^f=\int_{-1}^1 h_f(z)d^J_f(z)dz$, where
$$h_{00}=w(q)/(2x),\qquad h_{44}=w(q)/(2x(1-q/x)^5).$$
The opposite row uses the Jacobi polynomial divided by $x(x-q)$.
Its conversion to $d_{44}$ supplies four more inverse powers of $1-q/x$.
The mixed pairing is zero. Both endpoint conditions $h_f=h_f'=0$ follow from
the reference bump, independently of the original $V(2,2,4)$ construction.

Set $L_f=\partial_z[(1-z^2)\partial_z]-V_f$ with $V_{00}=0$ and
$V_{44}=32/(1+z)$. Green's identity and Wigner orthogonality imply
$$\sum_J (2J+1)(J(J+1))^2\,|a_J^f|^2/2=\int_{-1}^1|L_fh_f|^2\,dz.$$
For $\kappa_f(x)=\sqrt{2\int|L_fh_f|^2 dz}$, Cauchy–Schwarz and
$(2J+1)/(J^2(J+1)^2)=1/J^2-1/(J+1)^2$ give
$$\sum_{J>A}(2J+1)|a_J^f|\le\kappa_f(x)/(A+1).$$
Write $h_f=F_f/(2x)$. Then
$$L_fh_f=\tfrac12[q(1-q/x)F_f''+(1-2q/x)F_f']-V_fF_f/(2x).$$
Arb encloses $\int |F_f|dq$ and $2\sqrt{\int |L_fh_f|^2dq}$ on each mass
cell. The corresponding bounds $B_f$ and $C_f$ bound $x^2\|h_f\|_1$ and
$\sqrt{x}\kappa_f(x)$. On $x\in[1,9/8]$ in the baseline scan the constants
$C_f$ are $581820172383/5000000000$ and $549278597693/1250000000$,
respectively. Every $A\ge0$ obeys the tail inequality with
$C_f/(\sqrt{x}(A+1))$.

For either sign, the diagonal blocks contribute independent diagonal weights
with caps $2(2J+1)dx/(\pi\lambda x^3)$. The weighted even $00$ sum vanishes
by the endpoint average, and the weighted $44$ sum vanishes at $z=1$.
Indeed, the weighted absolute sum is finite by the preceding bound.
Since $|d^J_f|\le1$, the reconstruction converges uniformly and equals the
continuous $h_f$ by orthogonality and completeness. Each channel's support
is half its weighted absolute sum. For $A+1=\lceil\beta\sqrt{x}\rceil$, the
combined weighted absolute sum is bounded by
$$\frac{(\beta+1)^2\sum_f B_f+\sum_f C_f/\beta}{x}.$$
For the binned model the upper measure on a cell is $\sum \Delta x/x^4$.
For the continuum it is exactly $\int_{\mathrm{cell}} x^{-4}dx$. The estimates
apply to every measurable capped spectral density in the specified model.
The rigorous support bound uses the analytic spin split for every mass.

The inside construction uses the rational coefficients
$$a_J^{00}(x)=x^{-2}\sum_{k=0}^J(-1)^k {J\choose k}{J+k\choose k}
   \langle q^k\rangle/x^k.$$
Use $\pi_{\rm hi}$ in the caps. On a continuum interval use the upper
mass endpoint in the cap and integrate the polynomial in $1/x$ exactly.
The two signed collections of such constant densities give opposite
endpoints. Interpolating with zero realizes every intermediate scalar
target exactly. The separate $J=0$ witness for T6 is given in
[certs/T6_witness.json](../certs/T6_witness.json).
