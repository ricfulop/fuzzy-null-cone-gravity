# Two-shell torque envelope

**OPEN pending tracked evaluation.** This test asks whether the published Eöt-Wash single-term fit summaries can support a two-shell response bound without their cross-template covariance. It does not assign a full-tower or vacuum-level exclusion.

Assume a common whitened Gaussian likelihood with linear nuisance profiling. The whitened, nuisance-projected null residual is $y$. Each projected unit Yukawa template is $v_i$. The minimum single-term fit fixes $y\cdot v_i=\hat\alpha_i/\sigma_i^2$ and $\|v_i\|=1/\sigma_i$. The null fit sets $\|y\|=\sqrt{274.99}$. The drop in the profiled chi-squared would then equal $(\hat\alpha_i/\sigma_i)^2$. Compare that identity against the published null and fitted chi-squared with the frozen rounding guards before using the geometry. [Lee thesis, Sections 11.3–11.4 and Table 11.4](https://digital.lib.washington.edu/bitstreams/6013936a-da00-42b7-ba0a-4dff0cb05bf8/download)

For the equal-strength flat-circle shells, write $(8/3)v_i=p_i\hat y+w_i$, with $w_i\perp y$. Their summed squared perpendicular length has exact extrema $(\|w_1\|\pm\|w_2\|)^2$. Parallel contributions are fixed. The smallest two-shell residual norm minus $\sqrt{274.99+6.17}$ is the supremal omitted-response norm budget in this idealization. A positive budget is useful only if a separate calculation bounds the omitted response in the same whitened space. Three radius pairs share exact entries in the table.

The design was frozen before evaluation. The first commit identified the comparison and the next commit corrected the 32 µm chi-squared transcription from the primary table before execution. Standard-library Python performs the evaluation. The tracked entrypoint also runs pytest with warnings treated as errors.

## Honest Open Limits

The experimental objective has separation-dependent weights and refits nuisance parameters. An idealized envelope can remain mathematically sharp while failing to bound the actual likelihood. The experiment gives no cross-template torque covariance or full-tower response budget here. No new prospective test or Gate 5 credit is claimed. No remote spend, push, PR, or paper edit.
