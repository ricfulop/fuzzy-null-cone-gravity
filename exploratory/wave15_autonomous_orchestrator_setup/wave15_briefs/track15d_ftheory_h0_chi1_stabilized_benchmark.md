# Wave 15 Track 15D — Stabilized F-Theory h^0 - chi = 1 Benchmark (Parallel UV Hedge)

**Target Model:** `claude-opus-5.5` (`effort: xhigh`, `canDelegate: false`, `worktree: "own"`)  
**Compute Budget:** `$0` remote GPU spend (local CPU + SymPy/NumPy/SciPy + Clarabel + offline Lean 4.36.0 `ELAN_OFFLINE=1`).  
**Repository Rules (`AGENTS.md`):** Branch cleanly from `main` (`35f67a9beda43ede9f3e26620517ffbb4a975e1b`). **NEVER** use quarantined Wave 12 (`c3c4dca`). Work strictly inside `exploratory/wave15_track15d_ftheory_h0_chi1_benchmark/`. Do **not** edit `paper1/`, `paper2/`, `paper3_su3_kms/`, or `paper4_4d_graviton_bootstrap/`. Never equate Paper I and Paper II nonlinear regulators. Never run `git push` or open a PR.

---

## 1. Strategic Purpose & Context from Wave 13 Track 2 / Wave 14 Gate 4

Wave 14 Gate 4 (`4d63c022111e30aba61ed7f966c549e4509c4330`, mirror `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate4-heterotic-ftheory-2026-12-02/`) selected the heterotic $\mathbb{Z}_{12}$ `(3,4,4)` branch and hit a **no-scale Kähler stabilization & dilaton-runaway wall**. Meanwhile, Wave 13 Track 2 (`417c8be`, mirror `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave13-track2-nh1-and-exact-1loop-2026-12-02/`) identified **local/global F-theory GUTs on $h^0 - \chi = 1$ matter curves ($N_H = 1$)** as the second surviving UV avenue alongside heterotic $\mathbb{Z}_{12}$ (distinct from failed `Model 2` D6 orientifolds).

**Your job in Track 15D:** Construct a concrete, explicit, anomaly-and-tadpole-clean F-theory / Type IIB orientifold benchmark realizing exact $N_H = 1$ via $h^0 - \chi = 1$ on an explicit Calabi–Yau fourfold (or concrete base $B_3$ + $SU(5)$ spectral cover / $U(1)$ flux geometry), **with full flux/non-perturbative moduli stabilization (`G_4` + KKLT or LVS)**, and test whether F-theory solves ToE 4-way closure cleanly (or exposes its own hard obstructions). Track 15D will be cross-audited by `gpt-6.2-sol` in Wave 16.

---

## 2. Required Tasks

1. **Concrete Geometric Construction ($N_H = 1$, $3$ Generations, Zero Exotic Triplets):**
   - Build a concrete smooth F-theory $SU(5) \to SU(3)\times SU(2)\times U(1)_Y$ compactification on an explicit elliptically fibered CY4 over a concrete Kähler threefold base $B_3$ (e.g., toric Fano / $dP_n$ fibration or CICY threefold) with:
     - $G_4$ hypercharge / spectral-cover flux yielding exact net chiral index $3$ on matter curves ($\mathbf{10}, \bar{\mathbf{5}}$) and **exact vectorlike Higgs pair count $N_H = h^0(\Sigma_5, L_H) - h^1(\Sigma_5, L_H)$ with $h^0 = 1, \chi = 0$ (or $h^0 - \chi = 1$ doublet-triplet split curve)** and zero light color triplets;
     - Explicit **D3 tadpole cancellation** ($N_{D3} + \tfrac{1}{2}\int G_4^2 = \chi(Y_4)/24$, strictly non-negative $N_{D3} \ge 0$ without unphysical anti-D3 overflow or fake D-terms), Bianchi/quantization ($G_4 + \tfrac{1}{2}c_2(Y_4) \in H^4(Y_4,\mathbb{Z})$), and K-theory / Freed–Witten checks!
2. **All-Moduli Stabilization (`G_4` Fluxes + LVS or KKLT Kähler Fixing):**
   - Fix complex structure $U$ and axio-dilaton $\tau = C_0 + i/g_s$ dynamically via self-dual primitive $G_4$ fluxes ($W_{\rm flux} = \int G_4 \wedge \Omega_4$, positive definite $(U,\tau)$ mass matrix, weak string coupling $g_s < 0.3$).
   - Stabilize all Kähler moduli $T_i$ (e.g., Swiss-cheese **Large Volume Scenario** $\alpha'^3$ BBHL + ED3 / hidden $SU(N)$ gaugino condensation, checking volume hierarchy $\mathcal{V} \gg 1$, zero tachyons, positive Hessian across all scalar directions, and honest status of de Sitter uplift vs AdS vacuum without pretending uplift is automatic).
3. **Physical Flavor, Proton Decay & 4D Graviton Positivity Matching:**
   - Evaluate local **$E_6 / E_7 / E_8$ point-of-enhancement Yukawa structure** on the $10\cdot 10\cdot 5_H$ and $10\cdot\bar 5\cdot\bar 5_H$ intersections (checking rank-3 quark/lepton textures vs rank-1+corrections, geometric $\mu$-term / $QQQL$ suppression without unproved symmetries, and proton lifetime $\tau_p$ vs Super-K $2.4\times 10^{34}\text{ yr}$);
   - Compute 2-loop gauge unification / $U(1)_Y$-flux threshold splittings (`alpha_s(M_Z)`, `sin^2 theta_W`, `M_GUT`) and species scale $\Lambda_{\rm sp} \sim M_{\rm Pl}/\sqrt{N_{\rm sp}}$;
   - Match the Type IIB / F-theory tree + 1-loop Wilson coefficients `(g_0, g_2, g_3, a_3 = 0, f_0)` (distinguishing unbroken SUSY / F-theory Ward identities for $a_3 = 0$ vs Track 4 photon LIV) and test joint membership in Gate 0's `R = 6, 8` Attack 1 Farkas/Clarabel cone (`/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate0-hardening-and-dispatch-2026-12-02/export_hardened_farkas.py`), noting explicitly where 1-loop compactification matching connects to Track 15B.

---

## 3. Verification, Hygienes & Deliverables

- Environment: `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`.
- Deliverables inside `exploratory/wave15_track15d_ftheory_h0_chi1_benchmark/`: Python computation & Clarabel/SDP scripts, JSON results, pure-`Init` Lean 4.36.0 file (`0` warnings, `0` `sorry`, axioms `[propext, Classical.choice, Quot.sound]`, zero `native_decide`, with live Lean mutation rejection tests for quantization/tadpole/anomaly/Yukawa rank constraints), Arial-only figures (`pdffonts` verified), `report.md`, `decisions.tsv`, and `test_wave15_track15d.py` (`pytest -p no:cacheprovider -W error`, `0` skips, `0` warnings).
- Zero banned 3-letter token (`chr(111)+chr(114)+chr(120)`); clickable `file://` links only (never desktop side-panel link schemes); zero raw binaries.
- Commit cleanly on `research/wave15-track15d-ftheory-benchmark-2026-12-02` (`$0` GPU, no push, no PR) and mirror byte-for-byte to `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15d-ftheory-benchmark-2026-12-02/`.
