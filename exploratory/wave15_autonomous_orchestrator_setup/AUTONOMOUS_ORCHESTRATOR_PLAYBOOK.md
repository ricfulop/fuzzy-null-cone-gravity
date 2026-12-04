# Autonomous Multi-Wave ToE Orchestrator Playbook (Waves 15–22)

This playbook enables end-to-end autonomous driving across Waves 15–22 via the OpenResearch MCP server (`delegate`, `send`, `subscribe`, `status`, `answer`, `cancel`, `models`) without manual prompt shuttling between waves.

---

## 1. Why Run the Orchestrator in Claude Code or OpenAI Codex (Not Google Antigravity CLI)

Verified root cause inspected on this machine (`/Users/ricfulop/.gemini/antigravity-cli/mcp/`):
- **Claude Code (`claude-opus-5.5`, `effort: xhigh`)** and **OpenAI Codex (`gpt-6.2-sol`, `effort: xhigh`)** expose the full OpenResearch MCP delegation toolset natively (`delegate`, `send`, `wait`, `read`, `subscribe`, `unsubscribe`, `status`, `answer`, `cancel`, `models`, `request_env`), already proven across Wave 13 (`chat_08e45342`, `chat_887b610e`) and Wave 14 (`chat_1ca6ffb7`).
- By contrast, the current **Google Antigravity CLI (`0.2.30`)** drops MCP tools whose JSON schema exceeds `~600 bytes`: `answer.json` (`567 B`), `subscribe.json` (`423 B`), `status.json` (`290 B`), `cancel.json` (`282 B`), `models.json` (`247 B`), and `unsubscribe.json` (`231 B`) load as eager tools, whereas `send.json` (`686 B`), `read.json` (`699 B`), `wait.json` (`873 B`), `request_env.json` (`1376 B`), and `delegate.json` (`2073 B`) do not bind in active tool declarations.
- **Zero manual MCP setup is needed** when starting a fresh orchestrator chat under **Claude Code (`claude-opus-5.5`)** inside this Quantum Gravity workspace: all OpenResearch MCP tools work out of the box.

---

## 2. Step 0 Preflight (Run Once at Orchestrator Startup)

1. Confirm active delegation tools: verify `delegate`, `send`, `subscribe`, `status`, `answer`, `cancel`, and `models` are bound in your active tool list. Call `models` to verify current exact model IDs (`claude-opus-5.5`, `gpt-6.2-sol`).
2. Read repository rules (`AGENTS.md`), `WAVE14_SYNTHESIS_AND_TOE_STATUS.md`, and this playbook. Note `main` is `35f67a9beda43ede9f3e26620517ffbb4a975e1b` and quarantined Wave 12 (`c3c4dca`) is **strictly off-limits**.
3. Check **Wave 14 Gate 1** (`chat_1ca6ffb7-0065-4285-9d81-8bc5cfc6236b`, branch `research/wave14-gate1-audit-and-lattice-v2-2026-12-02`) via `status`:
   - If still `working` or `waiting`, call `subscribe` on `["chat_1ca6ffb7-0065-4285-9d81-8bc5cfc6236b"]` (answer any brief-decided question; escalate to user only if it requires a human gate). You may still launch Tracks `15B`–`15E` immediately and hold/update `15A`'s final synthesis until Gate 1 lands—OR include Gate 1's chat ID inside Track `15A`'s brief so `15A` waits/inspects its scratch mirror cleanly.
   - If already `completed`, read its final answer + scratch mirror `report.md` and pass its exact commit hash and verdict into Track `15A` before launching.

---

## 3. Standard `delegate` Dispatch Protocol

When launching a wave of parallel tracks:
1. Read each brief in `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-autonomous-orchestrator-setup-2026-12-02/wave15_briefs/` (for Wave 15) or write an equally self-contained standalone brief inside your wave coordination folder (for Waves 16–22). Every delegate sees **only** its `task` string—never assume shared chat history!
2. Pass exact `delegate` arguments:
   - `worktree: "own"` (isolates every track cleanly from `main`; workers commit to their own track branches without colliding).
   - `notify: true` (default — automatically delivers completions and blocking questions as incoming messages while keeping sub-chats tidy; only use `notify: false` if the user explicitly asks for top-level sidebar chats).
   - `effort: "xhigh"` for both `claude-opus-5.5` and `gpt-6.2-sol`.
   - `canDelegate`: set `true` **only** for Audit Lead tracks (`track15a` needs `canDelegate: true` to spawn a cross-family `gpt-6.2-sol` sub-auditor on Gate 3 `89cf71b` and Gate 1!); set `false` for research worker tracks so nesting stays 1–2 levels shallow.
   - `clientRequestId`: deterministic per launch (e.g., `"wave15-track15a-v1"`) so retries never duplicate runs.
   - Explicitly embed the **Remote GPU Prohibition (`$0` GPU)** inside every task unless the user has explicitly authorized a dollar cap for that specific stage.
3. Dispatch all independent tracks for a wave in one turn, then **end your turn** (do **not** call `wait` in a polling loop). The reactive message system wakes you whenever any delegate asks a question or finishes.
4. **Question Triage (`answer`):**
   - If a worker asks a technical/scoping question already answered by `AGENTS.md`, `WAVE14_SYNTHESIS_AND_TOE_STATUS.md`, or its brief (e.g., base commit, thread caps, offline Lean path, scratch mirror format), answer immediately via `answer` without bothering the user.
   - If a worker asks to spend remote GPU budget (`> $0`), edit `paper1/` or `paper2/`, push branches/open PRs, or declare a fundamental physics pivot/branch kill, pause and ask the user.

---

## 4. Mandatory Cross-Family Verification Rule

No physics claim, proof, or statistical fit enters the candidate ToE ledger without independent cross-family adversarial verification:
- Any track authored by `gpt-6.2-sol` (e.g., Wave 14 Gates 2, 4, 5a/6; Wave 15 Tracks `15B`, `15C`, `15E`) **must** be adversarially audited by `claude-opus-5.5` (rewriting key checks independently from scratch, never merely reading code).
- Any track authored by `claude-opus-5.5` (e.g., Wave 14 Gate 3 `89cf71b`, Gate 1; Wave 15 Track `15D`) **must** be adversarially audited by `gpt-6.2-sol`! That is why **Track 15A (`claude-opus-5.5`) has `canDelegate: true` and must delegate Gate 3 (and Gate 1) sub-audits to `gpt-6.2-sol`**.

---

## 5. Mandatory Hygienes Enforced on Every Wave (Zero Exceptions)

1. **Repo & Git Hygiene:** Base all new exploratory tracks cleanly on `main` (`35f67a9` or newer user-approved `main`). Keep `paper1/`, `paper2/`, `paper3_su3_kms/`, `paper4_4d_graviton_bootstrap/` untouched unless executing an approved paper PR with that paper's `README.md` read first. Commit zero raw dataset binaries and zero `.pytest_cache` / `__pycache__` artifacts. Never run `git push` or create PRs unless the user asks.
2. **Thread & Offline Safety:** Always run local verification with:
   `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`
   and `pytest -p no:cacheprovider -W error`.
3. **Lean 4.36.0 Discipline:** Pure `Init` only (no external imports), `0` warnings, `0` `sorry`, axioms restricted to `[propext, Classical.choice, Quot.sound]`, zero `native_decide`/`ofReduceBool`, and mandatory live Lean compiler rejection tests on mutated inputs in `pytest`.
4. **Figures & Reporting Hygiene:** `ArialMT` / `Arial-BoldMT` only verified via `pdffonts`, zero raw `$...$` mathtext breakage, visual PNG inspection for zero overlaps, byte-identical scratch mirror under `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/<track-slug>/`, clickable `file://` links only (never desktop side-panel link schemes), backticked dollar amounts (`$0`), and zero occurrences of the banned 3-letter token.

---

## 6. Three Non-Negotiable Human Escalation Gates

Even under `/goal`, **always pause and get explicit user confirmation** before crossing any of these three lines:
1. **Remote GPU Compute Spend `> $0`:** Never authorize or spend remote Modal/cloud GPU credits (e.g., unlocking Wave 14/15 Gate 5b) without explicit user dollar-cap sign-off after audited CPU pre-flight passes.
2. **Major Branch Kill or Fundamental Pivot:** E.g., dropping heterotic $\mathbb{Z}_{12}$ `(3,4,4)` in favor of F-theory $h^0-\chi=1$, dropping monotone Type $\mathrm{II}_1$ DE relaxation if data rules it out, or shelving Paper II horizon echoes.
3. **Public/Persistent Repo State Changes:** Any `git push`, GitHub PR creation, or manuscript edit inside `paper1/`–`paper4/`.

---

## 7. Wave 15 → Wave 22 Decision & Promotion Matrix

| After Wave | Promotion Gate (Advance) | Hold / Pivot Condition (Escalate or Re-target Next Wave) |
| :--- | :--- | :--- |
| **Wave 15** | `15A` returns zero unaddressed `CRITICAL`s across Wave 14 Gates 1–6; **AND** (`15B` finds a validated `8x` IR-matched primal witness **or** certifies a clean full-EFT obstruction); **AND** (`15C` heterotic $\mathbb{Z}_{12}$ OR `15D` F-theory stabilizes $(S,T,U)$ with rank-3 Yukawas); **AND** `15E` IKKT bootstrap closes finite-$N$ moment bounds cleanly & resolves freezing vs thawing on 27-file hub. | If **both** `15C` and `15D` fail moduli stabilization or rank-3 Yukawas, escalate UV branch pivot to user before Wave 16. If `15B` certifies a general unitary 1-loop no-go across *all* IR prescriptions and genus-1 shifts, escalate bootstrap premise revision before launching `4`-way closure. |
| **Waves 16–17** (UV + Loop + Corner Merge) | Single stabilized UV vacuum (`15C` or `15D` winner) yields exact matched Wilson coefficients inside `15B`'s converged `8x` 1-loop SDP island + matched species scale + $\tau_p$; `15E`/Gate 3 produces one concrete causal-diamond projector + boosted-frame invariance + Kerr $R(\omega)$ wall response; non-perturbative IKKT `SU(2..4)` CPU gate passes `< 1.5` SE / bootstrap convergence. | Request user approval before unlocking conditional `<= $100` Modal GPU scaling for large-$N$ IKKT (`N=16..64`) **only** if small-$N$ CPU gate is green and cross-family audited. |
| **Waves 18–20** (End-to-End 4-Way Closure & Cosmology) | Derived effective DE potential / relaxation scale + derived Kerr echo reflectivity $R(\omega)$ originate from the *same* stabilized vacuum parameters without free fudge factors, passing joint `5`-dataset cosmological likelihood & live GWOSC bounds. | If derived vacuum parameters violate live DESI DR2 / Pantheon+ / DES-SN5YR / Planck / GWOSC / Super-K at `> 3 sigma`, mark branch **falsified** honestly, record in negative-results ledger, and pause for user decision. |
| **Waves 21–22** (Full Adversarial Audit & Publication Prep) | Independent cross-family red-team confirms zero `CRITICAL`s across the entire `Axioms -> UV -> Non-pert -> 4D Loop Gravity -> SM + Cosmology/GW` chain; all Lean 4 certificates compile cleanly (`0` warnings/`sorry`); frozen falsification dossier stamped for Euclid DR1, DESI DR3, LIGO O5/ET/CE, LISA, Hyper-K, CMB-S4; clean paper-scoped diff drafts ready for user PR review. | Present complete verified ToE Dossier + summary of every remaining open limit + `<!-- GOAL_COMPLETE -->`. |
