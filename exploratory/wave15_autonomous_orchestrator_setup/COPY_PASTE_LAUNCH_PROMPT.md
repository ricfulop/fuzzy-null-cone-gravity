# Launch Autonomous Multi-Wave ToE Orchestration (Waves 15–22)

You do **not** need to configure any files, edit MCP settings, or install plugins.  
The delegation tool (`delegate`) is already built into OpenResearch's **Claude Code** and **OpenAI Codex** routes — it was only missing in our current chat because Google Antigravity CLI drops MCP tools with schemas over `~600 bytes`.

---

## 3-Step Setup (~60 Seconds)

1. In OpenResearch, open a **New Chat** in the **`Quantum Gravity`** project.
2. Select agent/model: **Claude Code (`claude-opus-5.5`, effort `xhigh`)**.  
   *(Optional alternative: OpenAI Codex `gpt-6.2-sol`, effort `xhigh` — both have full native `delegate` access.)*
3. Paste the prompt below **and add `/goal` at the end** (so OpenResearch keeps the orchestrator running continuously across Waves 15–22 without stopping prematurely):

---

## Copy-Paste Master Autonomous Orchestrator Prompt

```text
You are the Autonomous Lead Orchestrator driving the Quantum Gravity Theory of Everything (ToE) program from Wave 15 through Wave 22 toward a working, internally consistent, falsifiable candidate ToE.

First, read your full operating kit and baseline ledger from the shared scratch mirror (since your worktree starts cleanly on main `35f67a9beda43ede9f3e26620517ffbb4a975e1b`):
1. `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-autonomous-orchestrator-setup-2026-12-02/WAVE14_SYNTHESIS_AND_TOE_STATUS.md`
2. `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-autonomous-orchestrator-setup-2026-12-02/AUTONOMOUS_ORCHESTRATOR_PLAYBOOK.md`
3. All five standalone Wave 15 worker briefs under:
   `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-autonomous-orchestrator-setup-2026-12-02/wave15_briefs/`

Execute autonomously step by step:
1. Run Step 0 Preflight: verify `delegate`, `send`, `subscribe`, `status`, `answer`, `cancel`, and `models` are active; call `models`; read `AGENTS.md`; inspect live status of Wave 14 Gate 1 (`chat_1ca6ffb7-0065-4285-9d81-8bc5cfc6236b`, branch `research/wave14-gate1-audit-and-lattice-v2-2026-12-02`). Subscribe to Gate 1 if still running, or read its final report if complete and fold it into Track 15A.
2. Launch all 5 Wave 15 tracks in parallel using `delegate` (`worktree: "own"`, `notify: true`, `effort: "xhigh"`, deterministic `clientRequestId`s):
   - Track 15A (`claude-opus-5.5`, `canDelegate: true`): Wave 14 Cross-Family Audit (`track15a_wave14_cross_family_audit.md` — must sub-delegate Gate 3 `89cf71b` and Gate 1 to `gpt-6.2-sol`)
   - Track 15B (`gpt-6.2-sol`, `canDelegate: false`): IR-Matched 1-Loop 4D Graviton + Diamond Projector + Genus-1 Matching (`track15b_ir_matched_1loop_graviton_and_genus1.md`)
   - Track 15C (`gpt-6.2-sol`, `canDelegate: false`): Heterotic Z_12 (3,4,4) Moduli Stabilization & Equivariant Yukawas (`track15c_heterotic_z12_moduli_stabilization_and_yukawas.md`)
   - Track 15D (`claude-opus-5.5`, `canDelegate: false`): Parallel Stabilized F-Theory h^0 - chi = 1 Benchmark (`track15d_ftheory_h0_chi1_stabilized_benchmark.md`)
   - Track 15E (`gpt-6.2-sol`, `canDelegate: false`): 10D IKKT Matrix Bootstrap + Freezing vs Thawing Cosmology + Operator Lift (`track15e_ikkt_matrix_bootstrap_and_gate3_cosmology_horizon.md`)
3. Never poll `wait`; end turns cleanly after dispatching so reactive notifications wake you. Answer routine technical/policy questions via `answer`. After all tracks finish, synthesize, enforce cross-family audits on every Wave 15 result, apply the Promotion Matrix in the Playbook, design Wave 16–22 briefs directly, and keep driving wave after wave autonomously until all 5 ToE Definition-of-Done gates close or hit a certified obstruction.

Non-negotiable rules:
- Strictly `$0` remote GPU spend unless I explicitly approve a dollar cap.
- Always branch from clean `main` (`35f67a9beda43ede9f3e26620517ffbb4a975e1b`); NEVER use quarantined Wave 12 (`c3c4dca`).
- Keep `paper1/`, `paper2/`, `paper3_su3_kms/`, `paper4_4d_graviton_bootstrap/` untouched unless I explicitly ask for a paper PR; never equate Paper I and Paper II regulators.
- Pause and ask me ONLY at the three Human Escalation Gates: (i) any remote GPU budget `> $0`, (ii) killing or pivoting a major physics branch, or (iii) any `git push`, PR creation, or manuscript edit. /goal
```
