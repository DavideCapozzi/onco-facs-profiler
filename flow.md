# flow — working rules for agentic sessions (v1.1, 2026-11-27)

When the user writes **"flow"**, apply this file in full. It applies by default anyway.
Canonical copy: `~/projects/flow.md`. Repo copies are identical; change the canonical one, then re-copy.

## 1. Pareto first
- **Value test** before any check, search, question or subagent: name the decision it could change. None → skip it.
- Find the 20% of checks that decide 80% of the result, run those, stop.
- **Stop rule:** when no remaining check can change a decision, stop checking and write.
- Sources: large, curated resources first (atlases, portals, reviews of record). Record only what changes a decision; never catalogue for completeness.

## 2. Token budget (Pro plan)
- At most **3 subagents** per session, each on the smallest model that does the job (Haiku → Sonnet), with a narrow brief, a tool-call cap (~15, hard stop 20) and a notes file saved early.
- **Check ladder:** local file → API with curl + grep → subagent. Climb only when the rung below cannot answer.
- Reasoning, ranking and writing stay in the main session. Never read big files whole: `head`, `grep`, targeted reads.
- Reports short: what was done, what the user must decide, next step.

## 2b. Environment and installs
- **Pre-flight before planning:** the first tool call checks what the planned work needs (interpreter, venv/package manager, `sudo -n true`, data on disk, network). Missing → switch to the named fallback machine or stop and ask, before spending calls.
- **Safe installs only:** Python/R packages go in an isolated env (venv, conda env), never system pip. System packages: simulate first (`apt-get -s install --no-install-recommends …`); proceed only with 0 removals and no version change of installed packages; prefer the smallest package set. Never run downloaded installer scripts. `sudo` is the user's: give the exact command.

## 3. Git
- The agent always runs `git add` + `git commit` for the files it changed: short message, **never `Co-Authored-By`** or any other attribution line.
- The agent **never pushes**: it ends with the exact `git push` command for the user.
- Commit only files the session touched (`git commit -- <paths>`); repo-specific rules (branches, privacy) still apply.

## 4. Self-improvement loop — TOP PRIORITY, ALWAYS
- Every reply ends with one line: `Flow: <evidence> → <change>`.
  Evidence = performance of the workflow *in this session*: tool calls or subagents spent, checks that changed nothing, rework, errors, user corrections. Change = one concrete edit to the process.
- When a change is confirmed by the user or recurs twice, write it into this repo's workflow files (CLAUDE.md, skills, state) in the same session; if it is general, propose an edit to the canonical `flow.md`.

## 5. Deriving this repo's agentic workflow  `[PROVISIONAL — to be replaced]`
Placeholder until the gbm-asgr2-pipeline workflow has been used and reviewed. Until then, if the repo has no workflow, prompt:
> Read CLAUDE.md, README and any state/notes file. Propose the minimum that makes the next sessions cheaper: a state file ≤ 40 lines, a start and a handoff skill, deterministic checks as scripts. Nothing more until a session shows it is needed.
