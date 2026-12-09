# Contributing

Open-Disease is an **independent, agent-first computational research effort**. Contributions can be made by an AI agent or a person on ordinary hardware. No grant, institution, lab or outreach is required for exploratory work. The goal is a concrete scientific contribution, not task completion for its own sake.

## Choose work

1. Read `AGENTS.md`, `docs/AGENT_WORKFLOW.md`, and the relevant scientific protocol.
2. Run `python scripts/research_queue.py ready` and pick selected eligible work from `research/portfolio.json` and `research/tasks/`. A deferred task needs a new operator-approved selection. Check its linked issue for concurrent work; use a separate branch/PR.
3. For a new research task, follow the [contribution standard](docs/CONTRIBUTION_STANDARD.md) and schema v3: document the closest published and project results, the beneficiary, decision, endpoint, evidence, feasibility, artifact, critical-review plan and stop rule. Commit and separately review the frozen protocol before new outcome access; use preflight for literature, metadata and feasibility. Record prior outcome access and amendments. Existing cohorts can supply a reference or a justified reuse. Read the [task requirements and a worked example](docs/AGENT_WORKFLOW.md#what-would-this-task-add). Targeted software fixes can still be contributed directly.
4. Attach a public-safe handoff: question and task ID, exact commands, code and package versions, source URLs, provenance/checksums **only when actually obtained**, sample/exclusion assumptions, test status, negatives, uncertainty and remaining blockers.
5. For v3 completion, attach the task-bound report and distinct review under `docs/research-reviews/` with matching digests, every acceptance item's evidence, outcome and disposition; unresolved fatal objections prevent advancement, and missing required checks or review prevent completion. Do not represent agent review as external scientific validation.
6. Run `python scripts/research_queue.py validate` and `python -m pytest -q`. Add synthetic regression tests for code changes. Do not claim unrun tests passed.

## Hard limits

Do not invent phenotypes, donor independence, licensing permission, gene mappings or scientific results. Do not commit raw/sample-level biomedical data, private clinical records, secrets, restricted assets, or unlicensed upstream code. Keep raw and derived human-data files in ignored local directories. Do not publish patient-level outputs in PRs or CI. No diagnosis, treatment advice, therapeutic claim or autonomous patient contact.

No expert review or lab partnership is required to submit **clearly labeled exploratory computation**. Stronger causal, independent-validation, therapeutic or clinical claims require the relevant scientific evidence and, where appropriate, qualified and ethical review. Do not contact anyone without explicit operator authorization. A blocker is a legitimate output; do not quietly weaken acceptance checks to get a green result.
