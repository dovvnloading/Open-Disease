# Scientific contribution standard

Effective for new and reactivated work after adoption. This standard complements the protocol, ethics and data-rights rules; it does not relax them. The roadmap explains the scientific priorities; [research/portfolio.json](../research/portfolio.json) defines the selected work for the queue. When any criterion conflicts with safe data access or scientific validity, stop rather than weaken the criterion.

## 1. Select a contribution, not an activity

Every proposed scientific task must answer all seven questions with specific evidence:

1. **Importance:** Who would use the result, and what research choice could change? A consequential correction, reproducible null result or resource that prevents an identifiable error qualifies.
2. **Prior art:** Identify the closest published work and project report, with primary-source URLs, dated searches (queries, coverage and exclusions), and what was already known. Compare actual methods/results, not titles. First use of a dataset by Open-Disease is not field novelty.
3. **Delta:** State the exact new observation or tested method and why it is consequential. Reuse is valid if it resolves an error or competing explanation, not merely produces another statistic.
4. **Discrimination:** Specify a falsifier, competing explanations, expected outcome patterns, primary endpoint, unit of independence and decision rule. Define an interval or meaningful-effect bound where applicable. Nonsignificance is not equivalence.
5. **Feasibility:** Verify rights, recruitment provenance, assay/metadata availability, confounder overlap, sufficient precision or achievable bounds and compute within the budget. A missing critical design variable is a blocker, not permission to substitute a proxy.
6. **Deliverable:** Name a standalone report or tested reusable artifact that an external researcher could understand and rerun. A literature summary, target list or synthetic demo alone is not a discovery.
7. **Review/stop:** Name how the claim will be challenged, what would end the investigation, and what new evidence would justify reopening.

Preflight may read published outcomes, check source availability and permissions, inspect design/metadata without opening new target measurements, and run synthetic feasibility checks within the task budget. Before new target outcome extraction, analysis or model fitting, a separate reviewer assesses these questions and the frozen design. Reject vague proposals, duplicate work, untestable hypotheses, and questions already answered by available literature unless the task can identify a specific error or unresolved discrepancy. Do not rely on a numeric impact score or fill fields with boilerplate.

## 2. Portfolio and roles

- **Evidence integrity:** quantify a consequential design error, hidden dependency, ascertainment problem or uncertainty in an existing scientific claim. Verify against primary sources; distinguish errors from intent.
- **Research resource:** build only a demonstrably useful, versioned and tested artifact that removes a documented obstacle. Benchmark against relevant existing resources and a simple baseline. Document reuse rights and uncertainty; do not publish identifying crosswalks.
- **Biological discovery:** distinguish biological mechanisms, ideally using comparable independently recruited material or orthogonal measurements that can adjudicate specific competing predictions. Observational association is not functional or causal validation.

Endometriosis is the sole active disease. Maintain one selected P0 flagship and only explicitly selected P1 supporting tasks in [research/portfolio.json](../research/portfolio.json); P2 and other candidates are `deferred` with reasons. Dependencies describe actual required predecessor outputs, never arbitrary sequencing between unrelated topics. Selecting a task requires a reviewed contribution proposal and an operator-approved change to the roadmap and portfolio; agents may propose changes but cannot self-authorize them. The queue rejects unselected v3 tasks marked ready, stops offering work after the selected flagship is done, and can pause all work with `"flagship": null` and an empty supporting list. If the flagship is blocked, only explicitly selected supporting work may resolve the blocker. Otherwise record the exact blocker, cheapest legitimate resolution and reopening criteria, and propose the next decision. Do not silently switch tracks, indefinitely audit the same cohorts, or keep a biological task artificially blocked by an unrelated audit.

At each flagship decision, compare feasible biological-discovery, evidence-integrity and resource candidates against the seven selection questions. Prioritize a genuinely discriminating biological observation whenever equally consequential and feasible; evidence audits and resources should remove an identifiable bottleneck for such research, not become an indefinite substitute. A bounded null result, unresolved blocker or retired claim can justify changing the portfolio rather than forcing completion. Routine software fixes may proceed without a scientific task if tied to an actual defect or bottleneck.

Roles may be filled asynchronously by people or separate agent sessions; they are not a claim of staffing, and no scheduler is implied:

| Role | Required output |
| --- | --- |
| Investigator | Prior-art assessment, contribution plan, competing predictions, frozen protocol |
| Analyst | Executed commands and versions, input provenance, controls, complete permissible aggregate results, failures |
| Skeptical reviewer | Independent critical review of claim, prior art, study design, implementation, uncertainty, actual verification and alternative explanations; records unresolved objections |
| Research editor | Claim-to-source mapping, reproducible release candidate, comparison with prior work, limitations and release recommendation |
| Operator | Portfolio approval, budget/rights escalation, authorization of any external contact/submission, final release decision |

Use a design reviewer and a completion reviewer who did not author the respective design or analysis (a separate session/agent or human; they may be the same reviewer at both gates). The operator can fill that role if not the analyst. If no genuinely separate reviewer is available, retain the report as unreviewed; do not fabricate a review or mark v3 work done. A separate agent is an internal check, not independent scientific peer review, replication or evidence of causality.

## 3. Stage gates

| Gate | Minimum exit evidence | If it fails |
| --- | --- | --- |
| G0 Select | Dated prior-art comparison, concrete external use, consequential delta, feasible source and falsifier | Reject, narrow or log blocker |
| G1 Freeze | Commit and obtain a separate recorded approval of the exact protocol and task plan: endpoint and estimand, independence unit, eligibility/exclusions, comparator, processing/train-test separation, confounders, controls, missingness, uncertainty, multiplicity, budget and decision rule; distinguish previously seen outcomes | Revise before outcome access or label analysis retrospective |
| G2 Execute | Pinned inputs and rights, exact code/commands, environment, output receipts, all applicable checks, complete permissible aggregate results and deviations | Stop on ambiguity or invalid design; report failure without inventing data |
| G3 Challenge | Separate review, independent arithmetic/code verification or attempted reproduction where feasible, strongest counterexplanation and issue-by-issue disposition; check novelty against latest accessible primary work | Revise or retire claim; do not promote unsupported conclusions |
| G4 Decide | Source-linked report, separate review tied to report/plan digests, evidence for every acceptance item, scientific outcome, portfolio disposition, concrete next action/reopening evidence | Keep blocked if required checks or review absent; a documented retirement may be complete if the approved acceptance checks allow it |
| G5 Release (optional) | Reviewed original contribution or useful resource, public-safe reproducibility bundle and editor checklist below, operator authorization | Retain internal/exploratory report; no external submission |

For inference, use the actual independent unit (usually donor, not cells, arrays or case-control pairs). Identify same-sample and cohort reuse without attempting reidentification. For predictions, train preprocessing/feature selection/tuning only on training data; freeze evaluation protocol before examining independent test labels, verify separation at specimen/donor/cohort level where possible, report unresolved independence and phase/batch confounding. Do not call an outcome-informed or jointly preprocessed holdout independent. Distinguish software reruns, independent implementation checks, independent cohorts and external reproduction. Preserve negative controls, all tested families, failed runs and meaningful uncertainty. Do not chase significance, change endpoints after observing outcomes without labeling amendments, or repeat analysis until a desired direction appears.

## 4. Schema v3 contract

Retain every required v2 field and novelty/history check. Add this object (illustrative placeholders below must be replaced with concrete task-specific statements):

```json
{
  "contribution_plan": {
    "track": "evidence-integrity",
    "beneficiary": "Specific researcher or research use case",
    "decision": "Research choice and result-dependent alternatives",
    "primary_endpoint": "Defined measurement, denominator and unit",
    "feasibility": "Available sources, rights, design support and budget",
    "artifact": "Specific reusable report or tested resource",
    "review_plan": "Separate critical-review and verification method",
    "stop_rule": "Finite stopping condition and reopening evidence"
  }
}
```

Valid track values: `evidence-integrity`, `research-resource`, `biological-discovery`. All other plan fields are nonblank strings.

### Start preflight, then freeze and review

A selected v3 task marked `ready` may start preflight immediately. Use `new-run --phase preflight` (the default). `ready` displays `[preflight only]` until a valid design record exists. Preflight is not permission to evaluate new target outcomes. If published outcomes are already known, record them; specify the additional comparison to be frozen. Use [the design template](templates/research-design.md) to commit a protocol under `docs/research-plans/`. The first nonheading metadata line must be `Task: TASK-ID` (exactly one such line). Record the actual protocol commit SHA after committing the protocol. A separate reviewer examines the protocol and the task record, computes the SHA-256 of the protocol's exact bytes, and runs:

    python scripts/research_queue.py plan-hash --task TASK-ID

Save the design review under `docs/research-reviews/` with exactly one line each: `Task: TASK-ID`, `Protocol SHA256: HEX`, `Plan SHA256: HEX`, `Verdict: approve`. Use this verdict only after substantive approval; an unfavorable review remains a record but does not authorize analysis. Include reviewer role, reviewed commit, what was already known, preflight evidence, objections and responses. Add to the task:

```json
{
  "design": {
    "protocol": "docs/research-plans/ACTUAL-PROTOCOL.md",
    "review": "docs/research-reviews/ACTUAL-DESIGN-REVIEW.md",
    "review_kind": "separate-agent",
    "protocol_commit": "ACTUAL-40-CHARACTER-GIT-COMMIT-SHA"
  }
}
```

Run queue validation, then create a distinct local `new-run --phase analysis` record. The design/plan digests prevent silently changing substantive task fields or protocol content after review. They do not prove chronology, approval identity or that a named Git commit exists; inspect the Git history and reviewer evidence. Do not backdate. For a substantive amendment, preserve the original committed protocol, design review and outcome-access history; remove the old design record while drafting the amendment, compute a new plan hash, obtain separate review and restore the updated design. Label changes made after outcome access retrospective/exploratory, including eligibility or endpoint changes; do not reuse the old approval. For newly encountered papers or inputs, log what was known at the time and review a dated amendment before incorporating them into the primary analysis. No new reviewer is needed for cosmetic status/priority edits that leave the substantive plan unchanged.

### Completion

For a v3 task to become `done`, retain the real project `completion_pr` and add (example of an eligible evaluated result):

```json
{
  "completion": {
    "report": "docs/research-notes/ACTUAL-REPORT.md",
    "review": "docs/research-reviews/ACTUAL-REVIEW.md",
    "review_kind": "separate-agent",
    "disposition": "advance",
    "outcome": "positive",
    "unresolved_fatal_objections": [],
    "acceptance_evidence": ["Specific source or output establishing acceptance item 1"],
    "decision_reason": "Specific evidence and why it changes the research decision"
  }
}
```

Report and review must be distinct, task-specific, existing Markdown files in the respective directories, not symlinks or generic placeholders. Each must contain exactly one `Task: TASK-ID` line; the completion review additionally records the exact report byte digest (`Report SHA256: HEX`), substantive task digest (`Plan SHA256: HEX`), `Disposition: VALUE` and `Outcome: VALUE` as individual lines. The review is distinct from the design review. Re-review a changed report or plan rather than merely changing a hash. Supply one concrete evidence string per acceptance criterion in its listed order; if a required criterion was not met, keep the task blocked rather than treating an incomplete audit as success. An explicitly conditional criterion may be satisfied by documenting the prescribed no-go outcome. Scientific dependencies must be done before completion; a predecessor's `done` is not evidence that its particular hypothesis was supported. Verify that its required output actually exists and is usable.

Review kind: `separate-agent`, `operator`, or `external-human` (use only if true, document scope and consent for attribution). Disposition: `advance` (specific next step justified), `revise` (change/narrow claim or protocol), `retire` (no consequential delta or explanation disproven), `inconclusive` (insufficient precision/coverage despite completing approved work). Outcome: `positive` (supports the preplanned prediction or audit criterion), `negative` (contradicts it or meets prespecified meaningful null/equivalence bounds), `mixed`, `inconclusive`, or `not-evaluated`. Nonsignificance alone does not establish a negative/equivalent result. Outcomes and portfolio dispositions are separate; a meaningful negative result may advance. Evaluated outcomes require a frozen design review. If preflight establishes redundancy without analysis and the original acceptance checks allow closure, `not-evaluated` may revise/retire or remain inconclusive, never advance. Unresolved fatal objections prevent advancement; document them in the report, review and `unresolved_fatal_objections`. A fatal flaw may justify a reviewed retirement, not an unsupported scientific claim.

A `blocked` v3 task requires `blocked_reason` and `reopen_when`. A `deferred` task requires `deferred_reason`; it is not runnable until an explicit portfolio decision. Non-done tasks cannot carry completion metadata. Older v1 tasks and the single completed v2 outflow task retain their originally recorded status; do not add legacy exemptions.

`python scripts/research_queue.py validate` checks schema, portfolio selection, status, history, dependencies, task-specific artifacts and digest consistency. `ready` and `new-run` use the selected portfolio. Local run records copy the task snapshot and substantive hash, phase and plan; they remain ignored. The CLI does not control other code execution, grant access, authenticate reviewers, verify external PR links/commit history, enforce budgets, or establish scientific truth or novelty. A malicious editor could fabricate matching artifacts; human/agent review of actual evidence and Git history is still necessary. Only approved design records permit the CLI to create an analysis-phase stub, and only recorded accepted results can be completed. Avoid building additional automation unless an actual bottleneck warrants it.

## 5. Critical-review record

Use [the completion review template](templates/research-review.md) and the separate [design template](templates/research-design.md). Review primary sources and the frozen design, not just the analyst's summary. Record reviewer role, date, input commit, which commands/data were actually inspected or rerun, results and scope. List objections by severity, the evidence or revision addressing each, and remaining limitations. A fatal objection (e.g., leaked outcomes, nonindependent samples, unverifiable core computation, unsafe rights or a materially false prior-art claim) prevents advancing that claim. Never substitute a generic statement of approval for a review. Do not expose person/sample-level information.

## 6. Citable-release checklist

For a promising original result or resource, assemble a single versioned package: concise abstract and claim-specific figures/tables; source-linked methods and frozen design/deviations; full permissible aggregate outputs including negative results; executable commands, environment and code version; input identifiers, rights and checksums; independent verification scope; competing explanations and limitations; prior-art comparison, reviewer record and contribution attribution. Document what can and cannot be rerun without restricted inputs. For a resource, include a clear use case, data dictionary/API/CLI examples as applicable, synthetic regression fixtures, real aggregate validation and versioning.

Only recommend a preprint/manuscript if a consequential delta survives; avoid slicing one result into numerous papers. A completed audit that adds no new evidence should cite the relevant work and retire the standalone novelty claim. A meaningful negative result may merit release. Label internal notes, releases, preprints, peer-reviewed articles, external reviewer feedback and independent reproductions distinctly. Never assert a DOI, submission, acceptance, citation or third-party adoption without verification. Human contributors must meet the venue's authorship criteria; disclose relevant AI assistance as required, never list an AI as an author. Operator approval is required before archiving externally, submitting, or contacting anyone. No automated external action.

## 7. Impact ledger

At each flagship decision, update the roadmap with links and verified status of: original/corrective finding, reusable versioned artifact, independent implementation check, external human review/reproduction, actual citable release/publication, external use or citation, and a biological hypothesis that motivates a discriminating experiment. Distinguish planned, completed internally, blocked and externally verified. No milestone earns credit merely because an agent reports agreement or a task is closed. Record what each resource or finding enables in the next scientific decision. If the project has no feasible consequential biological question, say so and identify the evidence required rather than inventing a discovery.
