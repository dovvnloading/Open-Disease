# Scientific contribution standard

Effective for new and reactivated work after adoption. This standard complements the protocol, ethics and data-rights rules; it does not relax them. The roadmap defines active work. When any criterion conflicts with safe data access or scientific validity, stop rather than weaken the criterion.

## 1. Select a contribution, not an activity

Every proposed scientific task must answer all seven questions with specific evidence:

1. **Importance:** Who would use the result, and what research choice could change? A consequential correction, reproducible null result or resource that prevents an identifiable error qualifies.
2. **Prior art:** Identify the closest published work and project report, with primary-source URLs, dated searches (queries, coverage and exclusions), and what was already known. Compare actual methods/results, not titles. First use of a dataset by Open-Disease is not field novelty.
3. **Delta:** State the exact new observation or tested method and why it is consequential. Reuse is valid if it resolves an error or competing explanation, not merely produces another statistic.
4. **Discrimination:** Specify a falsifier, competing explanations, expected outcome patterns, primary endpoint, unit of independence and decision rule. Define an interval or meaningful-effect bound where applicable. Nonsignificance is not equivalence.
5. **Feasibility:** Verify rights, recruitment provenance, assay/metadata availability, confounder overlap, sufficient precision or achievable bounds and compute within the budget. A missing critical design variable is a blocker, not permission to substitute a proxy.
6. **Deliverable:** Name a standalone report or tested reusable artifact that an external researcher could understand and rerun. A literature summary, target list or synthetic demo alone is not a discovery.
7. **Review/stop:** Name how the claim will be challenged, what would end the investigation, and what new evidence would justify reopening.

A reviewer assesses these questions before new target outcomes are inspected. Reject vague proposals, duplicate work, untestable hypotheses, and questions already answered by available literature unless the task can identify a specific error or unresolved discrepancy. Do not rely on a numeric impact score or fill fields with boilerplate.

## 2. Portfolio and roles

- **Evidence integrity:** quantify a consequential design error, hidden dependency, ascertainment problem or uncertainty in an existing scientific claim. Verify against primary sources; distinguish errors from intent.
- **Research resource:** build only a demonstrably useful, versioned and tested artifact that removes a documented obstacle. Benchmark against relevant existing resources and a simple baseline. Document reuse rights and uncertainty; do not publish identifying crosswalks.
- **Biological discovery:** distinguish biological mechanisms, ideally using comparable independently recruited material or orthogonal measurements that can adjudicate specific competing predictions. Observational association is not functional or causal validation.

Endometriosis is the sole active disease. Maintain one primary flagship at a time; choose the highest-priority eligible P0 work in the roadmap. P1 supports the flagship or the next approved milestone; P2 is secondary. New P0 work requires a reviewed proposal and explicit roadmap change by the operator or an operator-authorized PR. If the flagship is blocked, record the exact blocker, cheapest legitimate resolution and reopening criteria. Do not indefinitely audit the same cohorts or switch to unrelated work because a task was difficult. A bounded null or retired claim frees the portfolio to move forward. Routine software fixes may proceed without a scientific task if tied to an actual defect or blocker.

Roles may be filled asynchronously by people or separate agent sessions; they are not a claim of staffing, and no scheduler is implied:

| Role | Required output |
| --- | --- |
| Investigator | Prior-art assessment, contribution plan, competing predictions, frozen protocol |
| Analyst | Executed commands and versions, input provenance, controls, complete permissible aggregate results, failures |
| Skeptical reviewer | Independent critical review of claim, prior art, study design, implementation, uncertainty, actual verification and alternative explanations; records unresolved objections |
| Research editor | Claim-to-source mapping, reproducible release candidate, comparison with prior work, limitations and release recommendation |
| Operator | Portfolio approval, budget/rights escalation, authorization of any external contact/submission, final release decision |

For a major claim use a reviewer who did not author the analysis where feasible (separate session/agent or human). The operator can fill that role if not the analyst. If no genuinely separate reviewer is available, retain the report as unreviewed; do not fabricate a review or mark v3 work done. A separate agent is an internal check, not independent scientific peer review, replication or evidence of causality.

## 3. Stage gates

| Gate | Minimum exit evidence | If it fails |
| --- | --- | --- |
| G0 Select | Dated prior-art comparison, concrete external use, consequential delta, feasible source and falsifier | Reject, narrow or log blocker |
| G1 Freeze | Commit the protocol: endpoint and estimand, independence unit, eligibility/exclusions, comparator, processing/train-test separation, confounders, controls, missingness, uncertainty, multiplicity, budget and decision rule; distinguish previously seen outcomes | Revise before outcome access or label analysis retrospective |
| G2 Execute | Pinned inputs and rights, exact code/commands, environment, output receipts, all applicable checks, complete permissible aggregate results and deviations | Stop on ambiguity or invalid design; report failure without inventing data |
| G3 Challenge | Separate review, independent arithmetic/code verification or attempted reproduction where feasible, strongest counterexplanation and issue-by-issue disposition; check novelty against latest accessible primary work | Revise or retire claim; do not promote unsupported conclusions |
| G4 Decide | Source-linked report and critical review, scientific outcome, explicit portfolio disposition, concrete next action/reopening evidence | Keep blocked if acceptance checks or review absent |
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

Valid track values: `evidence-integrity`, `research-resource`, `biological-discovery`. All other plan fields are nonblank strings. For a v3 task to become `done`, retain the existing real project `completion_pr` and add:

```json
{
  "completion": {
    "report": "docs/research-notes/ACTUAL-REPORT.md",
    "review": "docs/research-reviews/ACTUAL-REVIEW.md",
    "review_kind": "separate-agent",
    "disposition": "advance",
    "decision_reason": "Specific evidence and why it changes the research decision"
  }
}
```

Report and review must be distinct existing repository Markdown files in those respective directories. Review kind: `separate-agent`, `operator`, or `external-human` (use only if true, document actual scope and consent for any attribution). Disposition: `advance` (evidence justifies specific next step), `revise` (narrow/change claim or protocol), `retire` (no consequential delta or disproven explanation), `inconclusive` (insufficient precision/coverage despite completing approved work). These are portfolio decisions, not biological outcome labels. A `blocked` task has not satisfied acceptance checks; record a blocker and reopening condition. A completed task may have a negative or inconclusive result. It does not necessarily merit release. Older v1 tasks and the single completed v2 outflow task retain their original recorded status; do not add new legacy exemptions.

`python scripts/research_queue.py validate` checks schema, status, history, dependencies, required fields and referenced local completion artifacts. It cannot establish truth, novelty, reviewer independence, ethical permission or publication quality. Reviewers must check content and actual execution. Local `new-run` records copy both novelty and contribution plan; they remain ignored.

## 5. Critical-review record

Use [the review template](templates/research-review.md). Review primary sources and the frozen design, not just the analyst's summary. Record reviewer role, date, input commit, which commands/data were actually inspected or rerun, results and scope. List objections by severity, the evidence or revision addressing each, and remaining limitations. A fatal objection (e.g., leaked outcomes, nonindependent samples, unverifiable core computation, unsafe rights or a materially false prior-art claim) prevents advancing that claim. Never substitute a generic statement of approval for a review. Do not expose person/sample-level information.

## 6. Citable-release checklist

For a promising original result or resource, assemble a single versioned package: concise abstract and claim-specific figures/tables; source-linked methods and frozen design/deviations; full permissible aggregate outputs including negative results; executable commands, environment and code version; input identifiers, rights and checksums; independent verification scope; competing explanations and limitations; prior-art comparison, reviewer record and contribution attribution. Document what can and cannot be rerun without restricted inputs. For a resource, include a clear use case, data dictionary/API/CLI examples as applicable, synthetic regression fixtures, real aggregate validation and versioning.

Only recommend a preprint/manuscript if a consequential delta survives; avoid slicing one result into numerous papers. A completed audit that adds no new evidence should cite the relevant work and retire the standalone novelty claim. A meaningful negative result may merit release. Label internal notes, releases, preprints, peer-reviewed articles, external reviewer feedback and independent reproductions distinctly. Never assert a DOI, submission, acceptance, citation or third-party adoption without verification. Human contributors must meet the venue's authorship criteria; disclose relevant AI assistance as required, never list an AI as an author. Operator approval is required before archiving externally, submitting, or contacting anyone. No automated external action.

## 7. Impact ledger

At each flagship decision, update the roadmap with links and verified status of: original/corrective finding, reusable versioned artifact, independent implementation check, external human review/reproduction, actual citable release/publication, external use or citation, and a biological hypothesis that motivates a discriminating experiment. Distinguish planned, completed internally, blocked and externally verified. No milestone earns credit merely because an agent reports agreement or a task is closed.
