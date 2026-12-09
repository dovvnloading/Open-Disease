# Frozen research design: [task ID]

Task: TASK-ID

- Date and design version:
- Prior outcomes already seen (which publications, target data, pilot results and when; distinguish confirmatory from retrospective):
- Researcher beneficiary, competing explanations, falsifier, decision table including ambiguous/no-go outcome:
- Dated prior-art searches with scope, exact queries, cutoffs, accessible full texts and remaining uncertainties:
- Primary source identifiers/releases, rights/access, actual cohort or measurement unit, recruitment/sampling overlap, assay/metadata support:
- Eligibility/exclusions, comparator, relevant confounders, missing data, batch/phase handling and leakage checks:
- Primary endpoint/estimand, effect size or identification/precision bound, uncertainty, multiplicity, secondary analyses:
- Negative/positive controls, baseline, expected test cases, independent verification plan:
- Compute/network budget and acquisition size estimate, stop/reopening rule:
- Deliverable, acceptance criteria, intended decision; what cannot be established:

Preserve the frozen version as a Git commit before new outcome access; record actual amendments and outcome access. A retrospective comparison remains retrospective.

## Separate design-review file (not part of this protocol)

Use a different Markdown file in docs/research-reviews/ after inspecting the committed protocol and task record. Include exact standalone lines (replace placeholders):

    Task: TASK-ID
    Protocol SHA256: ACTUAL-PROTOCOL-BYTE-DIGEST
    Plan SHA256: ACTUAL-TASK-PLAN-DIGEST
    Verdict: approve

Use `python scripts/research_queue.py plan-hash --task TASK-ID` for the plan digest. Record the reviewer role, date, actual protocol commit, author involvement/conflicts, source coverage and limitations, check-by-check assessment of the seven selection questions and frozen design, objections/resolutions, and any conditions before data access. Only record Verdict: approve if defensible; otherwise record objections and withhold the design record. Never imply that agent approval is independent scientific validation. No human/sample-level records in either artifact.
