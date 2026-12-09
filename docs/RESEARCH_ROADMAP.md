# Research roadmap: contribution-first, evidence-first

## Active program and sequencing

Endometriosis is the sole active disease. [research/portfolio.json](../research/portfolio.json) is the machine-readable selection; the roadmap records the rationale. Only the classifier reconciliation is selected; bounded preflight is recorded and the task is blocked until the missing evidence and independent design approval are available. After a reviewed decision or a documented no-go, the operator may select a different candidate; no automatic promotion of deferred work. Do not expand to another disease or build general-purpose infrastructure unless the operator explicitly changes the portfolio. All historical reports remain evidence with their original limitations. The [contribution standard](CONTRIBUTION_STANDARD.md) applies to new work.

### P0 — Resolve the existing classifier audit's marginal contribution

- [x] Bounded [preflight and synthetic verification](research-notes/MATRISOME_RECONCILIATION_PREFLIGHT_2026-12-09.md) recorded; no additional human array verified. **Blocked:** full preprint/supplements, verified local raw inputs and separate frozen-design review. Do not repeat the same acquisition attempt or open additional infrastructure tasks.
- [ ] Freeze and separately review the design for [matrisome-audit-reconciliation](../research/tasks/matrisome-audit-reconciliation.json). Compare the November 15 Open-Disease audit with Cook et al.'s [original study](https://doi.org/10.1007/s43032-023-01359-w) and Krikun and Alkhateeb's [November 17 preprint](https://doi.org/10.64898/2026.11.15.26368137). Do not assume additional matches, priority or misconduct from dates or counts alone. The preprint v1 abstract reports 26 decompressed-file SHA-256 matches; our report claims 34 header/first-100-cell physical matches. Resolve set membership and actual partition definitions; 34 minus 26 alone cannot establish an eight-scan increment. Full methods/supplements and raw measurements are not yet verified for this reconciliation.
- [ ] Produce the source-linked reconciliation, aggregate comparison, rerun/verification status, and a separate skeptical review. Choose advance, revise, retire or inconclusive.
- [ ] If a consequential, original, independently checkable delta survives, prepare a versioned research brief and reproducibility package; propose specific external methodological review to the operator. If it does not, cite the independent work, retain the verified results and explicitly retire or narrow the standalone novelty claim.

Exit: a reviewed decision and usable package or a documented reason not to advance. The goal is not necessarily a paper on this particular classifier.

### Candidate A — systematic biomarker validation (not selected)

After the P0 decision, compare this candidate against feasible biological discovery and resource work before proposing a bounded, preregistered study of published endometriosis molecular classifiers. Do not repeat general diagnostic accuracy reviews. Define search databases, exact search strings, cutoff dates, inclusion criteria, screening/exclusion log, unit (paper/model/validation claim), primary risk-of-bias and reproducibility endpoints, applicable baseline and uncertainty, and maximum compute. Start with the existing [2026 review of 45 publications](https://pubmed.ncbi.nlm.nih.gov/41675639/), [2026 review of 22 studies](https://doi.org/10.3389/fmed.2026.1907483), and [November 17 classifier reassessment](https://www.medrxiv.org/content/10.64898/2026.11.15.26368137v1). Check their full inclusion tables, risk-of-bias domains, source overlap and search dates; the intended delta must be measurement/provenance-specific, not another pooled AUC. Use [PROBAST+AI](https://doi.org/10.1136/bmj-2024-082505) for prediction-model development/evaluation where applicable; distinguish apparent, internal and external evaluation, add explicitly justified overlap and leakage checks, and use a reporting checklist appropriate to the study design. Do not claim full-text review based on an abstract. Establish whether enough genuinely independent, eligible data are available before promising corrected performance estimates. Separate assessment of published claims from any model reanalysis. Do not rerun models using contaminated cohorts and call them external validation. Promote this candidate to a new P0 v3 task only if review finds an identifiable unmet need and feasible evidence.

### Candidate B — provenance-aware cohort registry (not selected)

Derive a small versioned aggregate registry and reusable validation utility from the flagship evidence, not a speculative website. Compare existing EndometDB, other endometriosis resources and duplicate-detection tools (including doppelgangR), and check tools/checklists linked by the November 17 preprint. A registry is justified only for an unmet, independently testable user need that affects research design. Define researcher use case, study/accession aliases, recruitment provenance, platform, phase/tissue/control metadata, relationship types (measurement reuse, shared cohort, suspected overlap, unknown independence), evidence locator and confidence. Release only lawful, non-identifying aggregate metadata; never publish sample-level crosswalks. Require documented inputs and outputs, synthetic positive/negative fixtures, an independently checked real aggregate example, pinned version and usage instructions. No GUI or generic platform before a working utility clears this gate.

### Candidate C — biological discovery: test competing explanations (not selected)

The long-term objective remains original disease biology. The normal-peritoneum study motivates a comparison that separates normal tissue/anatomical differences, cell composition and disease-associated change. Existing audited cohorts do not yet qualify for the full three-arm design. Reopen only after a source and preflight establish pathology, comparable pelvic sites and adequate donor/run support, or a prospectively justified orthogonal design with genuinely discriminating evidence. Integrate human genetics and independent functional/protein measurements when they bear on the same mechanism; never equate association with causation.

The [MMP2 activity task](../research/tasks/peritoneal-mmp2-activity.json) is explicitly deferred at P2, without a classifier dependency. Before promoting it, assess direct assay evidence, source coverage and potential to distinguish mechanisms; a limited search cannot establish literature-wide direction. At the next portfolio decision, compare MMP2 and other feasible orthogonal biological designs against Candidates A/B; prioritize the biological experiment when it can resolve an important uncertainty with comparable feasibility. Do not assume that a broader audit must precede all discovery. The [completed outflow obstruction comparison](research-notes/OUTFLOW_OBSTRUCTION_ENDOMETRIOSIS_2026-11-23.md) is not reopened without new ascertainment evidence. The original FOSB reproduction remains blocked. If the selected task is blocked, document the exact condition for reopening and the least costly valid resolution. After one bounded attempt, propose an operator-approved pivot or pause rather than force a result or leave all research stuck. Do not weaken criteria.

## Release milestones (gates, not deadlines)

1. Reconciliation and decision package; no novelty claim beyond verified evidence.
2. One approved, feasible next flagship protocol or tested reusable resource; stop if redundant.
3. Execute and review one complete study, including negative findings, with a public-safe reproducibility package.
4. If warranted, prepare a manuscript or research resource release and a proposed external review/reproduction plan. Operator approval is required for external publication or outreach. Record actual DOI, publication status, independent reproduction and use only when verified.

Measure progress by consequential results and independently usable artifacts, then actual external scrutiny and uptake—not number of notes, tasks or models.

## Completed expression screen

The first genome-wide external screen is complete. Among 12,044 shared genes and 1,049 human Reactome pathways, none cleared discovery multiplicity control and none of ten locked candidates validated in Rome. All five nominated pathways reversed direction. [Full screen, validation and phase diagnostic](research-notes/CROSS_COHORT_DISCOVERY_RESULTS_2026-11-14.md)

Four earlier [FOSB comparisons](../README.md) remain documented. The original UCSF comparison requires individual eligibility evidence.

## Workbench milestones

- [x] Baseline synthetic Python/R pipelines, source catalog, tests and CI.
- [x] Agent instructions, machine-readable task queue, resource limits and local run-provenance scaffold.
- [x] Audit the full GPL570 platform and reconcile the GSE51981 group and phase fields across all 148 array records. [Annotation results](research-notes/GPL570_ANNOTATION_RESULTS_2026-11-13.md) · [Cohort evidence and unresolved donor eligibility](research-notes/GSE51981_COHORT_AUDIT_2026-11-13.md)
- [x] Run the synthetic Python/R CI and test the implemented rejection gates. Keep further regression testing in routine CI; it is not a separate research milestone.

Exit: an agent can select a bounded task, reproduce or report a blocker, and leave a source-cited handoff with its commands and limitations.

## Original UCSF reproduction (blocked on donor eligibility)

- [ ] Resolve the study's source rights, independent sample identities, diagnosis categories and menstrual phases, **before** inspecting an outcome.
- [x] Pin the complete GSE51981 processed array and specify the FOSB probe, contrasts, phase rules, negative control and multiplicity. [Frozen comparison](research-notes/GSE51981_FOSB_ENDPOINT_2026-11-13.md) · [Full matrix provenance and blocked outcome](research-notes/GSE51981_REPRODUCTION_STATUS_2026-11-13.md)
- [ ] Run a real public-data reproduction using the existing opt-in GEO + limma path and publish a permissible **aggregate** account of positive, null or failed results.
- [ ] Compare findings with source-backed published evidence, record failures and distinguish reanalysis of an existing cohort from genuinely independent replication.

Exit: a credible, reproducible computation or a documented blocker, **not** a validated disease target. See `docs/INDEPENDENT_RESEARCH_PLAN.md` and the current [reproduction issue #18](https://github.com/dovvnloading/Open-Disease/issues/18). The ~39 GB Seurat atlas, new ML models and novel drugs are **not** prerequisites.

## External cohort comparisons

- [x] Execute the single-probe GSE25628 proliferative-phase case–control comparison. The estimate was positive and its interval included zero. Controls had benign surgical indications and individual recent treatment was unknown. [Report](research-notes/GSE25628_FOSB_RESULTS_2026-11-13.md)

- [x] Resolve Finnish native assay identity for all 38 eligible donors and run the prospectively defined physical-probe test in seven shared chip/run/phase groups. The percentile difference was positive with an inconclusive exact test. [Chip census](research-notes/GSE141549_CHIP_CENSUS_2026-11-14.md) · [Result](research-notes/GSE141549_WG6_FOSB_RESULTS_2026-11-14.md)
- [x] Test the secretory-phase contrast in GSE120103. Verify the original scanner headers and retain the complete separation of clinical groups across slides as an attribution limit. [Result](research-notes/GSE120103_FOSB_RESULTS_2026-11-14.md)
- [x] Test a separately specified RNA-seq transcript contrast in eight proliferative biopsies. Retain the change of sign on participant omission. [Result](research-notes/GSE315857_FOSB_RESULTS_2026-11-14.md)
- [x] Assess whether the public records establish a common measurement for the pooled Finnish FOSB row. The audit found insufficient provenance for a cross-chip comparison. [Decision and reopening criteria](research-notes/GSE141549_FOSB_CROSS_PLATFORM_DECISION_2026-11-16.md)
- [ ] Audit GWAS fine mapping and public target evidence without treating nearest genes or uncalibrated scores as causal confidence.
- [x] Freeze each external comparison before inspecting its target outcomes and retain inconclusive results alongside positive estimates.
- [ ] If public data cannot answer a question, disclose the limitation and change research direction rather than automatically recruit a collaborator.

## Follow-up evidence from expression and genetics

A [Melbourne expression-summary check](research-notes/MELBOURNE_FIVE_GENE_RESULTS_2026-11-14.md) tested the one nominated gene represented in its high-detection panel. The [Swiss atlas supplement audit](research-notes/GSE266265_SUMMARY_FEASIBILITY_2026-11-14.md) found significance-filtered cell-type tables. The Swiss [epithelial object audit](research-notes/GSE266265_EPITHELIAL_FEASIBILITY_2026-11-14.md) verified sample-to-batch links and four capture batches containing six affected and seven comparator samples under the authors’ strict clinical rules. Its corrected count layer leaves raw-UMI provenance unresolved. A donor-level raw-count study now needs a verified original RNA count source and a frozen cell-type contrast. Reusing a discovery donor, a second paper on the same arrays or a phase subset of an evaluated cohort cannot supply new replication. [Prior cohort reuse and literature](research-notes/CROSS_COHORT_PRIOR_EVIDENCE_2026-11-14.md)

The [Swiss glandular study](research-notes/SWISS_GLANDULAR_RESULTS_2026-11-14.md) now reports a prospectively defined corrected-expression comparison in those 13 donors. The positive combined score had exact p = 0.167. All five earlier whole-tissue reversals persisted after matching the genes.

The [completed Human Endometrial Cell Atlas audit](research-notes/HECA_GLANDULAR_FEASIBILITY_2026-11-14.md) located 13 donors across two contributing studies in the proliferative functionalis gland states. Verified cell and library annotations left only two independent Oxford case–control pairs sharing any qualifying gland cells within a capture. Huang had no mixed capture. Even the most permissive Oxford design has a two-sided p-value floor of 0.50. A higher-resolution computational test needs a different cohort or a prospectively justified cross-library design. [Cell and library census](../evidence/heca-glandular-2026-11-14/cell-library-support.json)

The [two additional proliferative whole-tissue comparisons](research-notes/EXTERNAL_BULK_PATHWAYS_RESULTS_2026-11-14.md) gave opposing combined estimates. A physical scan audit found extensive reuse across the U.S. archives. Matching 111 pathway genes across all five analyzed groups preserved the direction differences. The [subsequent locus audit](research-notes/GWAS_3P21_COLOCALIZATION_AUDIT_2026-11-16.md) examined what published colocalization at 3p21 could establish about inherited susceptibility.

## Possible future disease tracks

ALS (TDP-43 splicing), type 1 diabetes (islet/immune evidence), idiopathic pulmonary fibrosis (fibroblast states) and ME/CFS (cohort-reproducible phenotypes) remain **unstarted computational questions**, each needing its own protocol. We are not building a universal cure engine.
