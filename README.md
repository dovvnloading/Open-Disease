# Open-Disease

**An independent, AI-first computational disease research project.**

Open-Disease is a place to aim research agents and bounded compute at difficult disease questions. Agents can audit public papers/data, write and test analyses, reproduce known findings, explore falsifiable hypotheses, and publish the *methods, failures, uncertainties and source-backed evidence*. The goal is useful work that future agents or researchers can build on—not a grant-funded lab, research consortium, clinical service or claim to have cured anything.

## Current endometriosis research

**Selected flagship (blocked after bounded [preflight](docs/research-notes/MATRISOME_RECONCILIATION_PREFLIGHT_2026-12-09.md)):** [reconcile the published classifier audit with the independent November 17 preprint](research/tasks/matrisome-audit-reconciliation.json). Determine the consequential new evidence, if any, before advancing a manuscript or claiming priority. See the [contribution standard](docs/CONTRIBUTION_STANDARD.md) and [stage-gated research roadmap](docs/RESEARCH_ROADMAP.md). The primary output is independently checkable science and reusable resources, not a larger agent framework.

- **Deferred candidate (requires a new portfolio decision): Does higher MMP2 protein in peritoneal fluid correspond to increased enzyme activity?** Four primary studies use different assays. The task distinguishes protein abundance, inferred activity and directly measured activity in fluid. [Study plan and sources](research/tasks/peritoneal-mmp2-activity.json)
- **How sensitive is the association between obstructed menstrual outflow and endometriosis to missed diagnoses?** In two clinical cohorts, recorded endometriosis was more common in the anatomical group expected to retain more menstrual flow. The difference would disappear with 17 additional diagnoses among 59 women recorded without endometriosis in the Beijing comparison group, or 16 among 109 in London. In London, horn excision was also 48.3 percentage points more frequent in the group with more diagnoses, leaving differential detection unresolved. [Analysis, published counts and reproduction](docs/research-notes/OUTFLOW_OBSTRUCTION_ENDOMETRIOSIS_2026-11-23.md)

## Public research notes (not peer-reviewed publications)

**The five-gene score rises in peritoneum from women without visible endometriosis.** It was higher in peritoneum than in paired uterine endometrium in all eight Finnish controls whose laparoscopy excluded endometriosis. The mean difference was **+29.22 within-array percentile points** (two-sided exact p = 0.0078). The same score previously rose in 23 of 25 external lesion–uterus pairs, and six matched cases showed little difference between lesion cores and adjacent peritoneum (−0.46 points). Ordinary tissue differences can therefore produce the direction previously seen with lesions. Any additional lesion-specific effect requires a comparison within anatomically matched peritoneal tissue. [Frozen control-donor experiment and results](docs/research-notes/NORMAL_PERITONEUM_UTERUS_RESULTS_2026-11-16.md) · [Earlier lesion cohorts](docs/research-notes/LESION_PANEL_SYNTHESIS_2026-11-15.md) · [Why all 13 German pairs are scanner-confounded, and which seven Finnish case pairs qualify for a narrower test](docs/research-notes/PERITONEAL_CONTROL_FOLLOWUP_2026-11-16.md)

**Uterine expression, inherited risk and long-term outcomes.** A Finnish case–control expression pattern reversed for 64.7% of 11,464 genes measured in Rome, including within shared scan dates, although the separate scan-order audit found all controls were scanned before cases on both mixed dates. A separate external GWAS check bounded the population-average effects of 12 published suggestive markers within odds ratios of 0.909 to 1.10. A three-registry analysis quantified the concentration of clear-cell and endometrioid histotypes among ovarian cancers at least ten years after recorded endometriosis. [Expression transfer](docs/research-notes/TRANSCRIPTOME_TRANSFER_RESULTS_2026-11-15.md) · [Genetic portability](docs/research-notes/INDIA_GWAS_PORTABILITY_2026-11-15.md) · [Long-lag registry evidence](docs/research-notes/LONG_LAG_OVARIAN_HISTOTYPES_2026-11-15.md)

**Audit of a published 100% classifier result.** Of 37 endometriosis test scans, 34 were also present among the 179 training arrays, including every mid-secretory test scan. Native scanner records and a separately implemented comparison of 100 raw measurement cells agreed on every match. The released code also used all 37 held-out diagnoses during batch correction before splitting the data. A separate, scan-disjoint matrisome benchmark ranked cases higher in 77 of 120 within-phase U.S. pairs, 44 of 48 Rome pairs and two of 12 Mumbai pairs. In the U.S. benchmark, giving each menstrual phase equal weight lowered the case-higher fraction from 64.2% to 53.0%. In Rome, the released counts guarantee at least 11 wins in 15 same-day comparisons, all with the case scanned later. [Full audit, benchmark and reproduction](docs/research-notes/MATRISOME_HOLDOUT_AUDIT_2026-11-15.md) · [Phase weighting, exact tests and scanner-day bounds](docs/research-notes/MATRISOME_RANKING_UNCERTAINTY_2026-11-23.md)

**Cross-cohort expression and genetics.** The Finland and Rome disease contrasts were opposite for 7,681 of 12,044 genes (correlation −0.431). On the two Rome scan dates containing both groups, every control was scanned before every case. In Mumbai, the disease contrast showed little alignment with either reference. An externally defined genetic panel shifted less than the remaining genes in Rome. [Genome-wide transfer and scan-order evidence](docs/research-notes/GENOME_TRANSPORT_2026-11-15.md) · [Melbourne disease and cycle comparisons](docs/research-notes/MELBOURNE_PATTERN_TRANSFER_2026-11-15.md) · [Genetic evidence and competing explanations](docs/research-notes/GENETIC_ANCHOR_TRANSFER_2026-11-15.md)

**What does the Finnish endometriosis expression score measure?** In 257 Melbourne biopsies, menstrual stage explained 71.5% of score variation after sequencing-batch adjustment. The mid-secretory score averaged 1.94 points above the mid-proliferative score. In Rome the score reversed, and the original scanner files showed that every control preceded every case on each shared scan date. Four external hybridization controls also shifted. Removing the measured Melbourne cycle patterns from the Finnish weights left most of the Rome reversal. Mumbai whole tissue and Swiss glandular cells gave near-zero estimates with different precision. [Melbourne phase result](docs/research-notes/MELBOURNE_PHASE_RESULTS_2026-11-15.md) · [Rome and Mumbai](docs/research-notes/GENOME_TRANSFER_RESULTS_2026-11-15.md) · [Cycle decomposition](docs/research-notes/CYCLE_COMPONENT_RESULTS_2026-11-15.md) · [Swiss glandular result](docs/research-notes/SWISS_GENOME_TRANSFER_2026-11-15.md)

**Genetics and population evidence.** The susceptibility-direction score selected from uterine genetics gave opposing estimates in Finland and Mumbai. Of the earlier 125 nominated genes and pathway members, ABO alone passed the published multi-tissue genetic-expression threshold. A separate comparison of ovarian cancer histotypes in three national registries quantified the persistence of a known association at least a decade after recorded diagnosis. [Directional genetic test](docs/research-notes/UTERINE_GENETIC_SCORE_RESULTS_2026-11-15.md) · [ABO and blood groups](docs/research-notes/GENETICS_AND_BLOOD_GROUPS_2026-11-15.md) · [Long-lag registry contrasts](docs/research-notes/OVARIAN_HISTOTYPES_LONG_LAG_2026-11-15.md)

**Genome-wide endometriosis screen.** We tested 12,044 genes and 1,049 Reactome pathways in Finland, then locked five genes and five pathways before evaluating them in a separately recruited Rome cohort. No candidate passed external validation. All five pathway estimates reversed direction, including the leading interleukin-37 signaling score. The report includes the complete aggregate results, candidate selection, multiple-testing corrections and independent reproduction. [Discovery and validation report](docs/research-notes/CROSS_COHORT_DISCOVERY_RESULTS_2026-11-14.md) · [Full result tables](evidence/cross-cohort-2026-11-14)

An independent Melbourne study published a complete high-detection probe table. It contained GLTP alone among the five nominated genes (two-sided p = 0.212, five-gene Holm p = 1.00). The other four genes were untested in that panel. [Melbourne follow-up](docs/research-notes/MELBOURNE_FIVE_GENE_RESULTS_2026-11-14.md)

**Swiss glandular epithelial cells.** In 3,564 proliferative glandular cells from 13 donors, all five pathway scores were higher in cases, matching the direction in Finland. Their prespecified average was +0.71 percentile points (exact two-sided p = 0.167). The Swiss comparison was inconclusive. Restricting the Finnish and Rome scores to identical measured genes preserved all five earlier reversals. [Study results and sensitivity checks](docs/research-notes/SWISS_GLANDULAR_RESULTS_2026-11-14.md) · [Three-cohort figure](evidence/swiss-glandular-2026-11-14/comparison.svg)

A follow-up [Human Endometrial Cell Atlas audit](docs/research-notes/HECA_GLANDULAR_FEASIBILITY_2026-11-14.md) traced 313,527 cell annotations to the underlying donors and libraries. Only two independent Oxford pairs shared qualifying gland cells in a capture library, and no Huang pair did. This design cannot resolve the Swiss pathway result at its prespecified threshold.

**Two additional proliferative biopsy studies.** The five-pathway average was −0.60 percentile points in Mumbai (17/35 assignments as extreme, p = 0.486) and +0.27 points in the U.S. study. The U.S. cases and controls were scanned on entirely separate dates. Eight of its eleven physical scans also appear in GSE51981. The five study estimates still differ in sign when scored on identical pathway genes. [Results and scan-overlap audit](docs/research-notes/EXTERNAL_BULK_PATHWAYS_RESULTS_2026-11-14.md) · [Five-cohort comparison](evidence/external-bulk-2026-11-14/comparison.svg)

**Earlier FOSB results.** Four external endometrial expression comparisons have tested the published positive FOSB direction. The strongest apparent signal came from the New Delhi arrays, where clinical groups occupied separate physical slides. The Finnish comparison controlled for run and histologic phase on a single verified chip and was inconclusive. These observational results leave the biological interpretation unresolved.

| Cohort and comparison | Case minus control | Interpretation |
| --- | ---: | --- |
| [Finland, 12 cases and 13 controls in seven shared run-by-phase groups](docs/research-notes/GSE141549_WG6_FOSB_RESULTS_2026-11-14.md) | +10.89 percentile points | Exact two-sided p = 0.159. The measured direction was positive, with inconclusive evidence. |
| [New Delhi, secretory tissue, equal weight for fertile and infertile groups](docs/research-notes/GSE120103_FOSB_RESULTS_2026-11-14.md) | +61.50 percentile points | Patient-level 95% CI +41.35 to +81.64. None of 15 slides contained more than one group. |
| [Eight proliferative RNA-seq biopsies, canonical transcript](docs/research-notes/GSE315857_FOSB_RESULTS_2026-11-14.md) | +0.20 percentile points | The median difference changed sign under participant omission. |
| [Rome, proliferative tissue, eight cases and six controls](docs/research-notes/GSE25628_FOSB_RESULTS_2026-11-13.md) | +1.38 log2 units | 95% CI −0.65 to +3.41. Inconclusive. |

Each row has its own prospectively published definition. Assays, reference features, phases and control populations differ. Numerical magnitudes across rows cannot be combined directly.

Endometriosis is the only active disease research program. ALS, type 1 diabetes, pulmonary fibrosis and ME/CFS are possible later tracks, not staffed or validated projects.

## Give an agent a concrete task

Read [AGENTS.md](AGENTS.md) for operating rules and [the agent workflow](docs/AGENT_WORKFLOW.md) for evidence/handoff standards. Select a bounded task from [research/tasks](research/tasks) instead of asking an agent to "solve a disease":

    python scripts/research_queue.py validate
    python scripts/research_queue.py ready
    python scripts/research_queue.py history EndometDB

Each new schema-v3 task identifies its closest prior work, the evidence it adds, the researcher and decision it serves, its primary endpoint, feasibility, artifact, review plan and stopping rule. The selected work is defined by [research/portfolio.json](research/portfolio.json); preflight is distinct from analysis, which requires a frozen protocol and separate design review. A completion requires task-specific report and separate critical review bound by digests, evidence for every acceptance item, outcome and decision. See [contribution standard](docs/CONTRIBUTION_STANDARD.md). Reusing a cohort requires a specific reason. The history command searches known accessions, aliases and task records. An agent can create a **local, ignored** run record with `python scripts/research_queue.py new-run --task TASK_ID --agent AGENT_ID --out results/TASK_ID/run.json`. This creates a preflight stub; `--phase analysis` requires the frozen reviewed design. The queue is a lightweight coordination format, **not** an automatic scheduler or a compute sandbox. A task does not automatically authorize network access, external API costs, high-memory workloads or contact with people.

The [complete Finnish chip census](docs/research-notes/GSE141549_CHIP_CENSUS_2026-11-14.md) links physical addresses to native clinical records. Of 38 donors with one qualifying assay, 32 had a complete HumanWG-6 v2 address set. The [cross-platform audit](docs/research-notes/GSE141549_FOSB_CROSS_PLATFORM_DECISION_2026-11-16.md) found insufficient provenance to interpret the pooled normalized row as a single measurement.

### Original endometriosis reproduction (GSE51981)

- [Cohort audit](docs/research-notes/GSE51981_COHORT_AUDIT_2026-11-13.md) ([#15](https://github.com/dovvnloading/Open-Disease/issues/15)). Two GEO representations agree on all 148 records. Of these, 144 meet the phase rule. A [full ArrayExpress cross-check](docs/research-notes/GSE51981_ARRAYEXPRESS_2026-11-13.md) also found no individual donor or recent-treatment fields.
- [GPL570 annotation audit](docs/research-notes/GPL570_ANNOTATION_RESULTS_2026-11-13.md) ([#16](https://github.com/dovvnloading/Open-Disease/issues/16)). The 54,675 probe sets include 42,901 with a single valid symbol and Entrez identifier under the pinned rules. The report retains every mapping category.
- [Reproduction status](docs/research-notes/GSE51981_REPRODUCTION_STATUS_2026-11-13.md) ([#18](https://github.com/dovvnloading/Open-Disease/issues/18)). The complete processed matrix is pinned and the published FOSB comparison is specified. Zero arrays qualify under all protocol rules, so no biological effect was estimated.

## What works today

- A seeded synthetic end-to-end demo, structural cohort QC, source catalog and CI tests.
- Strict donor-level RNA pseudobulk utilities and exploratory differential-expression baseline, with an experimental edgeR v4 path ([model limitations](docs/EDGE_R_MODEL.md)). These have **not** analyzed the real large Seurat atlas.
- Sparse R/Seurat export utilities tested on artificial counts ([high-memory export guide](docs/ATLAS_EXPORT.md)).
- An opt-in official GEO downloader, metadata reconciliation, probe annotation audit, local manifest preparation and phase-aware R/limma implementation. The model has been tested on synthetic data. [GEO workflow](docs/GEO_MICROARRAY.md)
- Heuristic evidence ranking and strict study-separation checks as software prototypes, **not** established target biology.

### Run existing software

Requires Python 3.11+; for R workflows, install the relevant Bioconductor dependencies separately.

    git clone https://github.com/dovvnloading/Open-Disease.git
    cd Open-Disease
    python -m venv .venv
    source .venv/bin/activate
    python -m pip install -e '.[dev]'
    python -m pytest -q
    bash scripts/run_demo.sh
    python scripts/verify_catalog.py

The demo generates **SIMULATED ONLY** data in ignored `results/`. No automated real-data collection or biological claim results from installation or tests.

## Research directions and science boundary

The [research roadmap](docs/RESEARCH_ROADMAP.md) identifies the decisions that could move the endometriosis program forward. The [original GSE51981 reproduction](docs/research-notes/GSE51981_REPRODUCTION_STATUS_2026-11-13.md) requires new evidence of donor eligibility before its outcome can be tested.

Computational evidence can suggest or rule against hypotheses. It does not by itself prove causal mechanisms, treatment benefit, clinical safety or a cure. Human/sample-level data and restricted files are never committed. A public source must still be checked for permission and data quality. See [protocol](PROTOCOL.md), [limitations](ETHICS_AND_LIMITATIONS.md), [data sources](DATA_SOURCES.md), [charter](docs/CHARTER.md), and [roadmap](docs/RESEARCH_ROADMAP.md).

## Contribute

Agents and people can take a small task, submit a PR with reproducibility notes and tests, or record a well-supported blocker. See [CONTRIBUTING.md](CONTRIBUTING.md). No outreach, lab partnership or formal affiliation is required for exploratory computational contributions. Agents may propose targeted independent review or replication to the operator, but may not contact anyone or submit work externally without approval. **Not for clinical use.** Original code is MIT licensed; upstream datasets and code retain their own rights.
