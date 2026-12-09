# Matrisome reconciliation: primary-source and feasibility preflight

Task: matrisome-audit-reconciliation

**2026-12-09 | source audit / preflight only, not reviewed or analysis-approved.** No additional CEL cells, sample crosswalks, training tables or patient-level data were acquired or evaluated in this session. The existing published aggregate outputs and public source descriptions were inspected. Do not change the task to done, claim additional verified scans, or draft a standalone manuscript from this note. The next analysis is conditional on access, rights, a frozen protocol, independent design review and a viable budget.

## 1. What already exists and what would be new?

| Evidence | Already established or reported | What remains |
| --- | --- | --- |
| Cook, Wiggin and Fogg, [Reprod Sci 2024;31:413–429](https://doi.org/10.1007/s43032-023-01359-w), online 2023-10-03, [full text, Figure 4B](https://pmc.ncbi.nlm.nih.gov/articles/PMC10827821/) | All-matrisome elastic-net test performance was reported as 100% for 37 nominal test arrays; the stated training count was 179. | Independent sampling and outcome-blind evaluation do not follow from the reported result. |
| [Open-Disease November 15 report](../research-notes/MATRISOME_HOLDOUT_AUDIT_2026-11-15.md), [overlap](../../evidence/matrisome-holdout-2026-11-15/overlap.json), [cell identity](../../evidence/matrisome-holdout-2026-11-15/cell-identity.json), [preprocessing](../../evidence/matrisome-holdout-2026-11-15/preprocessing.json) | The report records 34 of 37 test scans with a header/100-cell match, 41 matching pairs. It traces all 37 outcomes into the released joint correction. These are existing project results, not rerun here. | Compare complete measurement grids and exact decompressed bytes on the same actual split. Historical execution and donor independence are not established. |
| Krikun and Alkhateeb, [medRxiv v1](https://www.medrxiv.org/content/10.64898/2026.11.15.26368137v1), posted 2026-11-17, [DOI](https://doi.org/10.64898/2026.11.15.26368137), abstract only | The preprint reports 26 of 37 byte-identical decompressed CEL files. It also reports changing the supplied test diagnoses in ComBat, with a corresponding score shift in all 37 interventions. These reconstructions are not external clinical performance estimates. | Full methods, supplement tables, matched membership, exact fitting inclusion, code availability and version history could not be verified in this preflight. Do not infer which 26, claim that the studies are independent biological replications, or claim publication priority. |
| Cui et al., [PeerJ 2020, Table 1 and Data mining](https://doi.org/10.7717/peerj.10171), [text](https://pmc.ncbi.nlm.nih.gov/articles/PMC7727381/) | An earlier integrated expression analysis reduced GSE4888 from 27 to 12 arrays when removing duplicates while retaining 37 GSE6364 arrays. The issue of overlapping sources is not new. | Establish whether full-grid cross-format comparison adds genuinely different evidence about the actual classifier split, not merely another reminder to deduplicate. |
| Devesa-Peiro et al., [Mol Hum Reprod 2021](https://doi.org/10.1093/molehr/gaab011), Results/Discussion, [text](https://pmc.ncbi.nlm.nih.gov/articles/PMC8063681/) | Menstrual-stage effects on endometrial biomarker discovery were systematically studied; the authors withheld GSE51981 findings from their novel-biomarker report because of an unexplained grouping effect. | Neither menstrual-phase confounding nor concern about this cohort is a standalone novelty claim. |
| [doppelgangR](https://doi.org/10.18129/B9.bioc.doppelgangR), package description | Existing duplicate-detection methods compare genomic and metadata signals. | Compare the scope, evidence unit and error modes of complete raw-grid identity with expression-similarity approaches; no claim of superiority without a benchmark. |

The preprint already provides a stronger intervention-based demonstration of outcome-informed preprocessing than Open-Disease's static source trace. Do **not** spend another task reproducing a headline accuracy result or claiming that only Open-Disease found this issue. The defensible candidate delta is specifically cross-format full-measurement identity missed by exact decompressed-file comparison, if independently verified and not already covered in the full preprint or prior work. A numerical increment alone will not change the central conclusion that the published test cannot establish independent performance.

The two 2026 reviews ([Zhang et al.](https://doi.org/10.3389/fendo.2025.1735567), including [correction](https://doi.org/10.3389/fendo.2026.1799754); [Guo et al.](https://doi.org/10.3389/fmed.2026.1907483)) already synthesize diagnostic models; their search cutoffs predate the November preprint. A targeted text search for Cook on their accessible article pages returned no match. This does **not** prove exclusion or that their pooled estimates contain this classifier; the full inclusion/supplement tables and model-level data have not been reconciled. No claim of biased pooled performance is made. A broader study would need a distinct protocol and a specific validated gap.

## 2. Candidate sets: why the counts do not identify the extra measurements

The existing project report's source-combination counts are 19 GSE51981-only, 8 GSE4888-only, 7 both and 3 neither. Thus 26 test rows have a GSE51981 candidate match, 15 have a GSE4888 candidate match, and 34 have either. The fact that 26 equals the preprint's reported count is not proof of equal membership. The prior project's [proliferative source audit](../../evidence/external-bulk-2026-11-14/us-source.json) found no identical *compressed 2,048-byte prefixes* in that subset; this is not a test of decompressed complete-file identity. Compression bytes can differ even when the underlying bytes do not.

If, and only if, the two reports' 37 test rows are the same universe, let P be the 34 prior project candidates and E be the 26 preprint exact matches. Set arithmetic alone gives:

| Quantity | Conditional lower | Conditional upper |
| --- | ---: | ---: |
| P intersect E | 23 | 26 |
| P but not E | 8 | 11 |
| E but not P | 0 | 3 |
| Neither | 0 | 3 |

These are compatibility bounds, not observed matches or statistical intervals. A common denominator does not establish a common universe; no individual membership from the preprint was available. On a verified identical partition, exact decompressed bytes and a valid deterministic canonicalization imply equal canonical means, so a genuine exact match should also be a valid prefix candidate. That is a testable internal consistency requirement, not a reason to assume the reports' sets are nested.

## 3. Practical acquisition limit (metadata only)

All four GEO series use GPL570. Their current accession pages list these *rounded* sizes and public array counts; no raw archive was downloaded in this preflight. The included counts are from the existing pinned project audit, not newly reconstructed.

| Series | Archive records | Nominal included rows | GEO-listed raw TAR size | Existing candidate training rows |
| --- | ---: | ---: | ---: | ---: |
| [GSE4888](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE4888) | 27 | 15 train | 223.8 Mb | 15 |
| [GSE51981](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE51981) | 148 | 144 train | 711.8 Mb | 26 |
| [GSE29981](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE29981) | 20 | 20 train | 81.1 Mb | 0 |
| [GSE6364](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE6364) | 37 | 37 test | 182.1 Mb | — |
| Total | 232 | 216 | 1,198.8 Mb | 41 |

Downloading all four complete archives exceeds the task's 1,000 MB cap before any supporting sources. A more efficient design uses pinned official sample supplementary links and a two-stage filter. If the prior candidate counts reproduce, all 37 tests plus the 41 distinct candidate training rows (78 complete files) are a conservative targeted starting set. Using the archive average per member only as an order-of-magnitude guide gives about 431.5 in the same displayed units (182.1 + 223.8 × 15/27 + 711.8 × 26/148). This is **not a size guarantee**, not exact bytes, and not a bound on retries, metadata, or additional validation fixtures. Count actual cumulative transferred bytes; stop before the 1,000,000,000-byte conservative cap. Do not bulk-fetch to save effort or raise the budget without approval.

[GEO's usage disclaimer](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html) imposes no NCBI-specific use restriction but warns of possible third-party rights. Reconfirm source-specific terms and approved environment before acquisition; keep all full CEL files, sample crosswalks, hashes of individual arrays and logs containing sample-level information in ignored local storage. Do not upload human-data inputs to hosted AI or CI. Publish only permitted aggregate counts/receipts and code. No contact with source authors, external submission or new spend was authorized or performed here.

## 4. Feasibility and proposed decision

The existing [prefix parser](../../scripts/verify_matrisome_cell_identity.py) covers text, XDA and Calvin inputs but reads only 100 cells. Its hashes cannot establish whole-grid identity. It also assumes physical order for binary arrays; the full-grid plan must check actual coordinates and dimensions. The established [Bioconductor affxparser](https://doi.org/10.18129/B9.bioc.affxparser) Fusion SDK wrapper supports complete CEL intensity and coordinate reads and ancillary masks/outliers. Prefer it as a separate parser instead of building an entire new decoder from scratch. Its exact version, availability, coordinate semantics and cross-format behavior still require synthetic/format-fixture verification in the approved local environment.

**Current decision: no-go on advancing a novelty claim; conditional go for design review and bounded verification.** The smallest plausible meaningful result is a confirmed complete-grid match on the identical actual split that is missed by decompressed-file comparison, with exact reasons for the format difference and a verified consequential use case not covered by prior work. If comparable methods and accessible full preprint materials already establish the same evidence, retire the standalone paper. If raw access, comparison membership or source rights cannot be resolved within budget, state the unassessable subset and recommend a narrower conclusion or pivot. Do not turn this into open-ended classifier development.

A [draft protocol](../research-plans/MATRISOME_RECONCILIATION_DRAFT_2026-12-09.md) specifies the minimum verification, set definitions, controls and stop rule. It is not approved; obtain a genuinely separate design review before evaluating additional raw cells. The queue should still show preflight only.

## 5. Source retrieval and limits

Checked 2026-12-09: Cook's journal article/Figure 4B (accessible text), Krikun and Alkhateeb v1 abstract and posting date (indexed primary-source text; direct full-text, supplementary-material and PDF requests unsuccessful), Cui's methods/Table 1, Devesa-Peiro's methods/discussion, the two review articles' indexed text and targeted full-page term search, GEO series-level counts and rounded sizes, GEO disclaimer and affxparser/doppelgangR package descriptions. Search strings included the exact preprint DOI/title with “supplementary”, “GSE6364”, “full text”, and “code”; “GSE4888 GSE6364 duplicate 15”; “Guidelines for biomarker discovery in endometrium duplicated arrays”; exact review DOI/PMID and Cook/Huang terms; and CEL format/parser queries. This was a bounded preflight search, not a systematic review or a complete record of all literature. The project outputs and scripts were read at [workflow branch commit](https://github.com/dovvnloading/Open-Disease/tree/24ef0fee4e5cbc89aa2613689bfdbffddb82b35c); no independent biological experiment, source-file checksum, raw-data rerun or peer review is represented. Dates refer to reports as posted, not adjudicated priority.

## 6. Executed synthetic feasibility check and stop decision

2026-12-09 continuation: direct requests to the full-text, supplementary-material and preprint API routes again failed. The execution sandbox also failed DNS resolution for those public sources. The versioned abstract remained accessible through indexed primary-source text; no new full methods or supplement was obtained. Do not repeatedly retry the same retrieval paths unless new access evidence appears.

A narrowly scoped, offline [pair comparator](../../scripts/compare_cel_grids.py) was implemented for complete legacy text-v3 and XDA-v4 mean-intensity grids. It compares decompressed file bytes directly, canonicalizes finite means to little-endian binary32 with signed zero normalized, checks complete unique text coordinates and expected dimensions and rejects unsupported/truncated XDA payloads. It does not identify the platform itself, verify masks/outliers or parse Calvin; caller must establish the same verified platform and an approved design. It emits no individual identifiers, hashes or intensities. It is not an archive census or proof of donor identity.

Actual run on synthetic, nonhuman files only (Python and pytest available in the execution sandbox):
    
    python -m pytest -q tests/test_compare_cel_grids.py

11 tests passed. Equivalent text and XDA representations had different decompressed bytes but identical complete represented means. A pair agreeing at the first 100 cells differed at a later cell. Different gzip encodings of identical decompressed bytes correctly matched, shuffled text rows were put in canonical coordinate order, signed zero was handled, and malformed/unsupported inputs failed closed. A separate local check using installed Biopython 1.86's CEL parser on valid synthetic rectangular text and XDA fixtures also agreed on all 110 known coordinate values in each representation. This is a software fixture cross-check, not independent verification of human arrays. The optional Biopython check is recorded as a test; its dependency is not required by the existing CI environment. affxparser/R was not installed in the sandbox and has not been tested here.

After a separate design approval and actual verified local file acquisition, the smallest next real comparison is:

    python scripts/compare_cel_grids.py data/private/LEFT.CEL.gz data/private/RIGHT.CEL.gz --cols 1164 --rows 1164

Use only a verified same-platform candidate from the actual split and keep pair-specific output local. Compare with an independently implemented complete parser on the actual files and respect the approved cumulative byte budget. This command alone is not the complete study and does not authorize fetching or analyzing files. No candidate was evaluated against new human-data outcomes in this session.

**Disposition at preflight: blocked, not done.** Full independent preprint materials, actual authorized local inputs/complete-parser feasibility and separate design approval are missing. Stop here; do not prepare a novelty manuscript, open more classifier-infrastructure tasks, repeat the same source search, or fabricate a review. Reopen only when the task's explicit conditions are met, or choose a different flagship by an operator decision. A genuine full-grid-only match would still require a demonstration of incremental scientific value beyond the preprint, not just a numerical difference.
