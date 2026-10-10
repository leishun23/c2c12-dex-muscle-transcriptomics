# DEX-induced C2C12 transcriptomic signature and human muscle impairment

Research code prepared for a **Genes (MDPI) Brief Report**. The private experiment
used mature differentiated mouse C2C12 myotubes, control and 75 micromolar
dexamethasone for 24 hours, with three independent cultures per group. The BCA
group is excluded from this six-sample comparison. Control vehicle composition
and batch details are not inferred from sample names.

The authors supplied GEO accession **GSE350219**. This archive records that
accession but does not assert that its public release has been independently
verified. Human sources are GSE111017 (HSS, JSS, SSS), GSE167186 (PEREZ), and
GSE14901 (24 participants, paired baseline/14-day leg immobilization measurements).

The frozen mouse-to-human signature has 200 genes. Its human association is a
within-cohort standardized, age-adjusted score, not a deployable diagnostic model.
HSS/JSS/SSS constitute the exploratory three-cohort meta-analysis; PEREZ remains
a separate phenotype. The historical plan designated human-to-DEX module transfer
as primary and DEX-to-human transfer as secondary. That historical status is
retained even when the manuscript emphasizes the DEX signature.

## Contents

- `scripts/`: preserved scientific code, portable master entry and archive checks.
- `scripts/v3/`: private/public/external preprocessing, fitting and integration.
- `scripts/historical/`: historical vendor-matrix extraction/DESeq2 code; this is
  **not** the final V3 private fitting entry.
- `config/frozen/`: exact frozen signature, modules and historical locks.
- `environment/`: historical versions and instructions for matching environments.
- `supplementary/`: reviewed summary-level S1-S7 components, full table manifest
  and disclosure of two local-only participant-level components.
- `provenance/`: source labels, hashes, portability changes and verification.
- `reproducibility_report.md`: actual verification scope, differences and blockers.
- `publication_statements.md`: accurate current availability wording.

No raw sequencing data, private count/expression matrices, individual human
phenotype/score records, authentication credentials or reviewer access credentials
are included. Input access conditions remain separate from the MIT code license.

## Reproduce the reported cohort and meta-analysis estimates

Install Python/R with the versions described in `environment/README.md`. An
authorized extracted historical V3 workspace or review package is needed; the
code repository alone intentionally does not carry private matrices or individual
human records. See `inputs.md` for required files and upstream sources. The small
historical review package is sufficient for score-level reconstruction, but it
omits count/MAS5 matrices needed for earlier expression fitting.

```text
python scripts/validate_archive.py
python scripts/prepare_local_run.py --input /path/to/authorized/V3_inputs --work /path/to/new/run
python scripts/run_pipeline.py --work /path/to/new/run --stage brief --rscript Rscript --r-library /path/to/matching/R/library
```

Windows users can supply quoted Windows paths on the command line. Keep the run
directory outside both the code repository and the source data directory. The
preparation command refuses existing output directories and checks six historical
input SHA256 hashes. It never overwrites the input tree.

The brief stage runs baseline checks first, then the strict-reference sensitivity,
then REML with safeguarded Hartung-Knapp (`metafor`, `test="adhoc"`), alternative
meta fits and leave-one-cohort-out fits. Baseline t confidence intervals and BH
across four cohorts are preserved; strict-reference BH has a separate two-test
family. Strict reference keeps all original cases and only explicitly normal
reference participants, without restandardizing their retained scores.

## Earlier stages and supplementary reconstruction

On a complete isolated V3 input tree, the historical fitting order is private
DESeq2 and sensitivity fits, public edgeR/TMM/voom/limma, private modules, external
paired limma, integration, vector uncertainty, then Brief supplements. Frozen
annotation and locks must be reused for reproduction; downloading today's GO or
Ensembl annotations creates a different analysis and is not the v1.0.0 workflow.

```text
python scripts/run_pipeline.py --work /path/to/run --stage private --rscript Rscript --r-library /path/to/R/library
python scripts/run_pipeline.py --work /path/to/run --stage public --rscript Rscript --r-library /path/to/R/library
python scripts/run_pipeline.py --work /path/to/run --stage external --rscript Rscript --r-library /path/to/R/library
python scripts/run_pipeline.py --work /path/to/run --stage integration
python scripts/run_pipeline.py --work /path/to/run --stage vector
python scripts/run_pipeline.py --work /path/to/run --stage brief --rscript Rscript --r-library /path/to/R/library
python scripts/run_pipeline.py --work /path/to/run --stage bootstrap --audit-input /path/to/exact/historical/review_package
python scripts/run_pipeline.py --work /path/to/run --stage tables
```

The preserved independent bootstrap audit uses 2,000 resamples and seed 20260921.
Its muscle-contraction sign-flip percentage is a conditional stability diagnostic,
not a P value. The 1,000-resample vector script is a separate diagnostic.
The table builder reconstructs the complete original S1-S7 tables locally; the
upload selection omits individual-level S2b/S2c. Do not upload its complete ZIP
without a separate content review.

Complete supplementary reconstruction additionally needs the original Brief
support results, historical `reference_audit`, vendor metadata recheck and source
audit. Supply `--brief-support /path/to/BRIEF_RUN` and
`--diagnostic-input /path/to/reference_audit` when preparing the run, then run
`--stage verify` before `--stage tables`. To regenerate vendor QC tables, set
`C2C12_VENDOR_REPORT` to the authorized supplier report folder and run
`--stage vendor`. The private expression stage also needs
`--legacy-compact /path/to/onlyDEX` at preparation for its final comparison to the
historical six-sample output; that comparison cannot influence the fitted model.
These source paths stay only in the local run, outside Git.

Historical report-formatting code contains fixed statements about its original
source audit. Such text is historical context, not proof that raw sequencing or
culture records have been rechecked during a later run. Actual run evidence is
the master-generated exit-code/log record and the result comparison report.

## Version and publication state

The code uses the MIT License. The verified repository is Private at
https://github.com/leishun23/c2c12-dex-muscle-transcriptomics. Git tag `v1.0.0` targets the approved scientific commit
`c31a4493c468c5f6487786a2d97fe4a282ffcbb5` (102 files, 952,495 uncompressed bytes). Every remote file was downloaded
and verified against the approved SHA256 manifest. The main branch additionally
contains later publication-status metadata; the scientific tag is unchanged.

Anonymous reviewers cannot directly access the private repository. The separately
prepared reviewer code ZIP supplies the tagged code plus current submission
metadata, without raw sequencing, private matrices or individual-level S2b/S2c.
GitHub contains 27 summary table components, while the full journal table set
contains 29 components. See `publication_statements.md` for submission wording.
No GitHub Release, public repository or archival DOI is claimed.

`supplementary/Supplementary_Methods_EN.md` is the unchanged historical source.
Author-confirmed independent biological replicates (three cultures per group),
GSE350219 and current archival status supersede its old metadata wording via
`supplementary/metadata_updates.md`. The revised submission Supplementary Methods
is distributed separately with the reviewer ZIP. All frozen results remain intact.
