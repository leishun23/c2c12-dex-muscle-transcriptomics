# Input contract and provenance

The six inputs checked before the Brief rerun are:

| Relative path within authorized V3 inputs | Use |
|---|---|
| config/DEX_SIGNATURE_200.csv | Exact frozen 200-gene signature |
| config/PUBLIC_ANALYSIS_LOCK.json | Historical prespecified public analysis settings |
| results/integration/D_to_H_program_sample_scores.csv | 171 public-derived participant scores and age/group/strict-reference flags |
| results/integration/D_to_H_program_effects.csv | Archived baseline verification, not hard-coded fitting results |
| results/integration/H_to_D_program_effects.csv | Historical module-transfer result |
| results/integration/human_discovery_module_weights.csv | Frozen HSS/JSS direction weights |

Their exact expected hashes are in `config/historical_addendum_fingerprint.json`.
Source matrices and individual records are kept outside Git. The baseline output
is calculated from individual scores; archived effects are used only to check it.

For input-level V3 reproduction, additionally supply: the authorized six-sample
fractional gene-count CSV; prepared counts and manifests for the four human
cohorts; frozen mouse/human orthologues and human symbol mapping; exact frozen GO
modules; GSE14901 MAS5 signal matrix and paired manifest. Consult preserved scripts
for exact relative filenames. Public data can be obtained from the GEO accession
pages; original QC exclusions and duplicate-symbol selection must be retained.

The original source archive contains the legacy six-sample estimated gene counts.
Sample-specific transcript effective lengths/Salmon quantification files were not
present in that analysis archive. Its DESeq2 rounded-count branch and fractional
edgeR sensitivity therefore retain their historical limitations. This code archive
does not invent a tximport reconstruction or perform a new FASTQ alignment.

`annotation_build.py`, `annotation_resolve_ids.py`, `public_prepare_inputs.py`,
`annotation_external_prepare.py` and `freeze_public_plan.py` document historical
input preparation. Regenerating a lock against new annotations is a new analysis,
not exact historical reproduction. The optional public cache path is supplied
with `C2C12_PUBLIC_CACHE`; no personal filesystem path is embedded in tracked code.

The independent `audit_rebuild.py` additionally requires the exact extracted
historical review package and `REVIEW_PACKAGE_MANIFEST.json`. A package manifest
is needed for its archive integrity checks, separate from numerical reconstruction.
