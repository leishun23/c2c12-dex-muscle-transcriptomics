# Reproducibility report

Audit date: 11 October 2026 (Hong Kong time). Historical statistical results and
the author's Genes manuscript were checked against real isolated executions.
Original experimental data, source scripts, result trees and installed analysis
environments were kept unchanged. Full local command logs and input receipts are
kept outside the upload repository.

## Historical source selection

The source workspaces are labelled `V3_RUN`, `BRIEF`, `BRIEF_RUN` and `onlyDEX`.
Execution records identify the actual workspace entry scripts. Identical
`executed_source` copies confirm their contents but are not run in their stored
subdirectory because their original root inference would be wrong. Matching
historical copies in AJP/source-material archives provide additional provenance.
The frozen 200-gene signature hash is
`c6e6ad7aaa7d640ad24c3ab85be3645745bb64a5f085997781875bb6711378fa`.

The Genes manuscript hash is
`916024716d79d64c2b77528d3f5f6186cdaa481d9bc19e628a5842c337b6e23b`.
Its 100 numerical/structural/reference checks passed. The 29 scientific supplement
components have matching structure/row counts/source values; four historical ZIP
copies pass CRC/hash checks. See the provenance manifests for exact files.

## Actual reruns

| Stage | Execution and comparison | Result |
|---|---|---|
| Brief baseline/full/meta | Four cohort OLS fits, strict HSS/JSS, REML/safeguarded HK; 78 structure/numeric checks | PASS, maximum difference 0 |
| Archived-expression integration and independent audit | Integration and 2,000-resample diagnostic, 666/666 audit checks | PASS; M02 901/2000 sign flips |
| Private estimated-count refit | DESeq2, fractional edgeR legacy QL, alternate filter and all six LOSO fits; private module rotations 9999 | Exit 0 |
| Four public cohort count refits | edgeR TMM, voom/limma and original 9999 rotations in each cohort | Exit 0 |
| GSE14901 MAS5 refit | 24 subjects/48 observations, paired subject-fixed-effects limma and original 9999 rotations | Exit 0 |
| Expression output comparison | Private/public/external: 97 tables, 1510 column/structure checks | PASS, maximum difference 0 |
| Integration from freshly fitted results | 17 tables, 353 checks | PASS, maximum difference 0 |
| Vector uncertainty and human module meta | Four 1000-resample vectors, all 20 private allocations, archived meta | Exit 0; 4 tables/43 checks, difference 0 |
| Original/source/input integrity after rerun | 571 SHA256 checks including immutable ZIP payload copies | PASS |

The counts/MAS5-to-final chain covers 118 statistical tables and 1906 comparisons,
all identical numerically. The separate archived-expression audit differed by at
most 4.996e-16 in floating-point calculations, within the declared comparison
tolerance. These are computational checks, not additional biological replicates.

The historical review ZIP omits count/MAS5 fitting inputs. The local reproduction
added 12 required real inputs (27,000,102 bytes) from the original V3 workspace
and the legacy comparison result. These inputs remain outside Git. The packaged
portable master and table builder have a separate execution report in provenance;
their status is not inferred from the original-script rerun.

The packaged master actually completed Brief, integration, verification, tables
and figures on its first attempts (all exit 0). It reproduced 29/29 scientific
supplement components byte-for-byte, baseline 32/32 and verification 149/149
checks passed, nine raster figures were pixel-identical and ten figure source
tables agreed. Optional packaged R entries passed syntax/package/input checks;
their complete statistical fits were verified separately through the unchanged
historical R code above. The packaged independent bootstrap script is byte-identical
to its rerun original. See `provenance/portable_validation.json`.

## Key numerical results

| Analysis | beta | 95% CI | P | BH FDR |
|---|---:|---|---:|---:|
| HSS | 0.915210 | -0.122141, 1.952562 | 0.082030 | 0.164061 (4 tests) |
| JSS | 0.476723 | -0.296685, 1.250131 | 0.219328 | 0.292437 (4 tests) |
| SSS | 0.262801 | -0.414219, 0.939822 | 0.436287 | 0.436287 (4 tests) |
| PEREZ | 0.556674 | -0.004269, 1.117616 | 0.051702 | 0.164061 (4 tests) |
| HSS strict reference | 0.925345 | -0.185519, 2.036209 | 0.099138 | 0.099138 (2 tests) |
| JSS strict reference | 0.825682 | -0.103888, 1.755251 | 0.078721 | 0.099138 (2 tests) |
| Three-cohort REML/safeguarded HK | 0.464174 | -0.506084, 1.434431 | 0.175783 | Not a BH4 cohort test |
| Human-module 14-day disuse | -0.901159 | -1.412954, -0.389364 | 0.001361 | Unadjusted descriptive composite |

The focal meta uses HSS/JSS/SSS, `test="adhoc"`, k=3, t df=2, tau-squared=0.
Ordinary HK (`knha`) and equal-effect/z results are sensitivities; their P values
must not replace the focal P=0.176. PEREZ is a separate impairment phenotype.
Strict reference preserves all original cases and scores without restandardizing.
The GSE14901 biological n is 24 pairs, not 48 independent subjects, with residual
df=23. M02 45.05% is a bootstrap sign-flip fraction, not a P value/FDR.
The original global module-test families remain BH54; TUG sensitivity is BH10.

## Environment and unsuccessful checks

Actual rerun versions: Python 3.12.10, numpy 2.5.3, pandas 3.0.6, scipy 1.18.1;
R 4.4.3, DESeq2 1.46.0, edgeR 4.4.2, limma 3.62.2, metafor 4.8-0. Existing
historical environments were used read-only. No dependency version was changed
to match a reported result.

The first packaging attempt stopped on an incorrect path-adapter marker, before
any model execution. The marker was corrected after reading the original source.
An initial archive scanner falsely classified `https:` URLs as Windows paths;
its drive-path boundary was corrected and the scan rerun. These preparation
failures are not represented as successful analyses. Genes-specific instructions
and the GSE350219 public page could not be retrieved during the policy preflight;
no public-availability claim is inferred from that failure.

## Remaining limits and author actions

1. No FASTQ alignment/quantification or raw CEL processing was rerun. Estimated
   gene counts lack recovered sample-specific effective lengths; the historical
   branch-C limitations remain.
2. Individual human phenotype/score components S2b/S2c are local-only under the
   selected GitHub disclosure scope. The full local journal supplement is preserved.
3. The Genes Table 1 note still asks for independent-culture confirmation although
   Methods and the author confirmation specify independent cultures. Synchronize
   that wording and the historical Supplementary Methods confirmation fields.
4. Historical S7l deposition wording predates GSE350219; the accession update is
   recorded separately without altering frozen numerical results.
5. Code upload requires approval of the concrete file list. The repository remains
   private. The intended v1.0.0 tag, public Release and DOI are not yet created.
6. Manuscript code/supplement online-location placeholders must be replaced with
   verified actual identifiers after upload/access is finalized.
