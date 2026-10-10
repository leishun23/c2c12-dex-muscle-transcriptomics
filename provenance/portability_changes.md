# Code selection and portability changes

Versions were chosen using execution commands, frozen input hashes and downstream
results, not modification times. `code_sources.json` maps every packaged script
to its source label and records original and repository SHA256. The complete
absolute-path map and original byte copies remain only in the local audit archive.

The requested historical `01_run_deseq2_control_vs_dex.R` in onlyDEX matches the
V3 input archive (SHA256 f5d43881b48bf08a580c12342c20ffc925e09f028b5330aa7c3167db5586659e).
Its extracted six-sample fractional matrix matches the frozen V3 input exactly
(SHA256 90279b8c21fe4d60077a4472fcefd0cf2fe3d49d73df22881792706462e336de).
The July 2026 SERCA script is a different historical version. The final private
statistical entry is `private_reanalysis.R`, not either historical 01 script.

The Brief fit/meta source matches the actual execution copies, AJP historical
copies and source-material archive. `build_supplementary_tables.py` likewise has
the same historical hash across four copies. The Genes manuscript was selected
by the author's exact filename and checked by content; its numerical results and
S1-S7 references match this frozen table set.

Changes to packaged code are limited to:

1. LF line endings for cross-platform text files.
2. Explicit isolated run roots (`C2C12_RUN_ROOT`, `C2C12_BRIEF_RUN_ROOT`) instead
   of deriving output roots from historical script placement.
3. Command-line/environment-supplied cache/vendor paths; no personal path literals.
4. Permitting Brief output outside the repository while preventing writes to a
   repository-containing root.
5. Runtime binding to packaged code hashes, with the original six source hashes
   and original historical plan fingerprints retained separately. This is a path
   compatibility binding, not a new analysis plan or preregistration.
6. Cross-platform extraction of supplier file basenames in the supplementary
   builder, preserving the Windows values.
7. Separating the exact age-distribution calculation from a historical report
   renderer that contained static execution narratives. The narratives are not
   run or passed off as new successful executions.
8. Omitting the unused historical preflight-source copy operation from supplement
   verification; its numerical checks remain unchanged.

No model formula, normalization method, gene or module selection, sample rule,
seed, bootstrap/rotation count, sign, weight, multiplicity family or fitted result
was changed. Adapter patches and full original logs are retained locally because
their removed lines contain personal paths. The portable entry is tested against
the same archived inputs and outputs.
