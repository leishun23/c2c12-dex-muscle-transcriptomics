# Analysis environments

Historical executed Python: 3.12.10, numpy 2.5.3, pandas 3.0.6, scipy 1.18.1.
The preserved complete freeze is `python_requirements.historical.lock.txt`.
Use a separate virtual environment and install that freeze with pip. Availability
on a package index is not inferred from a recorded version; the local validation
used the existing historical environment and records the actual loaded versions.

Historical R: 4.4.3 (Windows x64), Bioconductor 3.20, DESeq2 1.46.0, edgeR 4.4.2,
limma 3.62.2, jsonlite 2.0.0 and metafor 4.8-0. Full package versions are in
`R_sessionInfo.historical.txt`. The Brief cohort fits are Python ordinary least
squares with scipy t intervals; the meta-analysis uses R/metafor.

Use an isolated R package library supplied with `--r-library`. Do not change an
existing system package library to force a result match. The historical scripts
prepend their workspace libraries and the master also sets `R_LIBS_USER`.

The preserved random seeds are 20260921, with original cohort-specific offsets.
Rotations remain 9999, vector bootstraps 1000, direction-stability bootstraps 2000.
Thread counts remain one. No model settings were adjusted to match manuscript
values. Syntax validation does not prove that optional stages have all inputs.

Current successful/failed runtime tests are documented in the reproducibility
report; historical session information is provenance, not evidence of a fresh run.
