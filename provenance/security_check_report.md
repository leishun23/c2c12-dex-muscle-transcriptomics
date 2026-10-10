# Proposed-upload security review

The proposed archive contains selected source code, frozen small parameters,
environment records, summary supplementary tables and verification reports.
Source inputs and full execution logs stay outside this repository. The independent
final machine-readable scan records the actual reviewed file count and hashes.

The review reads all text and CSV contents, screens known token/key formats and
credential-like URL parameters, checks personal absolute filesystem paths, direct
patient identifiers, row-level human records and unexpected binaries/large files.
Schema words in analysis code are distinguished from actual participant data.
Six C2C12 culture labels and their QC values are not human participant records.

S2b/S2c individual-level public-derived records are absent and explicitly ignored.
No FASTQ, BAM, SAM, CRAM, private expression/count matrix, reviewer credential,
password, GitHub access token or private key is selected. The Git repository was
newly initialized; there is no previous commit history to hide excluded files.
The origin URL contains no embedded credential. Input copying and CLI login logs
are not part of the tracked archive.

Public human sample identifiers in numerical-comparison column labels are replaced
with hashed diagnostic labels in the upload copies. The pass/fail values, row
counts and numerical differences are unchanged. Full original comparison labels
remain in the local audit archive.

Git/gh are available; official gh was checksum-verified before use. Authentication
was completed by the human through GitHub's official browser flow. The existing
remote is verified private and empty. Neither a public repository nor an uploaded
code commit/Release/DOI is claimed at this preparation stage.

Run `python scripts/validate_archive.py` before commit. Compare the pending Git
file list against `upload_manifest.csv`; add only reviewed files. The scan is a
bounded content review, not a guarantee against every possible unknown secret
format. Upload still requires the user's explicit file-list/scope confirmation.
