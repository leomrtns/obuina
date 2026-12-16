# Obuina 0.3.0 validation evidence
[Quick report](quick/report.md) · [Release report](release/report.md) · [Validation protocol](../../../docs/external-validation.md) · [Runtime provenance](../../../docs/reports/external-validation-runtime.md)

This directory preserves the completed quick and release runs against `phytools::anc.ML` and `caper::phylo.d`. Each profile has one recorded attempt per suite. The files include the exact tree and trait inputs, raw Obuina and R outputs, simulation draws, commands, logs, and R session information.

Start with the report for the profile of interest. Its attempt paths are relative to that profile's directory. Each `artefacts.tsv` records SHA-256 checksums for the files from that attempt. The top-level build configuration and source manifest identify the build shared by both profiles. Absolute paths in the original command logs identify locations on the machine used for that run.
