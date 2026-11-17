# data-raw

`extract_parameters.R` built everything under `inst/extdata/` and the test fixture from
the fitted model objects of the analysis. Those objects embed child-level study data, are
not public and are not in this repository, so the script cannot be run without access to
them. It is kept for transparency: see [`docs/provenance.md`](../docs/provenance.md).
