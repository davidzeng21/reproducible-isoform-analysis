---
status: accepted
---

# Split Python and bioinformatics environment ownership

uv owns the repository's Python development environment and universal lockfile,
while mamba owns the Snakemake driver, rule-specific bioinformatics software,
and R/Bioconductor environments. This keeps Python tests fast and portable
without forcing Bioconda and system-level bioinformatics packages into a Python
package manager that does not resolve them.

The trade-off is two environment workflows. Their boundary is explicit:
portable Python commands run through `uv run --locked`; Snakemake and
bioinformatics commands run through mamba-managed environments.
