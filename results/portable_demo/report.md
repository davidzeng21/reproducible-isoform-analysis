# Portable isoform-analysis concept report

## What ran

A deterministic Python-standard-library demonstration generated transcript
counts, length-normalised TPM-like abundance, PCA coordinates, mean transcript
proportions, and leave-one-cohort-out fold definitions.

## Expected positive control

GENE1 has approximately stable gene-level abundance but a designed transcript
proportion switch. Estimated changes are GENE1_T1: -0.500, GENE1_T2: +0.500. GENE2 instead has higher
gene-level abundance with approximately stable transcript proportions. This
distinguishes a DTU-like pattern from a DGE-like pattern.

PC1 and PC2 explain 82.0% and 17.8% of
the variance in the log2(TPM + 1) toy matrix.

## What this does not establish

- No reads were pseudoaligned by this script.
- No inferential DTU model or p-value was calculated.
- No annotation uncertainty, inferential replicate uncertainty, or batch
  correction was modelled.
- The tiny balanced design is educational and cannot justify biological or
  therapeutic claims.

Use the Snakemake and R tracks for actual FastQC, Salmon, tximport, DRIMSeq, and
stageR evidence.
