# Repository working rules

## Evidence

- Never convert a planned, drafted, or dry-run step into a claim that the tool
  was executed successfully.
- Keep portable synthetic outputs separate from real Salmon/DRIMSeq outputs.
- Record the exact command, date, environment, and inspected outputs when a
  status checkbox changes.

## Data

- Commit only synthetic or explicitly public small teaching data.
- Never commit controlled-access, patient-level, raw cohort, credential, or
  token data.
- Put local real-data paths in an ignored configuration file.

## Analysis

- Preserve biological replication and patient/cohort grouping.
- Perform feature selection and preprocessing inside training folds.
- Use a linear or elastic-net baseline before an MLP.
- Report effect sizes and uncertainty, not only p-values.
- Treat cross-cohort validation as the primary generalisation test.

## Changes

- Keep scripts deterministic and runnable from the repository root.
- Add or update tests for executable logic.
- Update `PROJECT_STATUS.md` only when supported by inspected evidence.
- Do not commit or push without explicit user instruction.
