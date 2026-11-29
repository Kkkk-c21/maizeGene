# Runtime Data Requirements

Large datasets, embedding weights and frozen prediction
artifacts are maintained outside Git.

The legacy prediction API requires the complete model
and data directory configured through:

MAIZEGENE_FROZEN_PROJECT

The repository alone does not include all runtime data.

Validation:
- 26 tests passed
- 10 subtests passed
- 0 failures
- 0 skipped tests

Validation was performed with the complete local data directory.
