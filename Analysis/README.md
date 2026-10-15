# PorphyriaDB research analysis

This directory is separate from the Shiny application and its public database.
Nothing here is required to run or deploy the app.

## Structure

- `legacy/` contains the recovered historical scripts, unchanged from their
  last committed versions. They are retained as source material and are not
  expected to run end-to-end in the reorganized repository.
- `data/source/` contains local research inputs. CSV files in this directory
  are ignored by Git until their suitability for publication is reviewed.
- `scripts/` is reserved for cleaned, reproducible analyses using relative
  paths and explicit inputs and outputs.
- `outputs/figures/` and `outputs/tables/` contain regenerable results and are
  ignored by Git by default.

## Local historical input

The recovered analysis currently uses:

```text
data/source/Scores_ANNOVAR_2025_MASTER_WvL_functional_UROD_FECH.csv
```

This is a local copy recovered from Git commit `afb96fd`. It contains 1,159
variant-level records and includes experimental HMBS activity annotations used
as the reference outcome in historical predictor-validation analyses.

## Intended reconstruction

The first reproducible workflows should be:

1. HMBS predictor validation, ROC curves, AUC estimates, and cut-off analysis.
2. Multi-gene predictor distributions for HMBS, PPOX, CPOX, UROD, and FECH.

New scripts should not call `setwd()`, depend on objects from an interactive R
session, or overwrite the Shiny application's generated database.
