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

## Reproduce the updated ICCP Figure 3

From the repository root, run:

```powershell
& 'C:\Program Files\R\R-4.2.2\bin\Rscript.exe' Analysis/scripts/reproduce_figure_3.R
```

In RStudio, run the complete file rather than executing it line-by-line:

```r
source("Analysis/scripts/reproduce_figure_3.R")
```

If the repository is not the RStudio project and you need to run selected
lines, configure its analysis directory once in the session:

```r
Sys.setenv(
  PORPHYRIA_ANALYSIS_DIR =
    "C:/Users/mmaca/Code/git/Porphyria-genetics/Analysis"
)
```

The script recreates the seven-panel predictor analysis from Figure 3 of the
ICCP 2024 poster. Panels B-F include HMBS, PPOX, CPOX, UROD, and FECH. Panels A
and G remain HMBS-only because the experimental functional reference field is
an HMBS activity assay. Figures are written to `outputs/figures/`, and the AUC,
median, and consensus-model audit tables are written to `outputs/tables/`.
