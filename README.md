# xMSanalyzer2

xMSanalyzer2 is an R toolkit that improves untargeted LC-MS metabolomics feature tables. It takes the tables that [apLCMS](https://github.com/jamesjiadazhan/apLCMS2) produces at different parameter settings, removes unreliable samples and features using technical replicates, merges the settings into one table, and corrects batch effects.

It is a cleaned-up and faster version of **xMSanalyzer** by Karan Uppal (Emory University).

## How it works

`xMSwrapper.apLCMS()` runs the whole workflow:

| Stage | What happens | Output folder |
|---|---|---|
| 1 | Scores each feature by its variation (CV) within technical replicates, and each sample by the correlation between its replicates | `Stage1/` |
| 2 | Removes samples and features that fail the quality thresholds | `Stage2/` |
| 3a | Merges the filtered tables from the different parameter settings and removes redundant features | `Stage3a/` |
| 3b | Calibrates m/z, summarizes replicates, and writes the untargeted and targeted tables | `Stage3b/` |
| 4a | Draws quality-control plots before batch correction (total ion current, PCA, and others) | `Stage4a/` |
| 4b | Corrects batch effects with ComBat and repeats the checks (only with more than one batch) | `Stage4b/` |

## Installation

You need R 3.5 or later (tested with R 4.3.2 on macOS). In R, run:

```r
install.packages("remotes")
remotes::install_github("jamesjiadazhan/xMSanalyzer2")
```

This also installs `ggplot2`, the only package that xMSanalyzer2 needs.

## Getting started

```r
library(xMSanalyzer2)
```

Run the whole workflow with one function. Use full paths, because the function changes the working directory:

```r
result <- xMSwrapper.apLCMS(
    apLCMS.outloc = "/path/to/aplcms_tables",
    xMSanalyzer.outloc = "/path/to/output",
    sample_info_file = "/path/to/sample_info.txt",
    num_replicates = 3,
    numnodes = 4,
    max.mz.diff = 15,
    max.rt.diff = 150,
    merge.eval.pvalue = 0.05,
    feat.filt.thresh = 75,
    charge_type = "pos",
    data.norm.pipeline = "AC"
)
```

## Input files

**1. Feature tables** (`apLCMS.outloc`): a folder with one tab-delimited `.txt` table per apLCMS parameter setting. Keep other `.txt` files out of this folder. Each table has the columns `mz`, `time`, `mz.min` and `mz.max`, followed by one intensity column per raw file, with 0 for missing values.

**2. Sample information** (`sample_info_file`): a tab-delimited file with a header and one row per raw file, in the same order as the intensity columns. Replicates of a sample must be next to each other.

```
File.Name	Sample.ID	Batch
run_001	sampleA_1	1
run_002	sampleA_2	1
run_003	sampleA_3	1
```

**3. Target list** (`refMZ`, optional): a tab-delimited file with the m/z, the retention time (optional) and the name of known metabolites. They are used to calibrate m/z and to write the targeted tables. Without it, the built-in positive or negative mode list is used, depending on `charge_type`.

## Main settings

| Argument | Default | Meaning |
|---|---|---|
| `num_replicates` | 3 | Technical replicates per sample |
| `numnodes` | none, must be set | Number of parallel workers |
| `samp.filt.thresh` | 0.7 | Minimum correlation between the replicates of a sample |
| `feat.filt.thresh` | 50 | Maximum CV (%) within replicates |
| `max.mz.diff` | 10 | m/z tolerance (ppm) when merging settings |
| `max.rt.diff` | 300 | Retention time tolerance when merging settings |
| `mult.test.cor` | `TRUE` | Bonferroni correction when comparing the intensities of overlapping features |
| `summary.method` | `"median"` | How replicates are summarized (`"median"` or `"mean"`) |
| `data.norm.pipeline` | `"C"` | `"AC"`: summarize replicates, then ComBat. `"CA"`: ComBat, then summarize. `"C"`: ComBat only |
| `qc_label` | `NA` | Text that identifies QC samples in the sample information file |

All arguments are described in the help page: `?xMSwrapper.apLCMS`.

## Main results

| File | Content |
|---|---|
| `Stage3b/RAW_mzcalibrated_untargeted_featuretable.txt` | All features, before batch correction |
| `Stage3b/RAW_mzcalibrated_targeted_featuretable_*.txt` | Features that match the target list, before batch correction |
| `Stage4b/ComBat_mzcalibrated_untargeted_*featuretable.txt` | All features, after batch correction |
| `Stage4b/ComBat_mzcalibrated_targeted_featuretable_*.txt` | Features that match the target list, after batch correction |

The same tables are also returned in the `result` list.

## Using single steps

The steps can also be used on their own, for example:

| Function | Use |
|---|---|
| `evaluate.Features()` | CV of each feature within technical replicates |
| `evaluate.Samples()` | Correlation between the replicates of each sample |
| `merge.Results()` | Merge feature tables from two parameter settings |
| `find.Overlapping.mzs()`, `find.Unique.mzs()` | Match two feature tables by m/z and retention time |
| `getVenn()` | Overlap of two feature tables, with a Venn diagram |
| `getSumreplicates()` | Summarize technical replicates |
| `pca.eval()` | PCA plots to look for batch effects |

See `help(package = "xMSanalyzer2")` for the full list.

## How the code is organized

All code is in `R/`, one file per exported function. `xMSwrapper.apLCMS.r` runs the whole workflow; a guide to its stages is at the start of the function.

| Part | Files |
|---|---|
| Whole workflow | `xMSwrapper.apLCMS.r` |
| Feature quality | `evaluate.Features.r`, `getCVreplicates.r`, `countpeaks.r`, `check.mz.in.replicates.r` |
| Sample quality | `evaluate.Samples.r`, `tic.eval.r`, `pca.eval.r`, `runlmreg.r` |
| Matching and merging | `find.Overlapping.mzs.r`, `find.Unique.mzs.r`, `find.Unique.mzs.sameset.r`, `getVenn.r`, `merge.Results.r` |
| Target metabolites and m/z calibration | `eval.target.mz.r`, `eval.target.calibratedmz.r`, `get_calibrated_mz_data.r`, `get_mz_error.r`, `get_deltappm.r` |
| Replicate summaries | `data_summarize.r`, `getSumreplicates.r` |
| Batch correction | `combat.r`, `MetabComBat.r`, `design.mat.r` |
| Internal helpers | `utils_matching.r`, `utils_rows.r`, `utils_tables.r`, `plot_utils.r`, `qc_plots.r` |

## Performance compared with the original xMSanalyzer

Same functions, same data and same computer (Apple silicon Mac, R 4.3.2):

| Step | Data | xMSanalyzer | xMSanalyzer2 | Speed-up |
|---|---|---:|---:|---:|
| `find.Overlapping.mzs()` | 20,000 vs 20,000 features | 27.5 s | 0.02 s | about 1,400x |
| `find.Unique.mzs()` | 20,000 vs 20,000 features | 27.1 s | 0.04 s | about 680x |
| `check.mz.in.replicates()` | 3,694 features, 279 files | 2.0 s | 0.01 s | about 200x |
| `merge.Results()` | 3,694 + 4,109 features before CV filtering, 279 files, 4 workers | 65.6 s | 0.46 s | about 140x |
| `evaluate.Features()` | 3,694 features, 279 files | 1.3 s | 0.09 s | about 14x |
| `evaluate.Samples()` | 3,694 features, 279 files | 0.22 s | 0.12 s | about 2x |

Each step was timed once, so the very short times are approximate. The complete workflow, from two tables with 62,462 and 74,265 features in 279 files, takes about 1 minute with 8 workers. The complete workflow of the original was not timed, because it can only start from raw files.

| | xMSanalyzer 2.0.6.1 | xMSanalyzer2 |
|---|---|---|
| Packages to install | `apLCMS`, `xcms`, `XML`, `R2HTML`, `limma`, `RCurl`, `rgl`, `doSNOW`, `mzR`, `foreach`, `sva`, `mixOmics`, `WGCNA` | `ggplot2` |
| Starts from | Raw files | Finished apLCMS tables |

Are the results the same? Feature matching and `check.mz.in.replicates()` give identical results, and replicate correlations agree to rounding error. CVs, and therefore merged tables, can differ slightly from version 2.0.6.1, because xMSanalyzer2 follows the later version 2.0.8, which treats missing replicates differently.

## What changed from the original

- Quality scoring, m/z matching and merging use vectorized calculations, and large tables are read and written in parallel. On a mid-sized test dataset, the run time fell from 212 to 31 seconds.
- Several crashes under R 4.3 were fixed.
- `ggplot2` is the only package to install. The original code also needed `limma`, `sva`, `mixOmics`, `WGCNA`, `gplots`, `RColorBrewer`, `snow`, `doSNOW` and `foreach`. Batch correction uses a compact version of the parametric `ComBat()` from the [sva](https://bioconductor.org/packages/sva) package (Artistic-2.0 license), in `R/combat.r`.
- Results did not change: on the test datasets, all feature tables were identical to those from the earlier cleaned-up code. Correlations between samples can differ from about the 13th significant digit, some plots have a slightly different style, and `pcares.Rda` now holds a standard `prcomp` object.

## Limitations

- This package starts from finished apLCMS tables. The XCMS wrappers, the function that runs apLCMS itself (`apLCMS.align`) and the KEGG annotation of the original xMSanalyzer are not included.
- The full workflow was tested with three technical replicates per sample. Two replicates and `merge.pairwise = TRUE` were not tested end to end.

## Authors

Jiada James Zhan maintains this version. Karan Uppal wrote the original xMSanalyzer.

## Citation

If you use this software, please cite the original xMSanalyzer paper:

> Uppal K, Soltow QA, Strobel FH, et al. xMSanalyzer: automated pipeline for improved feature detection and downstream analysis of large-scale, non-targeted metabolomics data. *BMC Bioinformatics* 2013;14:15.

If you use the batch-corrected tables, please also cite ComBat:

> Johnson WE, Li C, Rabinovic A. Adjusting batch effects in microarray expression data using empirical Bayes methods. *Biostatistics* 2007;8(1):118-127.

## License

GNU General Public License. See [LICENSE](LICENSE).
