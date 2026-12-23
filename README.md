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

## Requirements

- R (tested with R 4.3.2 on macOS)
- `ggplot2`, the only required package

```r
install.packages("ggplot2")
```

## Getting started

The code cannot be installed with `R CMD INSTALL` or `install_github()` yet (see [Limitations](#limitations)). Download it and load the source files instead:

```sh
git clone https://github.com/jamesjiadazhan/xMSanalyzer2.git
```

```r
pkg <- "xMSanalyzer2"   # path to the downloaded folder
for (f in list.files(file.path(pkg, "R"), "^[^.].*\\.[rR]$", full.names = TRUE)) source(f)
for (f in list.files(file.path(pkg, "data"), "^[^.].*\\.rda$", full.names = TRUE)) load(f)
```

Then run the workflow. Use full paths, because the function changes the working directory:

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

All arguments are described at the top of `R/xMSwrapper.apLCMS.r`.

## Main results

| File | Content |
|---|---|
| `Stage3b/RAW_mzcalibrated_untargeted_featuretable.txt` | All features, before batch correction |
| `Stage3b/RAW_mzcalibrated_targeted_featuretable_*.txt` | Features that match the target list, before batch correction |
| `Stage4b/ComBat_mzcalibrated_untargeted_*featuretable.txt` | All features, after batch correction |
| `Stage4b/ComBat_mzcalibrated_targeted_featuretable_*.txt` | Features that match the target list, after batch correction |

The same tables are also returned in the `result` list.

## What changed from the original

- Quality scoring, m/z matching and merging use vectorized calculations, and large tables are read and written in parallel. On a mid-sized test dataset, the run time fell from 212 to 31 seconds.
- Several crashes under R 4.3 were fixed.
- `ggplot2` is the only required package. The original code also needed `limma`, `sva`, `mixOmics`, `WGCNA`, `gplots`, `RColorBrewer`, `snow`, `doSNOW` and `foreach`. Batch correction uses a compact version of the parametric `ComBat()` from the [sva](https://bioconductor.org/packages/sva) package (Artistic-2.0 license), in `R/combat.r`.
- Results did not change: on the test datasets, all feature tables were identical to those from the earlier cleaned-up code. Correlations between samples can differ from about the 13th significant digit, some plots have a slightly different style, and `pcares.Rda` now holds a standard `prcomp` object.

## Limitations

- `NAMESPACE` still lists functions that are not part of this repository, such as the XCMS wrappers, `apLCMS.align` and the KEGG annotation, so the package cannot be installed yet. Some help pages in `man/` describe these functions too.
- The full workflow was tested with three technical replicates per sample. Two replicates and `merge.pairwise = TRUE` were not tested end to end.

## Citation

If you use this software, please cite the original xMSanalyzer paper:

> Uppal K, Soltow QA, Strobel FH, et al. xMSanalyzer: automated pipeline for improved feature detection and downstream analysis of large-scale, non-targeted metabolomics data. *BMC Bioinformatics* 2013;14:15.

If you use the batch-corrected tables, please also cite ComBat:

> Johnson WE, Li C, Rabinovic A. Adjusting batch effects in microarray expression data using empirical Bayes methods. *Biostatistics* 2007;8(1):118-127.

## License

GNU General Public License. See [LICENSE](LICENSE).
