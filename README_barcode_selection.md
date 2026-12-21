# Barcode selection and correlation analysis

Three Python scripts, to be run in order, that go from a pooled barcode count table to (i) normalised counts and fold changes, (ii) the barcodes that respond consistently to each drug treatment, and (iii) the Pearson correlation between conditions on these barcodes, summarised per experiment with a Fisher z-transformation.

> Associated publication: *Authors, "Title", Journal, Year. DOI: to be completed*

## Pipeline overview

```
main-files.tabular  (barcode counts, all experiments)
        |
        v
[1] barcode_selection1.py   control selection, 75 % filter, normalisation (10^6), fold change
        |   -> norm-contro-moy-drug.tabular, norm-contro-moy-drug_FC.tabular
        v
   *_clean.csv and *_FC_clean.csv   (cleaned copies of the two tables, see "Intermediate step")
        |
        v
[2] barcode_selection2.py   per-experiment selection of strongly changed barcodes (FC > 3 or < 0.334)
        |   -> count303/<experiment>.csv
        v
[3] barcode_selection3.py   Pearson correlation, Fisher z mean, merged table
            -> cor303Pearson/<experiment>PS.csv, cor303fisher/<experiment>PS_Fisher.csv, cor303fisher/cor303fisher_merged_all.csv
```

## Upstream: barcode counting (Galaxy)

Barcode counts were extracted from the FASTQ files with [Galaxy](https://galaxy-main.usegalaxy.org/) and the counts of all experiments were pooled into one main table (`main-files.tabular`) with the Galaxy workflow available at https://github.com/25122026/barcode_Galaxy_pipeline.

**Input of script 1** (`main-files.tabular`): tab-separated table, one row per barcode (first column = barcode name), one column per sample. The names of control samples must contain the string `contro`.

## Script 1: `barcode_selection1.py`

Selection of barcodes of interest, normalisation and fold change.

1. **Control extraction**: keeps the columns whose name contains `contro` (case-insensitive) -> `main-contro.tabular`.
2. **Removal of unrelated NGS experiment**: drops the control columns containing `exp130921_run101121` -> `main-contro_wo-exp.tabular`.
3. **75 % filter**: keeps barcodes with at least one read in more than 74 % of the remaining control columns -> `filter75-contro.tabular`.
4. **Back to all conditions**: the selected barcodes are retrieved over all drug treatments of the main file (left join on the barcode name; barcodes missing in a condition get 0) -> `fusion-contro-drug.tabular`.
5. **Normalisation**: counts of each condition (column) are scaled so that they sum to 10^6 -> `norm-contro-drug.tabular`.
6. **Average control**: mean of the normalised control columns (without `exp130921_run101121`), stored in a new column `moy-control` -> `norm-contro-moy-drug.tabular`.
7. **Fold change**: every column divided by `moy-control` -> `norm-contro-moy-drug_FC.tabular`.

## Intermediate step: `*_clean.csv` files: The length of drug names has been reduced to 6 characters; consequently, some columns have been renamed in order to harmonize the future names of the Pearson and Fisher files.

Script 2 reads two files, `*_clean.csv` (normalised values) and `*_FC_clean.csv` (fold changes), placed in the same folder. They are cleaned versions of `norm-contro-moy-drug.tabular` and `norm-contro-moy-drug_FC.tabular` (tab-separated, same header and same barcode names in column 0 in both files, replicates of each experiment in consecutive blocks of 4 columns).

## Script 2: `barcode_selection2.py`

Selection, for each experiment, of the barcodes whose abundance changes consistently in all replicates.

- The columns are split into consecutive blocks of 4 replicates (`N_REPLICATES = 4`): experiment 1 = columns 1-4, experiment 2 = columns 5-8, etc. Leftover columns are ignored (a warning is printed).
- For each experiment, a barcode is selected if its fold change is **> 3 in all 4 replicates** or **< 0.334 in all 4 replicates** (`HIGH_THRESHOLD`, `LOW_THRESHOLD`).
- The selected rows are taken from the values file (all columns are kept) and saved in `count303/`, in a file named after the header of the first replicate of the experiment.

Requirements: exactly one `*_clean.csv` and one `*_FC_clean.csv` in the folder.

## Script 3: `barcode_selection3.py`

Three consecutive blocks in one file.

1. **Pearson correlation**: for each file of `count303/`, the columns belonging to the experiment (recognised from the file name: first 6 characters, any character, then characters 8-32) are correlated with every numeric column of the file, across the selected barcodes -> `cor303Pearson/<name>PS.csv`.
2. **Fisher z-transformation**: for each file, the correlation coefficients are grouped by condition (first 6 characters + characters 8-33 of the column name). Within a group, the coefficients are converted to z (`atanh`), averaged, and converted back to r. One row per file -> `cor303Pearson/cor303fisher/<name>_fisher_global.csv`.
3. **Merge**: all rows are concatenated -> `cor303fisher/cor303fisher_merged_all.csv` (rows = experiments, columns = conditions, values = mean Pearson r).

Coefficients are clipped to +/-0.999999 before the Fisher transformation.

## Parameters

| Script | Variable | Default | Meaning |
|---|---|---|---|
| 1 | `fichier_entree`, `dossier_sortie` | `x:/main-files.tabular`, `x:/contro` | Input table and output folder |
| 1 | filter on controls | `> 0.74` of control columns | Minimum fraction of controls where a barcode has at least one read |
| 1 | normalisation | `1_000_000` | Total counts per condition |
| 2 | `HIGH_THRESHOLD` | `3` | Fold change above which a barcode is considered increased |
| 2 | `LOW_THRESHOLD` | `0.334` | Fold change below which a barcode is considered decreased |
| 2 | `N_REPLICATES` | `4` | Number of replicates per experiment |
| 2 | `DECIMAL_SEPARATOR` | `"."` | Set to `","` if the files use decimal commas |
| 2 | `FOLDER`, `OUTPUT_FOLDER` | `x:/contro`, `""` | Input folder; output goes to `<folder>/count303` |
| 3 | `dossier`, `dossier_out`, `input_folder`, `output_folder` | `x:/contro/count303/...` | Input and output folders |

Paths are hard-coded in each script (Windows drive `x:`): adapt them to your machine before running, ideally with relative paths such as `data/` and `results/`.

## Requirements

- Python 3.14.2
- numpy, pandas, scipy

```bash
pip install numpy pandas scipy
```

## Usage

```bash
python barcode_selection1.py
# produce the *_clean.csv and *_FC_clean.csv files (see "Intermediate step")
python barcode_selection2.py
python barcode_selection3.py
```

## License

See the `LICENSE` file.

## Contact

Alexandre, david.alexandre@univ-rouen.fr
