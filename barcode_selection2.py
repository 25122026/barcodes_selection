#!/usr/bin/env python3

import os
import glob
import sys
import re
import numpy as np
import pandas as pd

HIGH_THRESHOLD = 3
LOW_THRESHOLD = 0.334
N_REPLICATES = 4

DECIMAL_SEPARATOR = "."

FOLDER = r"x:/contro"

OUTPUT_FOLDER = ""

def find_input_files(folder: str):
    all_clean = sorted(glob.glob(os.path.join(folder, "*_clean.csv")))
    fc_files = [f for f in all_clean if f.lower().endswith("_fc_clean.csv")]
    normal_files = [f for f in all_clean if not f.lower().endswith("_fc_clean.csv")]
    return normal_files, fc_files

def load_table(path: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", header=0, index_col=0, dtype=str)
    df.columns = [str(c).strip().replace("\xa0", " ").strip() for c in df.columns]
    df.index = [str(i).strip().replace("\xa0", " ").strip() for i in df.index]
    return df

def to_numeric_df(df: pd.DataFrame) -> pd.DataFrame:
    arr = df.to_numpy(dtype=str)
    if DECIMAL_SEPARATOR == ",":
        arr = np.char.replace(arr, ",", ".")
    flat = pd.to_numeric(arr.ravel(), errors="coerce")
    values = np.asarray(flat, dtype=float).reshape(arr.shape)
    return pd.DataFrame(values, index=df.index, columns=df.columns)

def safe_filename(name: str) -> str:
    """clean headers to generate name file's OK."""
    name = name.strip()
    name = re.sub(r'[\\/:*?"<>|]', "_", name)
    return name

def main():
    folder = FOLDER if FOLDER else (sys.argv[1] if len(sys.argv) > 1 else ".")

    normal_files, fc_files = find_input_files(folder)
    if len(normal_files) != 1 or len(fc_files) != 1:
        print("should be : only 1 file '*_clean.csv' "
              "and 1 file '*_FC_clean.csv' in the folder.")
        print(f"(normal) found : {normal_files}")
        print(f"(_FC) found    : {fc_files}")
        sys.exit(1)

    clean_path = normal_files[0]
    fc_path = fc_files[0]
    print(f"File values   : {clean_path}")
    print(f"File threshold (FC): {fc_path}")

    df_clean = load_table(clean_path)
    df_fc = load_table(fc_path)

    print(f"Dimensions file values : {df_clean.shape[0]} lignes x {df_clean.shape[1]} columns")
    print(f"Dimensions file FC      : {df_fc.shape[0]} lignes x {df_fc.shape[1]} columns")

    if not df_clean.columns.equals(df_fc.columns):
        print("Attention : different headers!")
    if not df_clean.index.equals(df_fc.index):
        print("Attention : different column 0 name's!")

    df_fc_num = to_numeric_df(df_fc)

    n_cols = df_fc.shape[1]
    n_experiences = n_cols // N_REPLICATES
    reste = n_cols % N_REPLICATES
    if reste != 0:
        print(f"Attention : {n_cols} columns are not multiple of {N_REPLICATES}. "
              f"the left {reste} columns'll be ignored.")

    if OUTPUT_FOLDER:
        out_dir = os.path.join(OUTPUT_FOLDER, "count303")
    else:
        out_dir = os.path.join(folder, "count303")
    os.makedirs(out_dir, exist_ok=True)

    for exp_i in range(n_experiences):
        start = exp_i * N_REPLICATES
        end = start + N_REPLICATES
        cols = df_fc.columns[start:end]

        mask_high = (df_fc_num[cols] > HIGH_THRESHOLD).all(axis=1)
        mask_low = (df_fc_num[cols] < LOW_THRESHOLD).all(axis=1)
        mask = mask_high | mask_low
        selected_names = df_fc_num.index[mask]

        print(f"Experiment {exp_i + 1} (columns {list(cols)}) : "
              f"{len(selected_names)} selected_names "
              f"({mask_high.sum()} > {HIGH_THRESHOLD}, {mask_low.sum()} < {LOW_THRESHOLD})")

        result = df_clean.loc[selected_names]

        out_name = safe_filename(str(cols[0])) + ".csv"
        out_path = os.path.join(out_dir, out_name)
        result.to_csv(out_path, sep="\t")
        print(f"  -> saved : {out_path}")


if __name__ == "__main__":
    main()