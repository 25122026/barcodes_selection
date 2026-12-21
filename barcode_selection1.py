## Foreword: barcode counts were extracted from fastq files with Galaxy (https://galaxy-main.usegalaxy.org/)
##          all barcode counts from all experiments were pooled in a main file with Galaxy. (workflow: https://github.com/25122026/barcode_Galaxy_pipeline)

## selection of barcodes of interest 
#      - extraction of all control conditions from main file
#      - select barcodes present in 75% of controls
#      - keep selected barcodes over all drug treatments in the main file
#      - normalisation of barcode counts to 10^6 in all conditions
## fold change calculation


import os
import pandas as pd
from pathlib import Path
from functools import reduce

## barcodes from all control conditions were extracted from main file
fichier_entree = r"x:/main-files.tabular"
dossier_sortie = r"x:/contro"
fichier_sortie = os.path.join(dossier_sortie, "main-contro.tabular")
fichier_sortie_wo = os.path.join(dossier_sortie, "main-contro_wo-exp.tabular")
os.makedirs(dossier_sortie, exist_ok=True)
df = pd.read_csv(fichier_entree, sep="\t", index_col=0)
print(len(df.columns))
cols = [col for col in df.columns if "contro" in col.lower()]
df_out = df[cols]
df_out.to_csv(fichier_sortie, sep="\t", index=True)
# Remove unrelated NGS experiments
df_wo = df_out.loc[:, ~df_out.columns.str.contains("exp130921_run101121", case=False)]
df_wo.to_csv(fichier_sortie_wo, sep="\t", index=True)

## keep barcode if >=1 read over 75% of controls
df = pd.read_csv("x:/contro/main-contro_wo-exp.tabular", sep="\t")
df_num = df.iloc[:, 1:]
df_filtre = df[(df_num > 0).sum(axis=1) > 0.74 * df_num.shape[1]]
df_filtre.to_csv("x:/contro/filter75-contro.tabular", sep="\t", index=False)

## keep selected control barcodes over all drug treatments
df1 = pd.read_csv("x:/contro/filter75-contro.tabular", sep="\t")
df2 = pd.read_csv("x:/main-files.tabular", sep="\t")
key = df1.columns[0]
df2 = df2.rename(columns={df2.columns[0]: key})
# 
cols_a_supprimer = df2.columns.intersection(df1.columns).drop(key)
if len(cols_a_supprimer) > 0:
    print("Columns of file 2 ignored, already there:", list(cols_a_supprimer))
df2_clean = df2.drop(columns=cols_a_supprimer)
df_merged = pd.merge(df1, df2_clean, how="left", on=key,
                     validate="many_to_one", indicator=True)
print("Barcodes od file 1 absent from file 2 :", (df_merged["_merge"] == "left_only").sum())
df_merged = df_merged.drop(columns="_merge").fillna(0)
df_merged.to_csv("x:/contro/fusion-contro-drug.tabular", sep="\t", index=False)

## normalisation of barcode counts to 10^6 in all conditions
import numpy as np
df = pd.read_csv("x:/fusion-contro-drug.tabular", sep="\t")
df = df.set_index(df.columns[0])
col_sums = df.sum()
col_sums_safe = col_sums.replace(0, np.nan)
df_norm = df.div(col_sums_safe) * 1_000_000
df_norm = df_norm.replace([np.inf, -np.inf, np.nan], 0)
df_norm = df_norm.reset_index()
df_norm.to_csv("x:/contro/norm-contro-drug.tabular", sep="\t", index=False)


## Fold change calculation
#average control
df = pd.read_csv("x:/contro/norm-contro-drug.tabular", sep="\t", index_col=0)
cols_contro = [
    c for c in df.columns
    if "contro" in c.lower() and "exp130921_run101121" not in c.lower()
]
df["moy-control"] = (
    df[cols_contro]
    .apply(pd.to_numeric, errors="coerce")
    .mean(axis=1)
)
df.to_csv("x:/contro/norm-contro-moy-drug.tabular", sep="\t")
# fold change
df = pd.read_csv("x:/contro/norm-contro-moy-drug.tabular", sep="\t")
col_ref = "moy-control"
df_fc = df.copy()
for col in df.columns[1:]:
    if col != col_ref:
        df_fc[col] = df[col] / df[col_ref]
df_fc.to_csv("x:/contro/norm-contro-moy-drug_FC.tabular", sep="\t", index=False)




