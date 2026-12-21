##4 correlation of Pearson in COR3pearson folder
import pandas as pd
import os
import glob
import re
from scipy.stats import pearsonr

dossier = "x:/contro/count303"
dossier_out = "x:/contro/count303/cor303Pearson"

os.makedirs(dossier_out, exist_ok=True)

for fichier in glob.glob(os.path.join(dossier, "*.csv")):

    base = os.path.basename(fichier)
    nom_sans_ext = os.path.splitext(base)[0]

    print(f"Traitement de : {base}")

    df = pd.read_csv(fichier, sep="\t")

    part1 = nom_sans_ext[:6]
    part2 = nom_sans_ext[7:32]
    motif = re.compile(f"^{re.escape(part1)}.{re.escape(part2)}")

    colonnes_cibles = [col for col in df.columns if motif.match(col)]

    if not colonnes_cibles:
        print(f"no column found for {base}")
        continue

    print(f"columns found : {colonnes_cibles}")

    df_num = df.select_dtypes(include="number")

    resultat = pd.DataFrame(index=colonnes_cibles, columns=df_num.columns)

    for col in colonnes_cibles:
        for other in df_num.columns:
            # Pearson doesn't accept NaN
            valid = df_num[[col, other]].dropna()

            if len(valid) > 1:
                coef, _ = pearsonr(valid[col], valid[other])
            else:
                coef = float('nan')

            resultat.loc[col, other] = coef

    # --- SAVE
    fichier_sortie = os.path.join(dossier_out, nom_sans_ext + "PS.csv")
    resultat.to_csv(fichier_sortie, sep="\t")

    print(f"File created: {fichier_sortie}")
#
# 
# 
# 

## fisher transformation's
import numpy as np

def fisher_z(r):
    r = np.clip(r, -0.999999, 0.999999)
    return 0.5 * np.log((1 + r) / (1 - r))

def inverse_fisher_z(z):
    return (np.exp(2*z) - 1) / (np.exp(2*z) + 1)

def clean_value(x):
    if isinstance(x, str) and "[" in x:
        nums = re.findall(r"[-+]?\d*\.\d+|\d+", x)
        if len(nums) > 0:
            return float(nums[0])
    try:
        return float(x)
    except:
        return x

def process_file_global_fisher(filename, output_folder):
    # 
    df = pd.read_csv(filename, sep="\t")

    for col in df.columns[1:]:
        df[col] = df[col].map(clean_value)

    columns = df.columns[1:]
    groups = {}

    for col in columns:
        if len(col) >= 33:
            prefix6 = col[:6]
            suffix26 = col[7:33]
            group_name = f"{prefix6}*{suffix26}"
            groups.setdefault(group_name, []).append(col)

    fisher_means = {}
    for group_name, cols in groups.items():
        values = df[cols].values.flatten().astype(float)
        values = np.clip(values, -0.999999, 0.999999)
        z = fisher_z(values)
        fisher_means[group_name] = inverse_fisher_z(np.mean(z))

    basename = os.path.basename(filename)
    if len(basename) >= 33:
        line1_title = basename[:6] + "*" + basename[7:33]
    else:
        line1_title = basename

    final_columns = [""] + list(groups.keys())
    final = pd.DataFrame(columns=final_columns, dtype=object)

    final.loc[0] = [line1_title] + list(fisher_means.values())

    outname = os.path.join(
        output_folder,
        basename.replace(".csv", "_fisher_global.csv")
    )

    final.to_csv(outname, sep="\t", index=False)
    return outname
    #

# -------------------------
# BATCH PROCESSING
# -------------------------

input_folder = "x:/contro/count303/cor303Pearson/"
output_folder = "x:/contro/count303/cor303Pearson/cor303fisher/"

os.makedirs(output_folder, exist_ok=True)

for file in os.listdir(input_folder):
    if file.lower().endswith(".csv"):
        fullpath = os.path.join(input_folder, file)
        print("Traitement :", fullpath)

        output = process_file_global_fisher(fullpath, output_folder)
        print(" → Fichier généré :", output)

# -------------------------
# FUSION of FILES in cor3fisher
# -------------------------

merged_rows = []

for file in os.listdir(output_folder):
    if file.lower().endswith("_fisher_global.csv"):
        fullpath = os.path.join(output_folder, file)
        print("Fusion :", fullpath)

        # 
        df = pd.read_csv(fullpath, sep="\t")
        merged_rows.append(df)

merged_df = pd.concat(merged_rows, axis=0, join="outer", ignore_index=True)

merged_out = os.path.join(output_folder, "cor303fisher_merged_all.csv")

merged_df.to_csv(merged_out, sep="\t", index=False)

print("merged file created:", merged_out)