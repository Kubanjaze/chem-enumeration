import sys

if sys.platform == "win32":
    import io
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
    sys.stderr = io.TextIOWrapper(sys.stderr.buffer, encoding="utf-8", errors="replace")

import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Crippen, Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

DUMMY_QUERY = Chem.MolFromSmarts("[#0]")


# ---------------------------------------------------------------------------
# Load
# ---------------------------------------------------------------------------

def load_cores(path: str) -> list[dict]:
    df = pd.read_csv(path)
    cores = []
    for _, row in df.iterrows():
        mol = Chem.MolFromSmiles(str(row["smiles"]))
        if mol is None:
            print(f"  [skip] invalid core SMILES: {row['core_name']}")
            continue
        cores.append({"name": str(row["core_name"]), "mol": mol})
    return cores


def load_rgroups(path: str) -> list[dict]:
    df = pd.read_csv(path)
    rgroups = []
    for _, row in df.iterrows():
        smi = str(row["smiles"])
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            print(f"  [skip] invalid R-group SMILES: {row['r_group_name']}")
            continue
        rgroups.append({"name": str(row["r_group_name"]), "mol": mol, "smiles": smi})
    return rgroups


# ---------------------------------------------------------------------------
# Enumerate
# ---------------------------------------------------------------------------

def enumerate_library(cores: list[dict], rgroups: list[dict]) -> pd.DataFrame:
    records = []
    for core in cores:
        for rg in rgroups:
            try:
                products = AllChem.ReplaceSubstructs(
                    core["mol"], DUMMY_QUERY, rg["mol"], replaceAll=True
                )
                if not products:
                    continue
                prod_mol = Chem.RemoveHs(products[0])
                smi = Chem.MolToSmiles(prod_mol)
                if not smi:
                    continue
                mol = Chem.MolFromSmiles(smi)
                if mol is None:
                    continue
                mw   = Descriptors.MolWt(mol)
                logp = Crippen.MolLogP(mol)
                tpsa = rdMolDescriptors.CalcTPSA(mol)
                hbd  = rdMolDescriptors.CalcNumHBD(mol)
                hba  = rdMolDescriptors.CalcNumHBA(mol)
                ro5  = int(mw <= 500 and logp <= 5 and hbd <= 5 and hba <= 10)
                records.append({
                    "compound_name": f"{core['name']}_{rg['name']}",
                    "core":          core["name"],
                    "r_group":       rg["name"],
                    "smiles":        smi,
                    "MolWt":         round(mw, 2),
                    "LogP":          round(logp, 2),
                    "TPSA":          round(tpsa, 2),
                    "HBD":           hbd,
                    "HBA":           hba,
                    "RO5_pass":      ro5,
                })
            except Exception:
                continue
    return pd.DataFrame(records)


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

def plot_property_scatter(lib_df: pd.DataFrame, output_path: str) -> None:
    colors = {1: "#2196F3", 0: "#F44336"}
    labels = {1: "RO5 pass", 0: "RO5 fail"}
    markers = {"benz_core": "o", "naph_core": "s", "quin_core": "^"}

    fig, ax = plt.subplots(figsize=(8, 6))
    for ro5_val, grp in lib_df.groupby("RO5_pass"):
        for core_name, cgrp in grp.groupby("core"):
            ax.scatter(
                cgrp["LogP"], cgrp["MolWt"],
                color=colors[ro5_val],
                marker=markers.get(core_name, "o"),
                s=55, alpha=0.75, edgecolors="white", linewidths=0.4,
                label=f"{labels[ro5_val]} / {core_name}" if len(lib_df["core"].unique()) > 1 else labels[ro5_val],
            )

    ax.axvline(5.0, color="gray", linestyle="--", linewidth=1.0, alpha=0.6)
    ax.axhline(500, color="gray", linestyle="--", linewidth=1.0, alpha=0.6)
    ax.text(5.05, ax.get_ylim()[0] + 5, "LogP=5", fontsize=8, color="gray")
    ax.text(ax.get_xlim()[0] + 0.05, 502, "MW=500", fontsize=8, color="gray")

    ax.set_xlabel("LogP", fontsize=11)
    ax.set_ylabel("Molecular Weight (Da)", fontsize=11)
    ax.set_title("Virtual Library: LogP vs MolWt", fontsize=13, fontweight="bold")
    ax.legend(fontsize=8, framealpha=0.85, ncol=2)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()


def plot_property_histograms(lib_df: pd.DataFrame, output_path: str) -> None:
    props = ["MolWt", "LogP", "TPSA"]
    limits = {"MolWt": (0, 700), "LogP": (-3, 8), "TPSA": (0, 200)}
    colors = ["#4C72B0", "#DD8452", "#55A868"]

    fig, axes = plt.subplots(1, 3, figsize=(12, 4))
    for ax, prop, color in zip(axes, props, colors):
        ax.hist(lib_df[prop], bins=15, color=color, edgecolor="white", alpha=0.85)
        ax.set_xlabel(prop, fontsize=10)
        ax.set_ylabel("Count", fontsize=10)
        ax.set_title(prop, fontsize=11, fontweight="bold")
        ax.set_xlim(*limits[prop])
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    fig.suptitle("Virtual Library Property Distributions", fontsize=13, fontweight="bold")
    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Enumerate a virtual library from cores + R-groups.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--cores",      required=True,   help="Cores CSV (core_name, smiles with [*:1])")
    parser.add_argument("--rgroups",    required=True,   help="R-groups CSV (r_group_name, smiles)")
    parser.add_argument("--output-dir", default="output", help="Output directory")
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    print(f"\nLoading cores:   {args.cores}")
    cores = load_cores(args.cores)
    print(f"  {len(cores)} valid cores")

    print(f"Loading R-groups: {args.rgroups}")
    rgroups = load_rgroups(args.rgroups)
    print(f"  {len(rgroups)} valid R-groups")

    print(f"\nEnumerating {len(cores)} cores x {len(rgroups)} R-groups "
          f"= up to {len(cores) * len(rgroups)} compounds...")
    lib_df = enumerate_library(cores, rgroups)
    n_total = len(lib_df)
    n_ro5   = int(lib_df["RO5_pass"].sum())
    print(f"  Enumerated: {n_total} compounds")
    print(f"  RO5 pass:   {n_ro5} ({100*n_ro5/n_total:.1f}%)")
    print(f"  RO5 fail:   {n_total - n_ro5}")

    # Per-core summary
    for core_name, grp in lib_df.groupby("core"):
        n_pass = int(grp["RO5_pass"].sum())
        print(f"  {core_name}: {len(grp)} compounds, {n_pass} RO5 pass")

    # --- CSV ---
    csv_path = os.path.join(args.output_dir, "virtual_library.csv")
    lib_df.to_csv(csv_path, index=False)
    print(f"\nSaved: {csv_path}")

    # --- Scatter ---
    scatter_path = os.path.join(args.output_dir, "property_scatter.png")
    plot_property_scatter(lib_df, scatter_path)
    print(f"Saved: {scatter_path}")

    # --- Histograms ---
    hist_path = os.path.join(args.output_dir, "property_histograms.png")
    plot_property_histograms(lib_df, hist_path)
    print(f"Saved: {hist_path}")

    print(f"\n--- Property ranges ---")
    for prop in ["MolWt", "LogP", "TPSA"]:
        print(f"  {prop:<10}  mean={lib_df[prop].mean():.1f}  "
              f"min={lib_df[prop].min():.1f}  max={lib_df[prop].max():.1f}")
    print("\nDone.")


if __name__ == "__main__":
    main()
