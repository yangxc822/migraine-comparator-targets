from __future__ import annotations

import concurrent.futures
from pathlib import Path

import pandas as pd

from common import DATA, TABLES


ROOT = Path(__file__).resolve().parents[1]
GTEX = DATA / "processed" / "gtex_all" / "eqtls"
CAVIAR = (
    DATA
    / "processed"
    / "gtex_caviar"
    / "GTEx_v8_finemapping_CAVIAR"
    / "CAVIAR_Results_v8_GTEx_LD_HighConfidentVariants.gz"
)


def load_caviar(candidate_ids: set[str], positions: dict[str, tuple[str, int]]):
    frame = pd.read_csv(CAVIAR, sep="\t")
    frame["gene_base"] = frame["GENE"].astype(str).str.split(".").str[0]
    frame = frame[frame["gene_base"].isin(candidate_ids)].copy()
    frame["CHROM"] = frame["CHROM"].astype(str)
    frame["lead_pos"] = frame["gene_base"].map(
        lambda value: positions[value][1]
    )
    return frame[
        (frame["POS"] - frame["lead_pos"]).abs() <= 500_000
    ].rename(
        columns={
            "TISSUE": "tissue",
            "GENE": "gene_version",
            "eQTL": "caviar_variant",
            "CHROM": "chrom",
            "POS": "pos",
            "Probability": "caviar_pp",
        }
    )


def load_tissue_pairs(tissue: str, candidate_ids: set[str]):
    path = GTEX / f"{tissue}.v8.EUR.signif_pairs.txt.gz"
    if not path.exists():
        return None
    frame = pd.read_csv(path, sep="\t")
    frame["gene_base"] = frame["phenotype_id"].astype(str).str.split(".").str[0]
    frame = frame[frame["gene_base"].isin(candidate_ids)].copy()
    if frame.empty:
        return None
    parsed = frame["variant_id"].str.extract(
        r"^chr([^_]+)_([0-9]+)_([^_]+)_([^_]+)_b38$"
    )
    frame[["chrom", "pos", "ref", "alt"]] = parsed
    frame["pos"] = pd.to_numeric(frame["pos"], errors="coerce")
    frame = frame[frame["pos"].notna()].copy()
    frame["tissue"] = tissue
    return frame


def main():
    screen = pd.read_csv(TABLES / "tableS8_tissue_eqtl_screen.csv")
    leads = pd.read_csv(TABLES / "table3_locus_specificity_summary.csv")
    candidates = pd.read_csv(TABLES / "table4_candidate_targets.csv")
    candidates["lead_id"] = candidates["lead_ids"].str.split(",").str[0]
    candidate_lead = candidates.merge(
        leads[["lead_id", "chrom", "lead_pos"]], on="lead_id", how="left"
    )
    positions = {
        row["target_id"]: (str(row["chrom"]), int(row["lead_pos"]))
        for _, row in candidate_lead.iterrows()
    }
    candidate_ids = set(positions)
    caviar = load_caviar(candidate_ids, positions)
    tissues = sorted(screen["tissue"].unique())

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as executor:
        tissue_frames = list(
            executor.map(
                lambda tissue: load_tissue_pairs(tissue, candidate_ids),
                tissues,
            )
        )
    gtex = pd.concat(
        [frame for frame in tissue_frames if frame is not None],
        ignore_index=True,
    )
    merged = caviar.merge(
        gtex[
            [
                "tissue",
                "gene_base",
                "chrom",
                "pos",
                "variant_id",
                "pval_nominal",
                "slope",
                "slope_se",
                "ref",
                "alt",
            ]
        ],
        on=["tissue", "gene_base", "chrom", "pos"],
        how="inner",
    )
    merged["variant_canonical"] = (
        merged["chrom"].astype(str)
        + ":"
        + merged["pos"].astype(int).astype(str)
        + ":"
        + merged["ref"].astype(str)
        + ":"
        + merged["alt"].astype(str)
    )
    merged = merged.sort_values(
        ["gene_base", "tissue", "pval_nominal"]
    ).drop_duplicates(["gene_base", "tissue", "variant_canonical"])
    gene_name = dict(zip(candidates["target_id"], candidates["approved_symbol"]))
    merged["gene"] = merged["gene_base"].map(gene_name)
    output = DATA / "finemapped_coloc_inputs.csv.gz"
    merged.to_csv(output, index=False, compression="gzip")
    print(
        f"High-confidence variants={len(caviar)}; "
        f"matched eQTL variants={len(merged)}; "
        f"gene-tissue pairs={merged.groupby(['gene', 'tissue']).ngroups}"
    )


if __name__ == "__main__":
    main()
