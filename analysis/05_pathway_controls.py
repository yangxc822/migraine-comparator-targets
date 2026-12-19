from __future__ import annotations

import math

import pandas as pd

from common import DATA, TABLES


# GRCh38 gene spans from Ensembl release 110. Gene spans are used only to
# anchor pathway checks; they do not assign causality to a nearest gene.
GENES = {
    "CALCA": ("11", 15_950_766, 15_958_590, "CGRP ligand"),
    "CALCRL": ("2", 187_341_964, 187_450_937, "CGRP receptor"),
    "RAMP1": ("2", 237_858_280, 237_911_246, "CGRP receptor"),
    "HTR1B": ("6", 77_408_744, 77_424_013, "Triptan target"),
    "HTR1D": ("1", 23_192_058, 23_210_462, "Triptan target"),
    "CACNA1A": ("19", 13_216_414, 13_462_942, "Migraine channel"),
}

WINDOWS = (250_000, 1_000_000)


def distance_to_gene(position: int, start: int, stop: int) -> int:
    if start <= position <= stop:
        return 0
    return min(abs(position - start), abs(position - stop))


def main() -> None:
    loci = pd.read_csv(TABLES / "tableS1_all_lead_loci.csv")
    primary = pd.read_csv(TABLES / "table3_locus_specificity_summary.csv")

    rows = []
    for symbol, (chromosome, start, stop, role) in GENES.items():
        same_chromosome = loci[loci["chrom"].astype(str).eq(chromosome)].copy()
        if same_chromosome.empty:
            nearest = None
            distance = math.inf
        else:
            same_chromosome["distance_bp"] = same_chromosome["lead_pos"].apply(
                lambda position: distance_to_gene(int(position), start, stop)
            )
            nearest = same_chromosome.sort_values(
                ["distance_bp", "pval"], ascending=[True, True]
            ).iloc[0]
            distance = int(nearest["distance_bp"])

        primary_near = primary[
            primary["chrom"].astype(str).eq(chromosome)
            & primary["lead_pos"].apply(
                lambda position: distance_to_gene(int(position), start, stop)
                <= WINDOWS[0]
            )
        ]
        all_primary_main = (
            primary_near[~primary_near["mhc"].fillna(False)]
            if not primary_near.empty
            else primary_near
        )

        rows.append(
            {
                "gene": symbol,
                "pathway_role": role,
                "chrom": chromosome,
                "gene_start": start,
                "gene_stop": stop,
                "nearest_lead_id": nearest["phenocode"] + ":" + str(nearest["lead_pos"])
                if nearest is not None
                else "",
                "nearest_lead_phenotype": nearest["label"] if nearest is not None else "",
                "nearest_lead_rsids": nearest["rsids"] if nearest is not None else "",
                "nearest_lead_gene_annotation": nearest["nearest_genes"]
                if nearest is not None
                else "",
                "distance_bp": distance if math.isfinite(distance) else "",
                "within_250kb_any_endpoint": bool(distance <= WINDOWS[0]),
                "within_1mb_any_endpoint": bool(distance <= WINDOWS[1]),
                "n_primary_leads_within_250kb": int(len(primary_near)),
                "n_non_mhc_primary_leads_within_250kb": int(len(all_primary_main)),
                "primary_lead_ids_within_250kb": ",".join(
                    primary_near["lead_id"].astype(str)
                ),
            }
        )

    control = pd.DataFrame(rows)
    control.to_csv(TABLES / "tableS4_pathway_anchors.csv", index=False)

    summary = {
        "anchors": len(control),
        "anchors_with_any_lead_within_250kb": int(
            control["within_250kb_any_endpoint"].sum()
        ),
        "anchors_with_primary_lead_within_250kb": int(
            (control["n_primary_leads_within_250kb"] > 0).sum()
        ),
    }
    pd.DataFrame([summary]).to_csv(
        TABLES / "pathway_anchor_summary_analysis.csv", index=False
    )
    print(control.to_string(index=False))


if __name__ == "__main__":
    main()
