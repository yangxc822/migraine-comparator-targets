from __future__ import annotations

import glob
from pathlib import Path

import pandas as pd

from common import DATA, TABLES


GTEX = DATA / "processed" / "gtex_all" / "GTEx_Analysis_v8_eQTL_independent"

PRIORITY_TISSUES = {
    "Brain_Amygdala",
    "Brain_Anterior_cingulate_cortex_BA24",
    "Brain_Caudate_basal_ganglia",
    "Brain_Cerebellar_Hemisphere",
    "Brain_Cerebellum",
    "Brain_Cortex",
    "Brain_Frontal_Cortex_BA9",
    "Brain_Hippocampus",
    "Brain_Hypothalamus",
    "Brain_Nucleus_accumbens_basal_ganglia",
    "Brain_Putamen_basal_ganglia",
    "Brain_Spinal_cord_cervical_c-1",
    "Brain_Substantia_nigra",
    "Artery_Aorta",
    "Artery_Coronary",
    "Artery_Tibial",
    "Nerve_Tibial",
    "Pituitary",
    "Whole_Blood",
}


def main() -> None:
    candidates = pd.read_csv(TABLES / "table4_candidate_targets.csv")
    gene_to_ensembl = dict(
        zip(candidates["approved_symbol"], candidates["target_id"])
    )
    rows = []
    for filename in sorted(glob.glob(str(GTEX / "*.independent_eqtls.txt.gz"))):
        path = Path(filename)
        tissue = path.name.replace(".v8.independent_eqtls.txt.gz", "")
        frame = pd.read_csv(path, sep="\t")
        frame["gene_base"] = frame["gene_id"].astype(str).str.split(".").str[0]
        for gene, target_id in gene_to_ensembl.items():
            block = frame[frame["gene_base"] == target_id].copy()
            if block.empty:
                continue
            block["f_stat"] = (block["slope"] / block["slope_se"]) ** 2
            block = block.sort_values("pval_nominal")
            rows.append(
                {
                    "gene": gene,
                    "tissue": tissue,
                    "tissue_role": (
                        "priority"
                        if tissue in PRIORITY_TISSUES
                        else "secondary"
                    ),
                    "gene_id": block.iloc[0]["gene_id"],
                    "n_independent_eqtl": len(block),
                    "min_p": float(block["pval_nominal"].min()),
                    "max_f": float(block["f_stat"].max()),
                    "variants": ";".join(block["variant_id"].astype(str)),
                }
            )
    result = pd.DataFrame(rows).sort_values(
        ["tissue_role", "gene", "min_p"], ascending=[True, True, True]
    )
    result.to_csv(TABLES / "tableS8_tissue_eqtl_screen.csv", index=False)

    summary = (
        result.groupby(["tissue_role", "gene"])
        .agg(
            tissues=("tissue", "nunique"),
            gene_tissue_pairs=("tissue", "size"),
            multi_instrument_pairs=("n_independent_eqtl", lambda x: (x >= 2).sum()),
            max_f=("max_f", "max"),
        )
        .reset_index()
    )
    summary.to_csv(TABLES / "tableS9_tissue_eqtl_summary.csv", index=False)
    print(
        f"Gene-tissue pairs={len(result)}; "
        f"priority={int((result['tissue_role'] == 'priority').sum())}; "
        f"multi-instrument={int((result['n_independent_eqtl'] >= 2).sum())}"
    )
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
