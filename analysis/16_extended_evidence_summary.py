from __future__ import annotations

import json

import numpy as np
import pandas as pd

from common import DATA, TABLES


def main():
    screen = pd.read_csv(TABLES / "tableS8_tissue_eqtl_screen.csv")
    mr = pd.read_csv(DATA / "multitool_mr_results.csv")
    specificity = pd.read_csv(DATA / "multitool_mr_specificity.csv")
    full_locus_coloc_path = (
        DATA / "full_locus" / "results" / "full_locus_coloc_susie_summary.csv"
    )
    if full_locus_coloc_path.exists():
        coloc = pd.read_csv(full_locus_coloc_path)
        coloc = coloc.rename(
            columns={
                "pp_h4_max": "pp_h4",
                "pp_h3_best": "pp_h3",
                "n_common": "n_snps",
            }
        )
        coloc["colocalisation_method"] = "coloc.susie_full_locus"
    else:
        coloc = pd.read_csv(DATA / "coloc" / "caviar_restricted_coloc.csv")
        coloc["colocalisation_method"] = "coloc.abf_ld_pruned_credible_set"

    primary = mr[mr["endpoint"] == "G6_MIGRAINE"].copy()
    min_spec = (
        specificity.groupby(["gene", "tissue"], as_index=False)
        .agg(
            min_specificity_p=("delta_p", "min"),
            min_specificity_fdr=("delta_fdr", "min"),
            n_specificity_contrasts=("delta_p", "size"),
        )
    )
    combined = primary.merge(
        min_spec, on=["gene", "tissue"], how="outer"
    ).merge(
        coloc[
            [
                "gene",
                "tissue",
                "n_snps",
                "min_eqtl_p",
                "pp_h3",
                "pp_h4",
                "top_snp",
                "top_snp_pp_h4",
                "colocalisation_method",
            ]
        ],
        on=["gene", "tissue"],
        how="outer",
    )

    def classify(row):
        mr_signal = (
            pd.notna(row.get("ivw_p"))
            and row.get("ivw_p", 1) < 0.05
        )
        coloc_signal = (
            pd.notna(row.get("pp_h4"))
            and row.get("pp_h4", 0) >= 0.8
        )
        wm_signal = (
            pd.notna(row.get("wm_p"))
            and row.get("wm_p", 1) < 0.05
            and np.sign(row.get("wm_beta", 0))
            == np.sign(row.get("ivw_beta", 0))
        )
        if mr_signal and coloc_signal:
            return "convergent candidate"
        if coloc_signal:
            return "hypothesis-generating colocalisation without robust MR"
        if mr_signal:
            return "MR signal without same-tissue colocalisation"
        if wm_signal:
            return "weighted-median signal only"
        return "exploratory or unsupported"

    combined["gene_tissue_interpretation"] = combined.apply(classify, axis=1)
    combined = combined.sort_values(
        ["gene_tissue_interpretation", "pp_h4", "ivw_p"],
        ascending=[True, False, True],
    )
    combined.to_csv(
        TABLES / "table6_extended_target_evidence.csv", index=False
    )

    multi_pairs = screen[screen["n_independent_eqtl"] >= 2]
    metrics = {
        "tissue_eqtl": {
            "tissues_profiled": int(screen["tissue"].nunique()),
            "gene_tissue_pairs": int(len(screen)),
            "multitool_gene_tissue_pairs": int(len(multi_pairs)),
        },
        "multitool_mr": {
            "evaluable_pairs": int(len(primary)),
            "k2_pairs": int((primary["n_instruments"] == 2).sum()),
            "k3_or_more_pairs": int((primary["n_instruments"] >= 3).sum()),
            "primary_ivw_p_lt_0_05": int((primary["ivw_p"] < 0.05).sum()),
            "primary_ivw_and_weighted_median_p_lt_0_05": int(
                (
                    (primary["ivw_p"] < 0.05)
                    & (primary["wm_p"] < 0.05)
                    & (
                        np.sign(primary["ivw_beta"])
                        == np.sign(primary["wm_beta"])
                    )
                ).sum()
            ),
            "all_four_robust_criteria": int(
                (
                    (primary["ivw_p"] < 0.05)
                    & (primary["wm_p"] < 0.05)
                    & (primary["egger_intercept_p"] >= 0.05)
                    & (primary["q_p"] >= 0.05)
                ).sum()
            ),
            "specificity_tests": int(len(specificity)),
            "specificity_fdr_lt_0_05": int(
                (specificity["delta_fdr"] < 0.05).sum()
            ),
        },
        "colocalisation": {
            "gene_tissue_tests": int(len(coloc)),
            "method": (
                "coloc.susie_full_locus"
                if full_locus_coloc_path.exists()
                else "coloc.abf_ld_pruned_credible_set"
            ),
            "credible_set_pairs": (
                int(coloc["credible_set_pairs"].fillna(0).sum())
                if "credible_set_pairs" in coloc
                else None
            ),
            "median_common_snps": (
                float(coloc["n_snps"].median())
                if "n_snps" in coloc
                else None
            ),
            "pp_h4_ge_0_8": int((coloc["pp_h4"] >= 0.8).sum()),
            "pp_h4_ge_0_5": int((coloc["pp_h4"] >= 0.5).sum()),
            "eqtl_susie_converged": (
                int((coloc["eqtl_susie_converged"] == True).sum())
                if "eqtl_susie_converged" in coloc
                else None
            ),
            "finn_susie_converged": (
                int((coloc["finn_susie_converged"] == True).sum())
                if "finn_susie_converged" in coloc
                else None
            ),
        },
    }
    (DATA / "extended_evidence_metrics.json").write_text(
        json.dumps(metrics, indent=2), encoding="utf-8"
    )
    print(json.dumps(metrics, indent=2))
    print(
        combined[
            [
                "gene",
                "tissue",
                "n_instruments",
                "ivw_p",
                "wm_p",
                "pp_h4",
                "gene_tissue_interpretation",
            ]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    main()
