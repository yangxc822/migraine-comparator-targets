from __future__ import annotations

import json

import pandas as pd

from common import DATA, ROOT, TABLES


def direction_consistency(
    effects: pd.DataFrame, primary_code: str, other_code: str
) -> dict:
    pivot = (
        effects[effects["phenocode"].isin([primary_code, other_code])]
        .pivot(index="lead_id", columns="phenocode", values="beta")
        .dropna()
    )
    if pivot.empty:
        return {"n": 0, "consistent": 0, "fraction": None}
    consistent = int(((pivot[primary_code] * pivot[other_code]) > 0).sum())
    return {
        "n": int(len(pivot)),
        "consistent": consistent,
        "fraction": consistent / len(pivot),
    }


def main() -> None:
    endpoints = pd.read_csv(TABLES / "table1_finngen_endpoints.csv")
    loci = pd.read_csv(TABLES / "tableS1_all_lead_loci.csv")
    specificity = pd.read_csv(TABLES / "table3_locus_specificity_summary.csv")
    comparisons = pd.read_csv(DATA / "comparator_effect_comparisons.csv")
    effects = pd.read_csv(DATA / "finngen_effect_matrix.csv")
    candidates = pd.read_csv(TABLES / "table4_candidate_targets.csv")
    mr = pd.read_csv(DATA / "target_cis_mr_long.csv")
    mr_contrasts = pd.read_csv(DATA / "target_cis_mr_comparisons.csv")
    external = pd.read_csv(TABLES / "table5_external_replication.csv")
    trials = pd.read_csv(DATA / "clinicaltrials_stop_audit.csv")
    anchors = pd.read_csv(TABLES / "tableS6_pathway_anchors.csv")

    valid_comparisons = comparisons[comparisons["available"].fillna(False)].copy()
    relation_counts = (
        valid_comparisons["relation"].value_counts().to_dict()
    )
    tier_counts = specificity["tier"].value_counts().to_dict()
    external_matched = external[external["external_match"] == "exact_rsid"]
    primary_code = "G6_MIGRAINE"

    metrics = {
        "finngen": {
            "endpoints": int(len(endpoints)),
            "all_lead_loci": int(len(loci)),
            "primary_lead_loci": int(len(specificity)),
            "non_mhc_primary_lead_loci": int(
                (~specificity["mhc"].fillna(False)).sum()
            ),
            "comparator_contrasts": int(len(valid_comparisons)),
            "relation_counts": {
                str(key): int(value) for key, value in relation_counts.items()
            },
            "tier_counts": {str(key): int(value) for key, value in tier_counts.items()},
            "subtype_direction_consistency": direction_consistency(
                effects, "G6_MIGRAINE_WITH_AURA", "G6_MIGRAINE_NO_AURA"
            ),
            "triptan_direction_consistency": direction_consistency(
                effects, primary_code, "MIGRAINE_TRIPTAN"
            ),
        },
        "external": {
            "exact_rsid_matches": int(len(external_matched)),
            "direction_consistent": int(
                external_matched["direction_consistent"].fillna(False).sum()
            ),
        },
        "targets": {
            "annotated_protein_coding_nearest_genes": int(len(candidates)),
            "genes_with_cis_eqtl": int((candidates["n_mr_comparisons"] > 0).sum()),
            "mr_variant_outcome_rows": int(len(mr)),
            "mr_specificity_contrasts": int(len(mr_contrasts)),
            "eqtl_f_min": float(mr["eqtl_f"].min()),
            "eqtl_f_max": float(mr["eqtl_f"].max()),
            "minimum_specificity_unadjusted_p": float(
                mr_contrasts["delta_mr_p"].min()
            ),
            "minimum_specificity_fdr": float(
                mr_contrasts["delta_mr_fdr"].min()
            ),
            "nominal_mr_outcomes": int((mr["mr_p"] < 0.05).sum()),
            "nominal_primary_migraine_outcomes": int(
                (
                    (mr["phenocode"] == "G6_MIGRAINE")
                    & (mr["mr_p"] < 0.05)
                ).sum()
            ),
            "median_specificity_ci_width": float(
                (
                    mr_contrasts["delta_mr_ci_high"]
                    - mr_contrasts["delta_mr_ci_low"]
                ).median()
            ),
        },
        "trials": {
            "stopped_studies": int(len(trials)),
            "reason_counts": {
                str(key): int(value)
                for key, value in trials["reason_category"].value_counts().items()
            },
        },
        "pathway_anchors": {
            "n_genes": int(len(anchors)),
            "within_250kb_any_endpoint": int(
                anchors["within_250kb_any_endpoint"].sum()
            ),
            "within_250kb_primary_migraine": int(
                (anchors["n_primary_leads_within_250kb"] > 0).sum()
            ),
        },
    }

    (DATA / "publication_metrics.json").write_text(
        json.dumps(metrics, indent=2), encoding="utf-8"
    )
    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
