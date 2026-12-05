from __future__ import annotations

import json
import math
import re
import time
from pathlib import Path

import pandas as pd
import requests
from openpyxl import load_workbook

from common import bh_adjust, normal_two_sided_p


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
TABLES = ROOT / "tables"
WORKBOOK = (
    DATA
    / "raw"
    / "gwas_catalog"
    / "Hautakangas_2022_SupplementaryTables.xlsx"
)


def read_sheet(workbook, sheet_name: str, header_row: int) -> pd.DataFrame:
    worksheet = workbook[sheet_name]
    header = list(
        worksheet.iter_rows(
            min_row=header_row, max_row=header_row, values_only=True
        )
    )[0]
    rows = list(
        worksheet.iter_rows(min_row=header_row + 1, values_only=True)
    )
    return pd.DataFrame(rows, columns=header)


def parse_region(value: object) -> tuple[int, int] | None:
    if not isinstance(value, str):
        return None
    match = re.search(r":([0-9]+)-([0-9]+)$", value.replace(",", ""))
    if not match:
        return None
    return int(match.group(1)), int(match.group(2))


def lift_position(chrom: str, position: int) -> int | None:
    cache_path = DATA / "liftover_grch38_to_grch37.json"
    cache = (
        json.loads(cache_path.read_text(encoding="utf-8"))
        if cache_path.exists()
        else {}
    )
    key = f"{chrom}:{position}"
    if key in cache:
        return cache[key]
    url = (
        "https://rest.ensembl.org/map/human/GRCh38/"
        f"{chrom}:{position}..{position}/GRCh37"
    )
    response = requests.get(
        url,
        params={"content-type": "application/json"},
        timeout=60,
    )
    response.raise_for_status()
    mappings = response.json().get("mappings", [])
    mapped = int(mappings[0]["mapped"]["start"]) if mappings else None
    cache[key] = mapped
    cache_path.write_text(json.dumps(cache, indent=2), encoding="utf-8")
    time.sleep(0.12)
    return mapped


def map_hautakangas_locus(
    lead: pd.Series,
    haut_leads: pd.DataFrame,
    regions: pd.DataFrame,
) -> dict:
    position_37 = lift_position(str(lead["chrom"]), int(lead["lead_pos"]))
    ids = {
        value.strip()
        for value in str(lead["rsids"]).split(",")
        if value.strip()
    }
    exact = haut_leads[haut_leads["Rsid"].isin(ids)]
    if len(exact):
        row = exact.iloc[0]
        return {
            "mapping_type": "exact_rsid",
            "mapped_distance_bp_grch37": 0,
            "hautakangas_locus_id": row["Locus ID"],
            "hautakangas_rsid": row["Rsid"],
            "hautakangas_effect_allele": row["Effect allele"],
            "hautakangas_other_allele": row["Other allele"],
            "hautakangas_beta": float(row["Beta"]),
            "hautakangas_se": float(row["SE"]),
        }

    candidate = pd.DataFrame()
    if position_37 is not None:
        same_chr = regions[
            regions["Chromosome"].astype(str) == str(lead["chrom"])
        ].copy()
        bounds = same_chr["Locus region"].map(parse_region)
        keep = bounds.map(
            lambda value: (
                value is not None
                and value[0] <= position_37 <= value[1]
            )
        )
        candidate = same_chr[keep]
        if candidate.empty:
            same_chr["distance"] = (
                same_chr["Position GRCh37"].astype(float) - position_37
            ).abs()
            candidate = same_chr[same_chr["distance"] <= 500_000].sort_values(
                "distance"
            ).head(1)
        else:
            candidate = candidate.assign(distance=0)
    if candidate.empty:
        return {
            "mapping_type": "unmapped",
            "mapped_distance_bp_grch37": None,
            "hautakangas_locus_id": "",
            "hautakangas_rsid": "",
            "hautakangas_effect_allele": "",
            "hautakangas_other_allele": "",
            "hautakangas_beta": None,
            "hautakangas_se": None,
        }

    selected = candidate.iloc[0]
    effect = haut_leads[haut_leads["Rsid"] == selected["Rsid"]]
    if effect.empty:
        return {
            "mapping_type": "region_without_effect",
            "mapped_distance_bp_grch37": int(selected["distance"]),
            "hautakangas_locus_id": selected["Locus ID"],
            "hautakangas_rsid": selected["Rsid"],
            "hautakangas_effect_allele": "",
            "hautakangas_other_allele": "",
            "hautakangas_beta": None,
            "hautakangas_se": None,
        }
    row = effect.iloc[0]
    return {
        "mapping_type": (
            "published_region" if int(selected["distance"]) == 0
            else "nearest_within_500kb"
        ),
        "mapped_distance_bp_grch37": int(selected["distance"]),
        "hautakangas_locus_id": row["Locus ID"],
        "hautakangas_rsid": row["Rsid"],
        "hautakangas_effect_allele": row["Effect allele"],
        "hautakangas_other_allele": row["Other allele"],
        "hautakangas_beta": float(row["Beta"]),
        "hautakangas_se": float(row["SE"]),
    }


def classify_tiers(leads: pd.DataFrame, contrasts: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, lead in leads.iterrows():
        block = contrasts[contrasts["lead_id"] == lead["lead_id"]]
        qualified = block[
            block["relation"].isin(
                ["migraine-predominant", "similar", "comparator-predominant"]
            )
        ]
        n_qualified = len(qualified)
        n_predominant = int(
            (qualified["relation"] == "migraine-predominant").sum()
        )
        n_similar = int((qualified["relation"] == "similar").sum())
        n_comparator = int(
            (qualified["relation"] == "comparator-predominant").sum()
        )
        fraction = n_predominant / n_qualified if n_qualified else math.nan
        if bool(lead["mhc"]):
            tier = "MHC-excluded"
        elif n_qualified >= 4 and n_predominant == n_qualified:
            tier = "Tier 1"
        elif n_qualified >= 4 and fraction >= 0.75 and n_comparator == 0:
            tier = "Tier 2"
        elif n_qualified >= 3 and fraction >= 0.60 and n_comparator == 0:
            tier = "Tier 3"
        elif n_similar > 0:
            tier = "Shared"
        else:
            tier = "Uncertain"
        rows.append(
            {
                **lead.to_dict(),
                "n_power_qualified": n_qualified,
                "n_migraine_predominant": n_predominant,
                "n_similar": n_similar,
                "n_comparator_predominant": n_comparator,
                "predominant_fraction": fraction,
                "tier_hautakangas_beta": tier,
            }
        )
    return pd.DataFrame(rows)


def run_sensitivity(
    comparisons: pd.DataFrame,
    mapping: pd.DataFrame,
    leads: pd.DataFrame,
    exact_only: bool,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    work = comparisons.merge(
        mapping[
            [
                "lead_id",
                "mapping_type",
                "hautakangas_locus_id",
                "hautakangas_rsid",
                "hautakangas_effect_allele",
                "hautakangas_other_allele",
                "hautakangas_beta",
                "hautakangas_se",
                "mapped_distance_bp_grch37",
            ]
        ],
        on="lead_id",
        how="left",
    )
    work = work[
        work["hautakangas_beta"].notna()
        & work["hautakangas_se"].notna()
        & work["available"].fillna(False).astype(bool)
    ].copy()
    if exact_only:
        work = work[work["mapping_type"] == "exact_rsid"].copy()
    direction = work["primary_beta"].map(lambda value: 1.0 if value >= 0 else -1.0)
    work["aligned_comparator_beta_haut"] = work["comparator_beta"] * direction
    work["delta_haut"] = (
        work["hautakangas_beta"].abs()
        - work["aligned_comparator_beta_haut"]
    )
    work["delta_se_haut"] = (
        work["hautakangas_se"] ** 2 + work["comparator_se"] ** 2
    ).map(math.sqrt)
    work["delta_z_haut"] = work["delta_haut"] / work["delta_se_haut"]
    work["delta_p_haut"] = work["delta_z_haut"].map(normal_two_sided_p)
    work["delta_fdr_haut"] = bh_adjust(
        work["delta_p_haut"].fillna(1.0).tolist()
    )
    work["power_z_haut"] = (
        work["hautakangas_beta"].abs() / work["comparator_se"]
    )
    work["relation"] = "power-limited"
    work.loc[
        (work["power_z_haut"] >= 1.96)
        & (work["delta_fdr_haut"] < 0.05)
        & (work["delta_haut"] > 0),
        "relation",
    ] = "migraine-predominant"
    work.loc[
        (work["power_z_haut"] >= 1.96)
        & (work["delta_fdr_haut"] < 0.05)
        & (work["delta_haut"] < 0),
        "relation",
    ] = "comparator-predominant"
    work.loc[
        (work["power_z_haut"] >= 1.96)
        & ~work["relation"].isin(
            ["migraine-predominant", "comparator-predominant"]
        ),
        "relation",
    ] = "similar"
    lead_subset = leads[leads["lead_id"].isin(work["lead_id"])].copy()
    tiers = classify_tiers(lead_subset, work)
    return work, tiers


def main() -> None:
    workbook = load_workbook(WORKBOOK, read_only=True, data_only=True)
    haut_leads = read_sheet(
        workbook, "Supplementary Table 3a", header_row=4
    )
    regions = read_sheet(
        workbook, "Supplementary Table 13a", header_row=5
    )
    leads = pd.read_csv(TABLES / "table3_locus_specificity_summary.csv")
    comparisons = pd.read_csv(DATA / "comparator_effect_comparisons.csv")

    mapping_rows = []
    for _, lead in leads.iterrows():
        mapped = map_hautakangas_locus(lead, haut_leads, regions)
        mapping_rows.append({"lead_id": lead["lead_id"], **mapped})
    mapping = pd.DataFrame(mapping_rows)
    mapping.to_csv(TABLES / "tableS17_hautakangas_locus_mapping.csv", index=False)

    contrasts, tiers = run_sensitivity(
        comparisons, mapping, leads, exact_only=False
    )
    contrast_columns = [
        "lead_id",
        "chrom",
        "lead_pos",
        "nearest_genes",
        "mapping_type",
        "hautakangas_locus_id",
        "hautakangas_rsid",
        "hautakangas_beta",
        "hautakangas_se",
        "comparator",
        "comparator_label",
        "comparator_beta",
        "comparator_se",
        "aligned_comparator_beta_haut",
        "delta_haut",
        "delta_se_haut",
        "delta_p_haut",
        "delta_fdr_haut",
        "power_z_haut",
        "relation",
    ]
    contrasts[contrast_columns].to_csv(
        DATA / "hautakangas_beta_sensitivity_contrasts.csv", index=False
    )
    tiers.to_csv(
        TABLES / "tableS18_hautakangas_beta_sensitivity_tiers.csv", index=False
    )

    exact_contrasts, exact_tiers = run_sensitivity(
        comparisons, mapping, leads, exact_only=True
    )
    original = pd.read_csv(TABLES / "table3_locus_specificity_summary.csv")
    original_tier12 = set(
        original.loc[original["tier"].isin(["Tier 1 (all qualified)", "Tier 2 (>=75%)"]), "lead_id"]
    )
    mapped_lead_ids = set(
        mapping.loc[mapping["hautakangas_beta"].notna(), "lead_id"]
    )
    original_tier12_mapped = original_tier12 & mapped_lead_ids
    sensitivity_tier12 = set(
        tiers.loc[tiers["tier_hautakangas_beta"].isin(["Tier 1", "Tier 2"]), "lead_id"]
    )
    summary = {
        "mapped_leads": int(mapping["hautakangas_beta"].notna().sum()),
        "exact_rsid_mappings": int((mapping["mapping_type"] == "exact_rsid").sum()),
        "published_region_mappings": int(
            (mapping["mapping_type"] == "published_region").sum()
        ),
        "nearest_within_500kb_mappings": int(
            (mapping["mapping_type"] == "nearest_within_500kb").sum()
        ),
        "available_contrasts": int(len(contrasts)),
        "relation_counts": contrasts["relation"].value_counts().to_dict(),
        "tier_counts": tiers["tier_hautakangas_beta"].value_counts().to_dict(),
        "original_tier12_mapped": sorted(original_tier12_mapped),
        "original_tier12_retained": sorted(
            original_tier12_mapped & sensitivity_tier12
        ),
        "original_tier12_changed_tier": sorted(
            original_tier12_mapped - sensitivity_tier12
        ),
        "original_tier12_unmapped": sorted(original_tier12 - mapped_lead_ids),
        "new_tier12": sorted(sensitivity_tier12 - original_tier12_mapped),
        "exact_variant_sensitivity": {
            "available_contrasts": int(len(exact_contrasts)),
            "mapped_leads": int(exact_tiers["lead_id"].nunique()),
            "relation_counts": exact_contrasts["relation"].value_counts().to_dict(),
        },
        "interpretation_boundary": (
            "The full analysis substitutes published locus-level migraine "
            "effect magnitude from Hautakangas et al. while comparator effects "
            "remain FinnGen R12. It is not an allele-harmonised same-variant "
            "analysis for unmapped variants."
        ),
    }
    (DATA / "hautakangas_beta_sensitivity_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
