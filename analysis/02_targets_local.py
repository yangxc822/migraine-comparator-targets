from __future__ import annotations

import math
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd

from common import DATA, TABLES, bh_adjust, fetch_json, normal_two_sided_p, post_json


FINNGEN = "https://r12.finngen.fi"
OPEN_TARGETS = "https://api.platform.opentargets.org/api/v4/graphql"
GTEX = DATA / "processed" / "gtex"

PRIMARY = "G6_MIGRAINE"
PRIMARY_COMPARATORS = [
    "G6_HEADACHE",
    "M13_LOWBACKPAINORANDSCIATICA",
    "K11_IBS",
    "F5_DEPRESSIO",
    "F5_ALLANXIOUS",
    "PAIN",
]
SENSITIVITY = [
    "M13_FIBROMYALGIA",
    "MIGRAINE_TRIPTAN",
    "G6_MIGRAINE_WITH_AURA",
    "G6_MIGRAINE_NO_AURA",
]
EFFECT_CODES = [PRIMARY] + PRIMARY_COMPARATORS + SENSITIVITY
LABELS = {
    "G6_MIGRAINE": "Migraine",
    "G6_HEADACHE": "Other headache",
    "M13_LOWBACKPAINORANDSCIATICA": "Low back pain or sciatica",
    "K11_IBS": "Irritable bowel syndrome",
    "F5_DEPRESSIO": "Depression",
    "F5_ALLANXIOUS": "Anxiety disorder",
    "PAIN": "Broad pain",
    "M13_FIBROMYALGIA": "Fibromyalgia",
    "MIGRAINE_TRIPTAN": "Triptan-purchase migraine",
    "G6_MIGRAINE_WITH_AURA": "Migraine with aura",
    "G6_MIGRAINE_NO_AURA": "Migraine without aura",
}


def clean_gene_tokens(value: str) -> list[str]:
    prefixes = (
        "RP",
        "LINC",
        "AC",
        "AL",
        "CTD",
        "MIR",
        "RNU",
        "H2B",
        "H3C",
        "H1-",
        "H4C",
        "HLA-",
    )
    return [
        token.strip()
        for token in str(value).split(",")
        if token.strip()
        and not token.strip().startswith(prefixes)
        and not token.strip().endswith("-AS")
    ]


def load_independent_eqtl() -> dict[str, pd.DataFrame]:
    result = {}
    for tissue, suffix in [
        ("Brain_Cortex", "Brain_Cortex.v8.independent_eqtls.txt.gz"),
        ("Whole_Blood", "Whole_Blood.v8.independent_eqtls.txt.gz"),
    ]:
        frame = pd.read_csv(GTEX / suffix, sep="\t")
        result[tissue] = frame
    return result


def parse_gtex_variant(variant_id: str) -> dict | None:
    match = re.match(r"^chr([^_]+)_([0-9]+)_([^_]+)_([^_]+)_b38$", variant_id)
    if not match:
        return None
    chromosome, position, ref, alt = match.groups()
    return {
        "chrom": chromosome,
        "pos": int(position),
        "ref": ref,
        "alt": alt,
        "finn_gen_id": f"{chromosome}-{position}-{ref}-{alt}",
    }


def choose_eqtl(
    frame: pd.DataFrame, target_id: str, lead: dict
) -> tuple[dict, dict] | None:
    block = frame[
        frame["gene_id"].astype(str).str.split(".").str[0].eq(target_id)
    ]
    candidates = []
    for row in block.to_dict("records"):
        parsed = parse_gtex_variant(str(row["variant_id"]))
        if not parsed or parsed["chrom"] != str(lead["chrom"]):
            continue
        distance = abs(parsed["pos"] - int(lead["lead_pos"]))
        if distance > 1_000_000:
            continue
        slope = float(row["slope"])
        slope_se = float(row["slope_se"])
        if slope == 0 or slope_se <= 0:
            continue
        candidates.append(
            (
                float(row["pval_nominal"]),
                -abs(slope / slope_se),
                distance,
                row,
                parsed,
            )
        )
    if not candidates:
        return None
    candidates.sort(key=lambda item: (item[0], item[1], item[2]))
    return candidates[0][3], candidates[0][4]


def open_targets_target(symbol: str) -> dict | None:
    search = post_json(
        OPEN_TARGETS,
        {
            "query": """
                query($symbol: String!) {
                  search(queryString: $symbol, entityNames: ["target"], page: {index: 0, size: 5}) {
                    hits { id name entity }
                  }
                }
            """,
            "variables": {"symbol": symbol},
        },
    )
    hits = search.get("data", {}).get("search", {}).get("hits", [])
    exact = [hit for hit in hits if hit.get("name", "").upper() == symbol.upper()]
    if not exact:
        return None
    target_id = exact[0]["id"]
    details = post_json(
        OPEN_TARGETS,
        {
            "query": """
                query($id: String!) {
                  target(ensemblId: $id) {
                    id
                    approvedSymbol
                    approvedName
                    biotype
                    tractability { modality label value }
                    safetyLiabilities { event }
                    drugAndClinicalCandidates { count }
                    evidences(efoIds: ["MONDO_0005277"]) { count }
                  }
                }
            """,
            "variables": {"id": target_id},
        },
    )
    target = details.get("data", {}).get("target")
    if not target:
        return None
    tractability = sorted(
        {
            f"{row.get('modality')}:{row.get('label')}"
            for row in target.get("tractability", []) or []
            if row.get("value") is True
        }
    )
    liabilities = sorted(
        {
            str(row.get("event"))
            for row in target.get("safetyLiabilities", []) or []
            if row.get("event")
        }
    )
    return {
        "target_id": target.get("id"),
        "approved_symbol": target.get("approvedSymbol"),
        "approved_name": target.get("approvedName"),
        "biotype": target.get("biotype"),
        "positive_tractability": "; ".join(tractability),
        "safety_liabilities": "; ".join(liabilities),
        "drug_candidate_count": int(
            (target.get("drugAndClinicalCandidates") or {}).get("count", 0)
        ),
        "migraine_evidence_count": int(
            (target.get("evidences") or {}).get("count", 0)
        ),
    }


def fetch_outcome(finn_gen_id: str, phenotype: str) -> dict | None:
    try:
        payload = fetch_json(
            f"{FINNGEN}/api/variant/{finn_gen_id}/{phenotype}",
            retries=3,
            timeout=30,
        )
    except Exception:
        return None
    result = payload.get("results") or {}
    if result.get("beta") is None or result.get("pval") is None:
        return None
    return {
        "beta": float(result["beta"]),
        "pval": float(result["pval"]),
    }


def single_variant_mr(
    gene: str,
    lead: dict,
    tissue: str,
    eqtl: dict,
    variant: dict,
    endpoints: pd.DataFrame,
) -> list[dict]:
    slope = float(eqtl["slope"])
    slope_se = float(eqtl["slope_se"])
    f_stat = (slope / slope_se) ** 2
    if f_stat <= 10:
        return []
    rows = []
    for _, endpoint in endpoints[
        endpoints["phenocode"].isin(EFFECT_CODES)
    ].iterrows():
        outcome = fetch_outcome(variant["finn_gen_id"], endpoint["phenocode"])
        if outcome is None:
            continue
        ratio = outcome["beta"] / slope
        ratio_se = math.sqrt(
            (float(eqtl["slope_se"]) / slope) ** 2
            + (outcome["beta"] * slope_se / slope**2) ** 2
        )
        rows.append(
            {
                "gene": gene,
                "lead_id": lead["lead_id"],
                "chrom": lead["chrom"],
                "lead_pos": lead["lead_pos"],
                "nearest_genes": lead["nearest_genes"],
                "lead_tier": lead["tier"],
                "credible_set_prob": lead.get("credible_set_prob"),
                "lead_af_alt": lead.get("af_alt"),
                "tissue": tissue,
                "eqtl_variant_id": eqtl["variant_id"],
                "eqtl_snp_id": "",
                "eqtl_position": variant["pos"],
                "eqtl_beta": slope,
                "eqtl_se": slope_se,
                "eqtl_p": float(eqtl["pval_nominal"]),
                "eqtl_f": f_stat,
                "phenocode": endpoint["phenocode"],
                "label": LABELS[endpoint["phenocode"]],
                "outcome_beta": outcome["beta"],
                "mr_beta": ratio,
                "mr_se": ratio_se,
                "mr_p": normal_two_sided_p(ratio / ratio_se if ratio_se > 0 else math.nan),
            }
        )
    return rows


def compare_mr(mr: pd.DataFrame) -> pd.DataFrame:
    if mr.empty:
        return mr
    rows = []
    for (gene, lead_id, tissue), block in mr.groupby(["gene", "lead_id", "tissue"]):
        primary = block[block["phenocode"] == PRIMARY]
        if primary.empty:
            continue
        primary = primary.iloc[0]
        primary_beta = float(primary["mr_beta"])
        primary_se = float(primary["mr_se"])
        if not math.isfinite(primary_beta) or not math.isfinite(primary_se):
            continue
        for comparator in PRIMARY_COMPARATORS:
            comparison = block[block["phenocode"] == comparator]
            if comparison.empty:
                continue
            row = comparison.iloc[0]
            direction = 1.0 if primary_beta >= 0 else -1.0
            aligned = float(row["mr_beta"]) * direction
            delta = abs(primary_beta) - aligned
            delta_se = math.sqrt(primary_se**2 + float(row["mr_se"]) ** 2)
            z = delta / delta_se if delta_se > 0 else math.nan
            rows.append(
                {
                    "gene": gene,
                    "lead_id": lead_id,
                    "tissue": tissue,
                    "eqtl_variant_id": primary["eqtl_variant_id"],
                    "eqtl_f": primary["eqtl_f"],
                    "mr_migraine": primary_beta,
                    "mr_migraine_se": primary_se,
                    "comparator": comparator,
                    "comparator_label": row["label"],
                    "delta_mr": delta,
                    "delta_mr_ci_low": delta - 1.96 * delta_se,
                    "delta_mr_ci_high": delta + 1.96 * delta_se,
                    "delta_mr_p": normal_two_sided_p(z),
                }
            )
    result = pd.DataFrame(rows)
    if result.empty:
        return result
    result["delta_mr_fdr"] = bh_adjust(result["delta_mr_p"].fillna(1.0).tolist())
    return result


def main() -> None:
    primary = pd.read_csv(TABLES / "table3_locus_specificity_summary.csv")
    primary = primary[
        (~primary["mhc"].fillna(False))
        & (primary["af_alt"] >= 0.05)
        & (primary["af_alt"] <= 0.95)
        & (primary["tier"].str.startswith("Tier"))
    ].copy()
    endpoints = pd.read_csv(TABLES / "table1_finngen_endpoints.csv")
    eqtl_frames = load_independent_eqtl()

    gene_map: dict[str, list[dict]] = defaultdict(list)
    for _, lead in primary.iterrows():
        for gene in clean_gene_tokens(lead["nearest_genes"]):
            gene_map[gene].append(lead.to_dict())

    target_rows = []
    mr_rows = []
    for symbol, leads in sorted(gene_map.items()):
        target = open_targets_target(symbol)
        if not target or target.get("biotype") != "protein_coding":
            continue
        found_tissues = []
        best_by_tissue: dict[str, tuple[dict, dict, dict]] = {}
        for tissue, frame in eqtl_frames.items():
            for lead in leads:
                chosen = choose_eqtl(frame, target["target_id"], lead)
                if chosen is None:
                    continue
                eqtl, parsed = chosen
                candidate = (eqtl, parsed, lead)
                if (
                    tissue not in best_by_tissue
                    or float(eqtl["pval_nominal"])
                    < float(best_by_tissue[tissue][0]["pval_nominal"])
                ):
                    best_by_tissue[tissue] = candidate
        for tissue, (eqtl, parsed, lead) in best_by_tissue.items():
            rows = single_variant_mr(symbol, lead, tissue, eqtl, parsed, endpoints)
            if rows:
                mr_rows.extend(rows)
                found_tissues.append(tissue)
        target_rows.append(
            {
                **target,
                "gene": symbol,
                "lead_ids": ",".join(sorted({lead["lead_id"] for lead in leads})),
                "eQTL_tissues": ",".join(sorted(found_tissues)),
                "max_lead_credible_prob": max(
                    float(lead.get("credible_set_prob", 0) or 0) for lead in leads
                ),
            }
        )

    mr = pd.DataFrame(mr_rows)
    mr.to_csv(DATA / "target_cis_mr_long.csv", index=False)
    mr_summary = compare_mr(mr)
    mr_summary.to_csv(DATA / "target_cis_mr_comparisons.csv", index=False)

    targets = pd.DataFrame(target_rows)
    if not targets.empty:
        summaries = []
        for gene, block in mr_summary.groupby("gene"):
            summaries.append(
                {
                    "gene": gene,
                    "n_mr_comparisons": len(block),
                    "n_mr_migraine_predominant": int(
                        ((block["delta_mr_fdr"] < 0.05) & (block["delta_mr"] > 0)).sum()
                    ),
                    "n_mr_similar": int(
                        ((block["delta_mr_fdr"] >= 0.05) | (block["delta_mr"] <= 0)).sum()
                    ),
                    "min_mr_delta_fdr": float(block["delta_mr_fdr"].min()),
                }
            )
        targets = targets.merge(pd.DataFrame(summaries), on="gene", how="left")
        targets[["n_mr_comparisons", "n_mr_migraine_predominant", "n_mr_similar"]] = (
            targets[
                [
                    "n_mr_comparisons",
                    "n_mr_migraine_predominant",
                    "n_mr_similar",
                ]
            ].fillna(0).astype(int)
        )
    targets.to_csv(TABLES / "table4_candidate_targets.csv", index=False)
    print(f"Candidate protein-coding nearest genes={len(targets)}; cis-MR rows={len(mr)}")
    if not targets.empty:
        print(
            targets[
                [
                    "gene",
                    "lead_ids",
                    "eQTL_tissues",
                    "n_mr_migraine_predominant",
                    "drug_candidate_count",
                    "migraine_evidence_count",
                ]
            ].to_string(index=False)
        )


if __name__ == "__main__":
    main()
