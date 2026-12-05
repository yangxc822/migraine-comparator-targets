from __future__ import annotations

import concurrent.futures
import math
from pathlib import Path

import pandas as pd

from common import CACHE, DATA, TABLES, bh_adjust, fetch_cached_json, fetch_json, normal_two_sided_p, z_from_p


BASE = "https://r12.finngen.fi"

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

LABEL_SHORT = {
    "G6_HEADACHE": "Headache",
    "M13_LOWBACKPAINORANDSCIATICA": "Back pain",
    "K11_IBS": "IBS",
    "F5_DEPRESSIO": "Depression",
    "F5_ALLANXIOUS": "Anxiety",
    "PAIN": "Broad pain",
    "M13_FIBROMYALGIA": "Fibromyalgia",
    "MIGRAINE_TRIPTAN": "Triptan",
    "G6_MIGRAINE_WITH_AURA": "With aura",
    "G6_MIGRAINE_NO_AURA": "Without aura",
}


def get_phenotypes() -> pd.DataFrame:
    frame = pd.DataFrame(
        fetch_cached_json(f"{BASE}/api/phenos", "finngen_r12_phenos.json")
    )
    selected = frame[frame["phenocode"].isin(EFFECT_CODES)].copy()
    selected["label"] = selected["phenocode"].map(LABELS)
    selected["role"] = selected["phenocode"].apply(
        lambda code: "primary"
        if code == PRIMARY
        else "comparator"
        if code in PRIMARY_COMPARATORS
        else "sensitivity"
    )
    selected.to_csv(TABLES / "table1_finngen_endpoints.csv", index=False)
    return selected


def cluster_peaks(code: str, distance: int = 500_000) -> list[dict]:
    payload = fetch_cached_json(
        f"{BASE}/api/manhattan/pheno/{code}",
        f"manhattan_{code}.json",
    )
    candidates = [
        variant
        for variant in payload.get("unbinned_variants", [])
        if variant.get("peak")
        and isinstance(variant.get("pval"), (int, float))
        and variant["pval"] < 5e-8
    ]
    candidates.sort(key=lambda row: (str(row["chrom"]), int(row["pos"])))
    clusters: list[dict] = []
    for variant in candidates:
        chromosome = str(variant["chrom"])
        position = int(variant["pos"])
        if (
            clusters
            and clusters[-1]["chrom"] == chromosome
            and position - clusters[-1]["lead_pos"] <= distance
        ):
            clusters[-1]["cluster_end"] = position
            clusters[-1]["n_peak_variants"] += 1
            if variant["pval"] < clusters[-1]["pval"]:
                clusters[-1].update(
                    {
                        "lead_pos": position,
                        "ref": str(variant.get("ref", "")),
                        "alt": str(variant.get("alt", "")),
                        "rsids": str(variant.get("rsids", "")),
                        "nearest_genes": str(variant.get("nearest_genes", "")),
                        "pval": float(variant["pval"]),
                        "mlogp": float(variant.get("mlogp", 0.0)),
                        "beta": float(variant.get("beta", 0.0)),
                        "sebeta": float(variant.get("sebeta", 0.0)),
                        "af_alt": float(variant.get("af_alt", float("nan"))),
                    }
                )
        else:
            clusters.append(
                {
                    "phenocode": code,
                    "label": LABELS[code],
                    "chrom": chromosome,
                    "cluster_start": position,
                    "cluster_end": position,
                    "lead_pos": position,
                    "ref": str(variant.get("ref", "")),
                    "alt": str(variant.get("alt", "")),
                    "rsids": str(variant.get("rsids", "")),
                    "nearest_genes": str(variant.get("nearest_genes", "")),
                    "pval": float(variant["pval"]),
                    "mlogp": float(variant.get("mlogp", 0.0)),
                    "beta": float(variant.get("beta", 0.0)),
                    "sebeta": float(variant.get("sebeta", 0.0)),
                    "af_alt": float(variant.get("af_alt", float("nan"))),
                    "n_peak_variants": 1,
                    "mhc": chromosome == "6" and 25_000_000 <= position <= 34_000_000,
                }
            )
    return clusters


def credible_set_info(lead: dict) -> dict:
    chromosome = lead["chrom"]
    position = int(lead["lead_pos"])
    start = max(1, position - 1_500_000)
    stop = position + 1_500_000
    url = f"{BASE}/api/region/{PRIMARY}/{chromosome}:{start}-{stop}"
    cache_name = f"credible_{chromosome}_{position}.json"
    try:
        payload = fetch_cached_json(url, cache_name)
    except Exception:
        return {
            "credible_set_prob": float("nan"),
            "credible_set_type": "",
            "credible_region_start": start,
            "credible_region_stop": stop,
            "credible_set_count": 0,
        }

    candidates = []
    summaries = payload.get("region_summary", []) or []
    for summary in summaries:
        for credible_set in summary.get("credible_sets", []) or []:
            for variant in credible_set.get("lead_variants", []) or []:
                try:
                    distance = abs(int(variant.get("position", -10_000_000)) - position)
                    probability = float(variant.get("prob", float("nan")))
                except (TypeError, ValueError):
                    continue
                if distance <= 10_000:
                    candidates.append(
                        {
                            "prob": probability,
                            "type": str(credible_set.get("type", "")),
                            "start": int(credible_set.get("start", start)),
                            "stop": int(credible_set.get("end", stop)),
                        }
                    )
    if not candidates:
        return {
            "credible_set_prob": float("nan"),
            "credible_set_type": "",
            "credible_region_start": start,
            "credible_region_stop": stop,
            "credible_set_count": len(summaries),
        }
    best = max(candidates, key=lambda row: row["prob"])
    return {
        "credible_set_prob": best["prob"],
        "credible_set_type": best["type"],
        "credible_region_start": best["start"],
        "credible_region_stop": best["stop"],
        "credible_set_count": len(summaries),
    }


def model_se(self: dict, endpoint: dict) -> float:
    p_case = self.get("maf_case")
    p_control = self.get("maf_control")
    if p_case is None or p_control is None:
        af = self.get("af_alt", 0.05)
        p_case = p_control = af
    p_case = min(max(float(p_case), 1e-5), 1 - 1e-5)
    p_control = min(max(float(p_control), 1e-5), 1 - 1e-5)
    n_case = float(endpoint["num_cases"])
    n_control = float(endpoint["num_controls"])
    return math.sqrt(
        1.0 / (2.0 * n_case * p_case * (1.0 - p_case))
        + 1.0 / (2.0 * n_control * p_control * (1.0 - p_control))
    )


def variant_result(lead: dict, code: str, endpoint: dict) -> dict:
    variant = f"{lead['chrom']}-{lead['lead_pos']}-{lead['ref']}-{lead['alt']}"
    url = f"{BASE}/api/variant/{variant}/{code}"
    base = {
        "lead_id": lead["lead_id"],
        "chrom": lead["chrom"],
        "lead_pos": lead["lead_pos"],
        "ref": lead["ref"],
        "alt": lead["alt"],
        "rsids": lead["rsids"],
        "nearest_genes": lead["nearest_genes"],
        "phenocode": code,
        "label": LABELS[code],
        "short_label": LABEL_SHORT.get(code, "Migraine"),
        "mhc": lead["mhc"],
    }
    try:
        payload = fetch_json(url, retries=3, timeout=45)
        result = payload.get("results") or {}
    except Exception as error:
        return {
            **base,
            "available": False,
            "error": str(error),
            "beta": float("nan"),
            "pval": float("nan"),
            "se": float("nan"),
            "z": float("nan"),
        }

    beta = result.get("beta")
    pval = result.get("pval")
    mlogp = result.get("mlogp")
    if beta is None or pval is None:
        return {
            **base,
            "available": False,
            "error": "missing beta or p value",
            "beta": float("nan"),
            "pval": float("nan"),
            "se": float("nan"),
            "z": float("nan"),
        }
    beta = float(beta)
    pval = float(pval)
    z = z_from_p(pval, float(mlogp) if mlogp is not None else None)
    if z > 0 and abs(beta) > 1e-12:
        se = abs(beta) / z
    else:
        se = model_se(result, endpoint)
        z = beta / se if se > 0 else float("nan")
    return {
        **base,
        "available": True,
        "error": "",
        "beta": beta,
        "pval": pval,
        "mlogp": float(mlogp) if mlogp is not None else float("nan"),
        "se": se,
        "z": z,
        "maf_case": result.get("maf_case"),
        "maf_control": result.get("maf_control"),
    }


def build_effect_matrix(primary_leads: list[dict], endpoints: pd.DataFrame) -> pd.DataFrame:
    endpoint_lookup = {
        row["phenocode"]: row.to_dict() for _, row in endpoints.iterrows()
    }
    jobs = [(lead, code) for lead in primary_leads for code in EFFECT_CODES]

    def worker(job):
        lead, code = job
        return variant_result(lead, code, endpoint_lookup[code])

    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as executor:
        rows = list(executor.map(worker, jobs))
    return pd.DataFrame(rows)


def compare_effects(effects: pd.DataFrame) -> pd.DataFrame:
    comparisons = []
    primary = effects[effects["phenocode"] == PRIMARY]
    for _, index_row in primary.iterrows():
        lead_id = index_row["lead_id"]
        if not index_row["available"] or not math.isfinite(float(index_row["se"])):
            continue
        for comparator in PRIMARY_COMPARATORS:
            other_rows = effects[
                (effects["lead_id"] == lead_id)
                & (effects["phenocode"] == comparator)
                & (effects["available"])
            ]
            if other_rows.empty:
                comparisons.append(
                    {
                        "lead_id": lead_id,
                        "comparator": comparator,
                        "comparator_label": LABEL_SHORT[comparator],
                        "available": False,
                        "relation": "missing",
                    }
                )
                continue
            other = other_rows.iloc[0]
            if not math.isfinite(float(other["se"])) or float(other["se"]) <= 0:
                comparisons.append(
                    {
                        "lead_id": lead_id,
                        "comparator": comparator,
                        "comparator_label": LABEL_SHORT[comparator],
                        "available": False,
                        "relation": "invalid_se",
                    }
                )
                continue
            primary_beta = float(index_row["beta"])
            primary_se = float(index_row["se"])
            comparator_beta = float(other["beta"])
            comparator_se = float(other["se"])
            direction = 1.0 if primary_beta >= 0 else -1.0
            aligned_comparator = comparator_beta * direction
            delta = abs(primary_beta) - aligned_comparator
            delta_se = math.sqrt(primary_se**2 + comparator_se**2)
            delta_z = delta / delta_se if delta_se > 0 else float("nan")
            delta_p = normal_two_sided_p(delta_z)
            power_z = abs(primary_beta) / comparator_se if comparator_se > 0 else 0
            comparisons.append(
                {
                    "lead_id": lead_id,
                    "chrom": index_row["chrom"],
                    "lead_pos": index_row["lead_pos"],
                    "rsids": index_row["rsids"],
                    "nearest_genes": index_row["nearest_genes"],
                    "mhc": index_row["mhc"],
                    "primary_beta": primary_beta,
                    "primary_se": primary_se,
                    "comparator": comparator,
                    "comparator_label": LABEL_SHORT[comparator],
                    "comparator_beta": comparator_beta,
                    "comparator_se": comparator_se,
                    "aligned_comparator_beta": aligned_comparator,
                    "delta": delta,
                    "delta_ci_low": delta - 1.96 * delta_se,
                    "delta_ci_high": delta + 1.96 * delta_se,
                    "delta_z": delta_z,
                    "delta_p": delta_p,
                    "power_z_for_primary_effect": power_z,
                    "power_qualified": power_z >= 1.96,
                    "available": True,
                }
            )
    frame = pd.DataFrame(comparisons)
    valid_mask = frame["available"].fillna(False).astype(bool)
    adjusted = bh_adjust(
        [float(value) if math.isfinite(float(value)) else 1.0 for value in frame.loc[valid_mask, "delta_p"]]
    )
    frame["delta_fdr"] = 1.0
    frame.loc[valid_mask, "delta_fdr"] = adjusted

    def relation(row):
        if not bool(row.get("available", False)):
            return "missing"
        if not bool(row.get("power_qualified", False)):
            return "power-limited"
        if row["delta_fdr"] < 0.05 and row["delta"] > 0:
            return "migraine-predominant"
        if row["delta_fdr"] < 0.05 and row["delta"] < 0:
            return "comparator-predominant"
        return "similar"

    frame["relation"] = frame.apply(relation, axis=1)
    return frame


def summarise_primary(leads: list[dict], comparisons: pd.DataFrame) -> pd.DataFrame:
    summaries = []
    for lead in leads:
        rows = comparisons[comparisons["lead_id"] == lead["lead_id"]]
        qualified = rows[rows["relation"] != "power-limited"]
        n_qualified = int(len(qualified))
        n_predominant = int((qualified["relation"] == "migraine-predominant").sum())
        n_similar = int((qualified["relation"] == "similar").sum())
        n_opposite = int((qualified["relation"] == "comparator-predominant").sum())
        fraction = n_predominant / n_qualified if n_qualified else float("nan")
        if lead["mhc"]:
            tier = "MHC-excluded"
        elif n_qualified >= 4 and n_predominant == n_qualified:
            tier = "Tier 1 (all qualified)"
        elif n_qualified >= 4 and fraction >= 0.75 and n_opposite == 0:
            tier = "Tier 2 (>=75%)"
        elif n_qualified >= 3 and fraction >= 0.60 and n_opposite == 0:
            tier = "Tier 3 (exploratory)"
        elif n_similar > 0:
            tier = "Shared"
        else:
            tier = "Uncertain"
        summaries.append(
            {
                **lead,
                "n_power_qualified": n_qualified,
                "n_migraine_predominant": n_predominant,
                "n_similar": n_similar,
                "n_comparator_predominant": n_opposite,
                "predominant_fraction": fraction,
                "tier": tier,
            }
        )
    return pd.DataFrame(summaries)


def main() -> None:
    DATA.mkdir(exist_ok=True)
    TABLES.mkdir(exist_ok=True)
    endpoints = get_phenotypes()
    all_loci = []
    for code in EFFECT_CODES:
        all_loci.extend(cluster_peaks(code))
    loci_frame = pd.DataFrame(all_loci)
    loci_frame.to_csv(TABLES / "tableS1_all_lead_loci.csv", index=False)

    primary_leads = [
        row
        for row in all_loci
        if row["phenocode"] == PRIMARY
    ]
    primary_leads.sort(key=lambda row: row["pval"])
    for index, lead in enumerate(primary_leads, start=1):
        lead["lead_id"] = f"L{index:02d}"
        lead.update(credible_set_info(lead))

    primary_frame = pd.DataFrame(primary_leads)
    primary_frame.to_csv(TABLES / "table2_primary_lead_loci.csv", index=False)

    effects = build_effect_matrix(primary_leads, endpoints)
    effects.to_csv(DATA / "finngen_effect_matrix.csv", index=False)

    comparisons = compare_effects(effects)
    comparisons.to_csv(DATA / "comparator_effect_comparisons.csv", index=False)

    summaries = summarise_primary(primary_leads, comparisons)
    summaries.to_csv(TABLES / "table3_locus_specificity_summary.csv", index=False)

    print(
        f"Endpoints={len(endpoints)}; loci={len(loci_frame)}; "
        f"primary loci={len(primary_leads)}; variant-effect rows={len(effects)}"
    )
    print(summaries[["lead_id", "chrom", "lead_pos", "nearest_genes", "tier"]].to_string(index=False))


if __name__ == "__main__":
    main()
