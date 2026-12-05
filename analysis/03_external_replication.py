from __future__ import annotations

import csv
import gzip
import math

import pandas as pd

from common import DATA, TABLES


RAW = DATA / "raw"


def parse_location(value: str) -> tuple[str, int] | None:
    try:
        chromosome, position = str(value).split(":", 1)
        return chromosome, int(position)
    except (ValueError, AttributeError):
        return None


def main() -> None:
    leads = pd.read_csv(TABLES / "table3_locus_specificity_summary.csv")
    rs_to_leads: dict[str, list[dict]] = {}
    for row in leads.to_dict("records"):
        for rsid in str(row["rsids"]).split(","):
            rsid = rsid.strip()
            if rsid:
                rs_to_leads.setdefault(rsid, []).append(row)

    matched_rows: dict[str, dict] = {}
    external_path = RAW / "gwas_catalog" / "GCST90000016.h.tsv.gz"
    with gzip.open(external_path, "rt", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            rsid = row.get("rsid", "")
            if rsid in rs_to_leads:
                matched_rows[rsid] = row

    records = []
    for _, lead in leads.iterrows():
        rsids = {
            token.strip()
            for token in str(lead["rsids"]).split(",")
            if token.strip()
        }
        matched_rsid = next((rsid for rsid in rsids if rsid in matched_rows), None)
        match = matched_rows.get(matched_rsid) if matched_rsid else None
        if match is None:
            records.append(
                {
                    "lead_id": lead["lead_id"],
                    "rsids": lead["rsids"],
                    "nearest_genes": lead["nearest_genes"],
                    "tier": lead["tier"],
                    "external_match": "none",
                    "external_rsid": "",
                    "external_position": "",
                    "external_or": float("nan"),
                    "external_p": float("nan"),
                    "direction_consistent": None,
                }
            )
            continue
        ext_effect = str(match.get("effect_allele", ""))
        odds_ratio = float(match["odds_ratio"])
        ext_log_or = math.log(odds_ratio)
        if ext_effect == str(lead["alt"]):
            ext_beta = ext_log_or
        elif ext_effect == str(lead["ref"]):
            ext_beta = -ext_log_or
        else:
            ext_beta = float("nan")
        consistent = (
            math.isfinite(ext_beta) and ext_beta == 0 and float(lead["beta"]) == 0
        ) or (
            math.isfinite(ext_beta)
            and float(lead["beta"]) != 0
            and math.copysign(1.0, ext_beta) == math.copysign(1.0, float(lead["beta"]))
        )
        records.append(
            {
                "lead_id": lead["lead_id"],
                "rsids": lead["rsids"],
                "nearest_genes": lead["nearest_genes"],
                "tier": lead["tier"],
                "external_match": "exact_rsid",
                "external_rsid": matched_rsid,
                "external_position": f"{match['chromosome']}:{match['base_pair_location']}",
                "external_or": odds_ratio,
                "external_p": float(match["p_value"]),
                "external_effect_allele": ext_effect,
                "external_other_allele": str(match.get("other_allele", "")),
                "finn_gen_alt": lead["alt"],
                "direction_consistent": bool(consistent),
            }
        )
    result = pd.DataFrame(records)
    result["direction_consistent"] = result["direction_consistent"].astype(
        "boolean"
    )
    result.to_csv(TABLES / "table5_external_replication.csv", index=False)
    print(
        result.groupby("external_match").size().to_string(),
        "\n",
        result.groupby("tier")["direction_consistent"]
        .agg(["sum", "count"])
        .to_string(),
    )


if __name__ == "__main__":
    main()
