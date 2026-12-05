from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import pandas as pd
import requests


ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "tables"
DATA = ROOT / "data"
API = "https://api.platform.opentargets.org/api/v4/graphql"

STUDIES = {
    "FinnGen_R12": "FINNGEN_R12_G6_MIGRAINE",
    "Hautakangas_2022": "GCST90102553",
}

QUERY = """
query CredibleSets($studyIds: [String!]) {
  credibleSets(studyIds: $studyIds, page: {index: 0, size: 250}) {
    count
    rows {
      studyLocusId
      studyId
      studyType
      chromosome
      position
      region
      study { id traitFromSource }
      l2GPredictions {
        count
        rows {
          score
          target { id approvedSymbol approvedName biotype }
        }
      }
    }
  }
}
"""


def query_study(study_id: str) -> dict:
    response = requests.post(
        API,
        json={"query": QUERY, "variables": {"studyIds": [study_id]}},
        timeout=180,
    )
    response.raise_for_status()
    payload = response.json()
    if payload.get("errors"):
        raise RuntimeError(payload["errors"])
    return payload["data"]["credibleSets"]


def parse_region(value: object) -> tuple[int | None, int | None]:
    if not isinstance(value, str):
        return None, None
    match = re.search(r":([0-9]+)-([0-9]+)$", value)
    if not match:
        return None, None
    return int(match.group(1)), int(match.group(2))


def gene_tokens(value: object) -> set[str]:
    return {
        token.strip().upper()
        for token in str(value).split(",")
        if token.strip() and token.strip().lower() != "nan"
    }


def choose_set(row: dict, lead: pd.Series) -> tuple[bool, int]:
    if str(row.get("chromosome")) != str(lead["chrom"]):
        return False, 10**12
    start, stop = parse_region(row.get("region"))
    position = int(row.get("position") or 0)
    if start is not None and stop is not None and start <= int(lead["lead_pos"]) <= stop:
        return True, 0
    distance = abs(position - int(lead["lead_pos"]))
    return distance <= 250_000, distance


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--refresh", action="store_true")
    args = parser.parse_args()

    raw_dir = DATA / "l2g"
    raw_dir.mkdir(exist_ok=True)
    study_rows: dict[str, list[dict]] = {}
    for label, study_id in STUDIES.items():
        cache = raw_dir / f"{label}_credible_sets.json"
        if cache.exists() and not args.refresh:
            rows = json.loads(cache.read_text(encoding="utf-8"))
        else:
            result = query_study(study_id)
            rows = result["rows"]
            cache.write_text(json.dumps(rows, indent=2), encoding="utf-8")
        study_rows[label] = rows

    leads = pd.read_csv(TABLES / "table3_locus_specificity_summary.csv")
    lead_rows = []
    target_rows = []
    for _, lead in leads.iterrows():
        for study_label, rows in study_rows.items():
            matched = []
            for row in rows:
                keep, distance = choose_set(row, lead)
                if keep:
                    matched.append((distance, row))
            matched.sort(key=lambda item: item[0])
            predictions = []
            credible_set_ids = []
            if matched:
                best_distance = matched[0][0]
                near_sets = [
                    row for distance, row in matched
                    if distance == best_distance
                ]
            else:
                near_sets = []
            for row in near_sets:
                credible_set_ids.append(row["studyLocusId"])
                for prediction in row.get("l2GPredictions", {}).get("rows", []):
                    target = prediction.get("target") or {}
                    predictions.append(
                        {
                            "study": study_label,
                            "study_id": row["studyId"],
                            "study_locus_id": row["studyLocusId"],
                            "credible_set_region": row.get("region"),
                            "lead_id": lead["lead_id"],
                            "nearest_genes": lead["nearest_genes"],
                            "l2g_score": float(prediction["score"]),
                            "target_id": target.get("id"),
                            "target_symbol": target.get("approvedSymbol"),
                            "target_name": target.get("approvedName"),
                            "biotype": target.get("biotype"),
                            "nearest_gene_match": (
                                str(target.get("approvedSymbol", "")).upper()
                                in gene_tokens(lead["nearest_genes"])
                            ),
                        }
                    )
            predictions.sort(key=lambda item: item["l2g_score"], reverse=True)
            target_rows.extend(predictions)
            top = predictions[0] if predictions else {}
            lead_rows.append(
                {
                    "lead_id": lead["lead_id"],
                    "chrom": lead["chrom"],
                    "lead_pos": lead["lead_pos"],
                    "nearest_genes": lead["nearest_genes"],
                    "study": study_label,
                    "credible_sets_matched": len(credible_set_ids),
                    "study_locus_ids": ",".join(credible_set_ids),
                    "top_l2g_target": top.get("target_symbol", ""),
                    "top_l2g_score": top.get("l2g_score"),
                    "top_l2g_matches_nearest": top.get("nearest_gene_match"),
                }
            )

    detail = pd.DataFrame(target_rows)
    lead_l2g = pd.DataFrame(lead_rows)
    detail.to_csv(DATA / "l2g_opentargets_predictions.csv", index=False)
    lead_l2g.to_csv(TABLES / "tableS16_l2g_annotations.csv", index=False)

    summary = {}
    for study_label in STUDIES:
        block = lead_l2g[lead_l2g["study"] == study_label]
        mapped = block[block["credible_sets_matched"] > 0]
        summary[study_label] = {
            "study_id": STUDIES[study_label],
            "credible_sets_returned": len(study_rows[study_label]),
            "primary_leads_with_region_match": int(len(mapped)),
            "top_l2g_above_0_8": int((mapped["top_l2g_score"] >= 0.8).sum()),
            "top_l2g_above_0_5": int((mapped["top_l2g_score"] >= 0.5).sum()),
            "top_l2g_matches_nearest_gene": int(
                mapped["top_l2g_matches_nearest"].fillna(False).astype(bool).sum()
            ),
        }

    wide = lead_l2g.replace("", pd.NA).pivot_table(
        index="lead_id",
        columns="study",
        values=["credible_sets_matched", "top_l2g_target", "top_l2g_score"],
        aggfunc="first",
    )
    both = wide.dropna(subset=[("top_l2g_target", "FinnGen_R12"), ("top_l2g_target", "Hautakangas_2022")])
    summary["cross_study"] = {
        "leads_mapped_in_both": int(len(both)),
        "same_top_l2g_target": int(
            (
                both[("top_l2g_target", "FinnGen_R12")]
                == both[("top_l2g_target", "Hautakangas_2022")]
            ).sum()
        ),
    }
    (DATA / "l2g_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
