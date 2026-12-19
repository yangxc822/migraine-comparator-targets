from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import requests


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
TABLES = ROOT / "tables"
API = "https://api.platform.opentargets.org/api/v4/graphql"

QUERY = """
query TargetCredibleSets($targetId: String!) {
  target(ensemblId: $targetId) {
    id
    approvedSymbol
    credibleSets(page: {index: 0, size: 250}) {
      count
      rows {
        studyLocusId
        studyId
        studyType
        chromosome
        position
        region
        study { id traitFromSource }
        colocalisation {
          count
          rows {
            h4
            h3
            clpp
            numberColocalisingVariants
            colocalisationMethod
            rightStudyType
            otherStudyLocus {
              studyId
              studyType
              study { traitFromSource }
            }
          }
        }
      }
    }
  }
}
"""


def query_target(target_id: str) -> dict:
    response = requests.post(
        API,
        json={"query": QUERY, "variables": {"targetId": target_id}},
        timeout=240,
    )
    response.raise_for_status()
    payload = response.json()
    if payload.get("errors"):
        raise RuntimeError(payload["errors"])
    return payload["data"]["target"]


def main() -> None:
    candidates = pd.read_csv(TABLES / "table4_candidate_targets.csv")
    raw_dir = DATA / "positive_control"
    raw_dir.mkdir(exist_ok=True)
    rows = []
    for _, candidate in candidates.iterrows():
        target_id = candidate["target_id"]
        symbol = candidate["gene"]
        cache = raw_dir / f"{symbol}_credible_sets.json"
        if cache.exists():
            target = json.loads(cache.read_text(encoding="utf-8"))
        else:
            target = query_target(target_id)
            cache.write_text(json.dumps(target, indent=2), encoding="utf-8")
        for credible_set in target["credibleSets"]["rows"]:
            for coloc in credible_set["colocalisation"]["rows"]:
                other = coloc.get("otherStudyLocus") or {}
                other_study = other.get("study") or {}
                trait = str(other_study.get("traitFromSource", ""))
                study_id = str(other.get("studyId", ""))
                migraine_context = (
                    "migraine" in trait.lower()
                    or "headache" in trait.lower()
                    or study_id.startswith("FINNGEN_R12_G6_MIGRAINE")
                    or study_id == "GCST90102553"
                )
                if not migraine_context:
                    continue
                rows.append(
                    {
                        "target_symbol": symbol,
                        "target_id": target_id,
                        "qtl_study_id": credible_set["studyId"],
                        "qtl_study_type": credible_set["studyType"],
                        "qtl_trait": credible_set["study"]["traitFromSource"],
                        "qtl_chrom": credible_set["chromosome"],
                        "qtl_position": credible_set["position"],
                        "qtl_region": credible_set["region"],
                        "outcome_study_id": study_id,
                        "outcome_study_type": other.get("studyType"),
                        "outcome_trait": trait,
                        "pp_h4": coloc.get("h4"),
                        "pp_h3": coloc.get("h3"),
                        "clpp": coloc.get("clpp"),
                        "n_colocalising_variants": coloc.get(
                            "numberColocalisingVariants"
                        ),
                        "method": coloc.get("colocalisationMethod"),
                    }
                )
    detail = pd.DataFrame(rows)
    detail.sort_values(
        ["pp_h4", "target_symbol"], ascending=[False, True], inplace=True
    )
    detail.to_csv(DATA / "opentargets_migraine_qtl_coloc_pairs.csv", index=False)
    positives = detail[detail["pp_h4"] >= 0.8].copy()
    positives = positives.sort_values("pp_h4", ascending=False)
    positives.drop_duplicates(
        subset=["target_symbol", "outcome_study_id"], keep="first"
    ).to_csv(TABLES / "tableS10_positive_qtl_coloc_examples.csv", index=False)
    summary = {
        "targets_queried": int(candidates["target_id"].nunique()),
        "migraine_context_pairs": int(len(detail)),
        "pp_h4_ge_0_8": int((detail["pp_h4"] >= 0.8).sum()),
        "unique_target_outcome_pairs_ge_0_8": int(
            positives[["target_symbol", "outcome_study_id"]]
            .drop_duplicates()
            .shape[0]
        ),
        "top_examples": positives.head(10).to_dict(orient="records"),
    }
    (DATA / "positive_control_coloc_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
