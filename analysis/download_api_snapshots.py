from __future__ import annotations

import json
import urllib.parse
from pathlib import Path

from common import fetch_json, post_json


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OPENTARGETS = "https://api.platform.opentargets.org/api/v4/graphql"
CLINICALTRIALS = "https://clinicaltrials.gov/api/v2/studies"
GWAS = "https://www.ebi.ac.uk/gwas/rest/api/v2"
MIGRAINE_EFO = "MONDO_0005277"


def save_json(path: Path, payload) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, ensure_ascii=False, indent=2)
    print(path)


def download_open_targets() -> None:
    disease_query = """
    query {
      disease(efoId: "MONDO_0005277") {
        id
        name
        description
      }
    }
    """
    disease = post_json(OPENTARGETS, {"query": disease_query})
    save_json(RAW / "open_targets" / "disease_migraine.json", disease)

    targets = []
    expected = None
    page = 0
    while True:
        query = f"""
        query {{
          disease(efoId: "MONDO_0005277") {{
            associatedTargets(page: {{index: {page}, size: 500}}) {{
              count
              rows {{ target {{ id approvedSymbol approvedName }} score }}
            }}
          }}
        }}
        """
        response = post_json(OPENTARGETS, {"query": query})
        block = response["data"]["disease"]["associatedTargets"]
        expected = block["count"]
        targets.extend(block["rows"])
        print(f"Open Targets associated targets: {len(targets)}/{expected}")
        if len(targets) >= expected or not block["rows"]:
            break
        page += 1
    save_json(RAW / "open_targets" / "migraine_associated_targets.json", targets)

    drug_query = """
    query {
      disease(efoId: "MONDO_0005277") {
        drugAndClinicalCandidates {
          count
          rows {
            id
            maxClinicalStage
            drug {
              id
              name
              drugType
              maximumClinicalStage
            }
          }
        }
      }
    }
    """
    drugs = post_json(OPENTARGETS, {"query": drug_query})
    save_json(RAW / "open_targets" / "migraine_drug_candidates.json", drugs)


def download_gwas_catalog() -> None:
    studies = []
    page = 0
    while True:
        url = (
            f"{GWAS}/studies?diseaseTrait=Migraine&page={page}&size=100"
        )
        payload = fetch_json(url)
        studies.extend(payload.get("_embedded", {}).get("studies", []))
        page_info = payload.get("page", {})
        if page + 1 >= page_info.get("totalPages", 0):
            break
        page += 1
    save_json(RAW / "gwas_catalog" / "migraine_studies.json", studies)

    associations = []
    page = 0
    while True:
        url = (
            f"{GWAS}/associations?accession_id=GCST90000016"
            f"&page={page}&size=100"
        )
        payload = fetch_json(url)
        associations.extend(
            payload.get("_embedded", {}).get("associations", [])
        )
        page_info = payload.get("page", {})
        if page + 1 >= page_info.get("totalPages", 0):
            break
        page += 1
    save_json(
        RAW / "gwas_catalog" / "GCST90000016_associations.json",
        associations,
    )


def download_clinical_trials() -> None:
    studies = []
    token = None
    while True:
        params = {
            "query.cond": "Migraine",
            "filter.overallStatus": "TERMINATED|WITHDRAWN|SUSPENDED",
            "pageSize": "100",
        }
        if token:
            params["pageToken"] = token
        url = f"{CLINICALTRIALS}?{urllib.parse.urlencode(params)}"
        payload = fetch_json(url)
        studies.extend(payload.get("studies", []))
        token = payload.get("nextPageToken")
        print(f"ClinicalTrials.gov stopped studies: {len(studies)}")
        if not token:
            break
    save_json(
        RAW / "clinicaltrials_gov" / "migraine_stopped_studies.json",
        studies,
    )


def main() -> None:
    RAW.mkdir(parents=True, exist_ok=True)
    download_open_targets()
    download_gwas_catalog()
    download_clinical_trials()


if __name__ == "__main__":
    main()
