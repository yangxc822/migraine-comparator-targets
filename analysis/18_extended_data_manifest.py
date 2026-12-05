from __future__ import annotations

import hashlib
import json
from pathlib import Path

from common import DATA


ROOT = Path(__file__).resolve().parents[1]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024 * 16), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    relative_files = [
        "data/raw/gtex_v8/GTEx_v8_finemapping_CAVIAR.tar",
        "data/raw/1000G_integrated_call_samples_v3.20130502.ALL.panel",
        "data/raw/eqtl_catalogue_dataset_metadata_r7.tsv",
        "data/comparator_correlation_sensitivity.csv",
        "data/comparator_correlation_sensitivity.json",
        "tables/tableS13_comparator_correlation_tiers.csv",
        "tables/tableS14_comparator_correlation_summary.csv",
        "data/raw/eqtl_catalogue_gt_expr/QTD000171.credible_sets.tsv.gz",
        "data/raw/eqtl_catalogue_gt_expr/QTD000176.credible_sets.tsv.gz",
        "data/raw/eqtl_catalogue_gt_expr/QTD000186.credible_sets.tsv.gz",
        "data/raw/eqtl_catalogue_gt_expr/QTD000141.credible_sets.tsv.gz",
        "data/raw/eqtl_catalogue_gt_expr/QTD000286.credible_sets.tsv.gz",
        "data/raw/eqtl_catalogue_gt_expr/QTD000356.credible_sets.tsv.gz",
    ]
    relative_files.extend(
        str(path.relative_to(ROOT)).replace("\\", "/")
        for path in sorted(
            list((ROOT / "data" / "full_locus" / "inputs").glob("*.rds"))
            + list((ROOT / "data" / "full_locus" / "ld").glob("*.rds"))
            + [
                ROOT / "data" / "full_locus" / "results"
                / "full_locus_coloc_susie_pairs.csv",
                ROOT / "data" / "full_locus" / "results"
                / "full_locus_coloc_susie_summary.csv",
            ]
        )
    )
    rows = []
    for value in relative_files:
        path = ROOT / value
        rows.append(
            {
                "path": value,
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
        )
    payload = {
        "downloaded_at": "2026-12-04",
        "purpose": "tissue-wide eQTL and full-locus SuSiE colocalisation",
        "remote_sources": [
            {
                "name": "eQTL Catalogue GTEx v8 complete nominal associations",
                "base_url": (
                    "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/"
                    "sumstats/QTS000015/"
                ),
                "access": "GRCh38-region tabix queries",
            },
            {
                "name": "1000 Genomes 30x phased GRCh38 EUR LD",
                "base_url": (
                    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/"
                    "data_collections/1000G_2504_high_coverage/working/"
                    "20201028_3202_phased/"
                ),
                "access": "GRCh38-region tabix queries",
            },
        ],
        "files": rows,
        "total_bytes": sum(row["bytes"] for row in rows),
    }
    output = DATA / "extended_download_manifest.json"
    output.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
