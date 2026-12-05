from __future__ import annotations

import concurrent.futures
import json
import subprocess
import threading
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
MANIFEST = ROOT / "data" / "download_manifest.json"
CURL = r"C:\Windows\System32\curl.exe"


FINNGEN_CODES = [
    "G6_MIGRAINE",
    "G6_MIGRAINE_WITH_AURA",
    "G6_MIGRAINE_NO_AURA",
    "MIGRAINE_TRIPTAN",
    "G6_HEADACHE",
    "M13_LOWBACKPAINORANDSCIATICA",
    "K11_IBS",
    "M13_FIBROMYALGIA",
    "F5_DEPRESSIO",
    "F5_ALLANXIOUS",
    "PAIN",
]

FINNGEN_BASE = "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release"
GTEX_BASE = "https://storage.googleapis.com/adult-gtex"
GWAS_BASE = (
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
    "GCST90000001-GCST90001000/GCST90000016"
)
CHEMBL_BASE = "https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest"


tasks = []
for code in FINNGEN_CODES:
    code_dir = RAW / "finngen_r12"
    filename = f"finngen_R12_{code}.gz"
    tasks.append(
        {
            "name": filename,
            "url": f"{FINNGEN_BASE}/{filename}",
            "path": code_dir / filename,
        }
    )
    tasks.append(
        {
            "name": filename + ".tbi",
            "url": f"{FINNGEN_BASE}/{filename}.tbi",
            "path": code_dir / (filename + ".tbi"),
        }
    )

tasks.extend(
    [
        {
            "name": "GTEx_Analysis_v8_eQTL_EUR.tar",
            "url": f"{GTEX_BASE}/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL_EUR.tar",
            "path": RAW / "gtex_v8" / "GTEx_Analysis_v8_eQTL_EUR.tar",
        },
        {
            "name": "GTEx_Analysis_v8_eQTL_independent.tar",
            "url": f"{GTEX_BASE}/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL_independent.tar",
            "path": RAW / "gtex_v8" / "GTEx_Analysis_v8_eQTL_independent.tar",
        },
        {
            "name": "GTEx_Analysis_v8_eQTL_covariates.tar.gz",
            "url": f"{GTEX_BASE}/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL_covariates.tar.gz",
            "path": RAW / "gtex_v8" / "GTEx_Analysis_v8_eQTL_covariates.tar.gz",
        },
        {
            "name": "Brain-Cortex.nominal.allpairs.txt.gz",
            "url": f"{GTEX_BASE}/bulk-qtl/v8/editing-qtl/all_associations/Brain-Cortex.nominal.allpairs.txt.gz",
            "path": RAW / "gtex_v8" / "Brain-Cortex.nominal.allpairs.txt.gz",
        },
        {
            "name": "Whole-Blood.nominal.allpairs.txt.gz",
            "url": f"{GTEX_BASE}/bulk-qtl/v8/editing-qtl/all_associations/Whole-Blood.nominal.allpairs.txt.gz",
            "path": RAW / "gtex_v8" / "Whole-Blood.nominal.allpairs.txt.gz",
        },
        {
            "name": "README_eQTL_v8.txt",
            "url": f"{GTEX_BASE}/bulk-qtl/v8/single-tissue-cis-qtl/README_eQTL_v8.txt",
            "path": RAW / "gtex_v8" / "README_eQTL_v8.txt",
        },
        {
            "name": "GTEx_eQTL_description.tsv",
            "url": f"{GTEX_BASE}/bulk-qtl/v8/editing-qtl/all_associations/description.tsv",
            "path": RAW / "gtex_v8" / "GTEx_eQTL_description.tsv",
        },
        {
            "name": "GCST90000016_buildGRCh37.tsv",
            "url": f"{GWAS_BASE}/GCST90000016_buildGRCh37.tsv",
            "path": RAW / "gwas_catalog" / "GCST90000016_buildGRCh37.tsv",
        },
        {
            "name": "GCST90000016.h.tsv.gz",
            "url": f"{GWAS_BASE}/harmonised/GCST90000016.h.tsv.gz",
            "path": RAW / "gwas_catalog" / "GCST90000016.h.tsv.gz",
        },
        {
            "name": "GCST90000016.h.tsv.gz.tbi",
            "url": f"{GWAS_BASE}/harmonised/GCST90000016.h.tsv.gz.tbi",
            "path": RAW / "gwas_catalog" / "GCST90000016.h.tsv.gz.tbi",
        },
        {
            "name": "GCST90000016.h.tsv.gz-meta.yaml",
            "url": f"{GWAS_BASE}/harmonised/GCST90000016.h.tsv.gz-meta.yaml",
            "path": RAW / "gwas_catalog" / "GCST90000016.h.tsv.gz-meta.yaml",
        },
        {
            "name": "GCST90000016_buildGRCh37.tsv-meta.yaml",
            "url": f"{GWAS_BASE}/GCST90000016_buildGRCh37.tsv-meta.yaml",
            "path": RAW / "gwas_catalog" / "GCST90000016_buildGRCh37.tsv-meta.yaml",
        },
        {
            "name": "GCST90000016_README.txt",
            "url": f"{GWAS_BASE}/README.txt",
            "path": RAW / "gwas_catalog" / "GCST90000016_README.txt",
        },
        {
            "name": "GCST90000016_md5sum.txt",
            "url": f"{GWAS_BASE}/md5sum.txt",
            "path": RAW / "gwas_catalog" / "GCST90000016_md5sum.txt",
        },
        {
            "name": "chembl_37_sqlite.tar.gz",
            "url": f"{CHEMBL_BASE}/chembl_37_sqlite.tar.gz",
            "path": RAW / "chembl" / "chembl_37_sqlite.tar.gz",
        },
        {
            "name": "chembl_uniprot_mapping.txt",
            "url": f"{CHEMBL_BASE}/chembl_uniprot_mapping.txt",
            "path": RAW / "chembl" / "chembl_uniprot_mapping.txt",
        },
        {
            "name": "chembl_checksums.txt",
            "url": f"{CHEMBL_BASE}/checksums.txt",
            "path": RAW / "chembl" / "checksums.txt",
        },
        {
            "name": "chembl_README",
            "url": f"{CHEMBL_BASE}/README",
            "path": RAW / "chembl" / "README",
        },
        {
            "name": "chembl_LICENSE",
            "url": f"{CHEMBL_BASE}/LICENSE",
            "path": RAW / "chembl" / "LICENSE",
        },
        {
            "name": "chembl_REQUIRED.ATTRIBUTION",
            "url": f"{CHEMBL_BASE}/REQUIRED.ATTRIBUTION",
            "path": RAW / "chembl" / "REQUIRED.ATTRIBUTION",
        },
    ]
)


lock = threading.Lock()
progress = {}


def download(task: dict) -> dict:
    target = Path(task["path"])
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.exists() and target.stat().st_size > 0:
        status = "cached"
    else:
        temporary = target.with_suffix(target.suffix + ".part")
        command = [
            CURL,
            "-fL",
            "--retry",
            "5",
            "--retry-delay",
            "2",
            "--connect-timeout",
            "20",
            "--output",
            str(temporary),
            task["url"],
        ]
        result = subprocess.run(command, capture_output=True, text=True)
        if result.returncode != 0:
            raise RuntimeError(
                f"Download failed for {task['url']}: {result.stderr[-500:]}"
            )
        temporary.replace(target)
        status = "downloaded"
    record = {
        **task,
        "path": str(target),
        "bytes": target.stat().st_size,
        "status": status,
    }
    with lock:
        progress[task["name"]] = record
        print(f"[{len(progress):02d}/{len(tasks):02d}] {status}: {task['name']} ({record['bytes']:,} bytes)", flush=True)
    return record


def main() -> None:
    RAW.mkdir(parents=True, exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as executor:
        futures = [executor.submit(download, task) for task in tasks]
        results = []
        for future in concurrent.futures.as_completed(futures):
            results.append(future.result())
    results.sort(key=lambda row: row["name"])
    with MANIFEST.open("w", encoding="utf-8") as handle:
        json.dump(
            {
                "downloaded_at": "2026-12-04",
                "files": results,
                "total_bytes": sum(row["bytes"] for row in results),
            },
            handle,
            ensure_ascii=False,
            indent=2,
        )
    print(
        f"Complete: {len(results)} files, "
        f"{sum(row['bytes'] for row in results) / 1024**3:.2f} GiB"
    )


if __name__ == "__main__":
    main()
