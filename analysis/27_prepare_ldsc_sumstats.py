from __future__ import annotations

import csv
import gzip
import json
import math
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
TABLES = ROOT / "tables"
LD_DIR = DATA / "ldsc"
WEIGHTS = DATA / "raw" / "ldsc_reference_v2" / "1000G_Phase3_weights_hm3_no_MHC"

ENDPOINTS = [
    "G6_MIGRAINE",
    "G6_HEADACHE",
    "M13_LOWBACKPAINORANDSCIATICA",
    "K11_IBS",
    "F5_DEPRESSIO",
    "F5_ALLANXIOUS",
    "PAIN",
]


def build_hm3_snps() -> set[str]:
    snps = set()
    for path in sorted(WEIGHTS.glob("weights.hm3_noMHC.*.l2.ldscore.gz")):
        tab = pd.read_csv(path, sep=r"\s+", compression="gzip", usecols=["SNP"])
        snps.update(tab["SNP"].astype(str))
    output = LD_DIR / "hm3_snplist.txt"
    output.write_text("\n".join(sorted(snps)) + "\n", encoding="utf-8")
    return snps


def write_ldsc_sumstats(
    code: str,
    total_n: int,
    snp_set: set[str],
) -> dict:
    source = DATA / "raw" / "finngen_r12" / f"finngen_R12_{code}.gz"
    output = LD_DIR / f"{code}.sumstats.gz"
    rows = []
    with gzip.open(source, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            aliases = [
                value.strip()
                for value in str(row.get("rsids", "")).split(",")
                if value.strip()
            ]
            snp = next((value for value in aliases if value in snp_set), None)
            if snp is None:
                continue
            if any(
                len(str(value)) != 1
                or str(value) not in {"A", "C", "G", "T"}
                for value in (row.get("ref"), row.get("alt"))
            ):
                continue
            try:
                beta = float(row["beta"])
                se = float(row["sebeta"])
            except (KeyError, TypeError, ValueError):
                continue
            if not math.isfinite(beta) or not math.isfinite(se) or se <= 0:
                continue
            rows.append(
                {
                    "SNP": snp,
                    "A1": row["alt"],
                    "A2": row["ref"],
                    "N": total_n,
                    "Z": beta / se,
                }
            )
    frame = pd.DataFrame(rows).drop_duplicates("SNP")
    frame.to_csv(
        output, sep="\t", index=False, compression="gzip"
    )
    return {
        "phenocode": code,
        "N": total_n,
        "matched_hm3_snps": int(len(frame)),
        "output": output.relative_to(ROOT).as_posix(),
    }


def main() -> None:
    LD_DIR.mkdir(parents=True, exist_ok=True)
    endpoints = pd.read_csv(TABLES / "table1_finngen_endpoints.csv")
    totals = {
        row["phenocode"]: int(row["num_cases"] + row["num_controls"])
        for _, row in endpoints.iterrows()
    }
    snp_set = build_hm3_snps()
    summaries = [
        write_ldsc_sumstats(code, totals[code], snp_set)
        for code in ENDPOINTS
    ]
    (DATA / "ldsc_sumstats_manifest.json").write_text(
        json.dumps(
            {
                "hm3_snps": len(snp_set),
                "files": summaries,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(json.dumps(summaries, indent=2))


if __name__ == "__main__":
    main()
