from __future__ import annotations

import itertools
import json
import re
import subprocess
import sys
import sysconfig
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
TABLES = ROOT / "tables"
LDSC_DATA = DATA / "ldsc"
LDSC_SCRIPT_CANDIDATES = [
    Path(sysconfig.get_path("scripts", scheme="nt_user")) / "ldsc.py",
    Path(sysconfig.get_paths()["scripts"]) / "ldsc.py",
]
LDSC_SCRIPT = next(
    (path for path in LDSC_SCRIPT_CANDIDATES if path.exists()),
    LDSC_SCRIPT_CANDIDATES[0],
)
REF_LD = (
    DATA
    / "raw"
    / "ldsc_reference_v2"
    / "LDscore"
    / "LDscore."
)
WEIGHTS = (
    DATA
    / "raw"
    / "ldsc_reference_v2"
    / "1000G_Phase3_weights_hm3_no_MHC"
    / "weights.hm3_noMHC."
)

LABELS = {
    "G6_MIGRAINE": "Migraine",
    "G6_HEADACHE": "Other headache",
    "M13_LOWBACKPAINORANDSCIATICA": "Back pain",
    "K11_IBS": "Irritable bowel syndrome",
    "F5_DEPRESSIO": "Depression",
    "F5_ALLANXIOUS": "Anxiety",
    "PAIN": "Broad pain",
}


def parse_log(path: Path) -> dict:
    text = path.read_text(encoding="utf-8", errors="replace")
    correlation = re.search(
        r"Genetic Correlation:\s+([-0-9.]+)\s+\(([0-9.]+)\).*?"
        r"Z-score:\s+([-0-9.]+).*?P:\s+([0-9.eE+-]+)",
        text,
        flags=re.DOTALL,
    )
    h2_matches = re.findall(
        r"Total Observed scale h2:\s+([-0-9.]+)\s+\(([0-9.]+)\)",
        text,
    )
    if not correlation or len(h2_matches) < 2:
        raise RuntimeError(f"Could not parse LDSC log: {path}")
    return {
        "rg": float(correlation.group(1)),
        "rg_se": float(correlation.group(2)),
        "rg_z": float(correlation.group(3)),
        "rg_p": float(correlation.group(4)),
        "h2_phenotype_1": float(h2_matches[0][0]),
        "h2_se_phenotype_1": float(h2_matches[0][1]),
        "h2_phenotype_2": float(h2_matches[1][0]),
        "h2_se_phenotype_2": float(h2_matches[1][1]),
    }


def main() -> None:
    if not LDSC_SCRIPT.exists():
        raise FileNotFoundError(LDSC_SCRIPT)
    for prefix in [REF_LD, WEIGHTS]:
        if not prefix.parent.exists():
            raise FileNotFoundError(prefix.parent)
    endpoints = list(LABELS)
    for code in endpoints:
        sumstats = LDSC_DATA / f"{code}.sumstats.gz"
        if not sumstats.exists():
            raise FileNotFoundError(sumstats)

    rows = []
    for code_1, code_2 in itertools.combinations(endpoints, 2):
        out_prefix = DATA / "ldsc" / f"rg_{code_1}__{code_2}"
        command = [
            sys.executable,
            str(LDSC_SCRIPT),
            "--rg",
            f"{LDSC_DATA / f'{code_1}.sumstats.gz'},"
            f"{LDSC_DATA / f'{code_2}.sumstats.gz'}",
            "--ref-ld-chr",
            str(REF_LD),
            "--w-ld-chr",
            str(WEIGHTS),
            "--out",
            str(out_prefix),
            "--n-blocks",
            "200",
        ]
        result = subprocess.run(
            command,
            cwd=ROOT,
            capture_output=True,
            text=True,
            timeout=300,
        )
        log_path = Path(str(out_prefix) + ".log")
        if result.returncode != 0 or not log_path.exists():
            raise RuntimeError(
                f"LDSC failed for {code_1}, {code_2}: "
                f"{result.stdout[-1000:]} {result.stderr[-1000:]}"
            )
        parsed = parse_log(log_path)
        rows.append(
            {
                "phenotype_1": code_1,
                "phenotype_1_label": LABELS[code_1],
                "phenotype_2": code_2,
                "phenotype_2_label": LABELS[code_2],
                **parsed,
            }
        )
        print(
            code_1,
            code_2,
            parsed["rg"],
            parsed["rg_se"],
            flush=True,
        )

    detail = pd.DataFrame(rows)
    detail.to_csv(DATA / "ldsc_genetic_correlations.csv", index=False)
    detail.to_csv(TABLES / "tableS20_ldsc_genetic_correlations.csv", index=False)

    n = len(endpoints)
    index = {code: i for i, code in enumerate(endpoints)}
    rg = np.eye(n)
    se = np.zeros((n, n))
    h2 = {}
    for row in rows:
        i, j = index[row["phenotype_1"]], index[row["phenotype_2"]]
        rg[i, j] = rg[j, i] = row["rg"]
        se[i, j] = se[j, i] = row["rg_se"]
    for row in rows:
        h2[row["phenotype_1"]] = row["h2_phenotype_1"]
        h2[row["phenotype_2"]] = row["h2_phenotype_2"]
    pd.DataFrame(rg, index=endpoints, columns=endpoints).to_csv(
        DATA / "ldsc_genetic_correlation_matrix.csv"
    )
    summary = {
        "phenotypes": endpoints,
        "labels": LABELS,
        "pairs": len(rows),
        "rg_range": [float(detail["rg"].min()), float(detail["rg"].max())],
        "migraine_rg": detail[
            (detail["phenotype_1"] == "G6_MIGRAINE")
            | (detail["phenotype_2"] == "G6_MIGRAINE")
        ].to_dict(orient="records"),
        "heritability": h2,
    }
    (DATA / "ldsc_genetic_correlation_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
