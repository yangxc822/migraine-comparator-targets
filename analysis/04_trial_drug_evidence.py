from __future__ import annotations

import json
import re
import sqlite3
from pathlib import Path

import pandas as pd

from common import DATA, TABLES


RAW = DATA / "raw"
CHEMBL_DB = DATA / "processed" / "chembl" / "chembl_37.db"


def classify_reason(reason: str) -> str:
    text = (reason or "").strip().lower()
    if not text:
        return "Missing reason"
    if re.search(
        r"(no|not)[^.]{0,25}safety|not related to safety|no safety concerns",
        text,
    ):
        if re.search(
            r"fund|sponsor|business|company|corporate|strategic|commercial",
            text,
        ):
            return "Funding or business"
        return "Other"
    if re.search(
        r"safety|adverse|liver|hepatic|transamin|\balt\b|\bast\b|toxicity|tolerab",
        text,
    ):
        return "Safety or toxicity"
    if re.search(
        r"efficacy|futility|lack of effect|no difference|failed|negative",
        text,
    ):
        return "Efficacy or futility"
    if re.search(r"enroll|recruit|accrual|participants", text):
        return "Enrollment"
    if re.search(
        r"fund|sponsor|business|company|corporate|insolven|strategic|commercial",
        text,
    ):
        return "Funding or business"
    if re.search(r"covid|pandemic", text):
        return "COVID-19"
    if re.search(
        r"logist|administrative|site|investigator|irb|approval|supply|device|redesign|design",
        text,
    ):
        return "Administrative or logistics"
    return "Other"


def trial_target_mapping(text: str) -> tuple[str, str]:
    lowered = text.lower()
    if "telcagepant" in lowered or "mk-0974" in lowered:
        return "CALCRL/RAMP1", "CGRP receptor antagonist"
    if "raseglurant" in lowered or "adx10059" in lowered:
        return "GRM5", "mGluR5 modulator"
    if "frovatriptan" in lowered or "frova" in lowered:
        return "HTR1B/HTR1D", "5-HT1B/1D agonist"
    return "", ""


def main() -> None:
    studies = json.loads(
        (
            RAW
            / "clinicaltrials_gov"
            / "migraine_stopped_studies.json"
        ).read_text(encoding="utf-8")
    )
    rows = []
    for study in studies:
        protocol = study.get("protocolSection", {})
        identification = protocol.get("identificationModule", {})
        status = protocol.get("statusModule", {})
        arms = protocol.get("armsInterventionsModule", {})
        interventions = arms.get("interventions", []) or []
        intervention_text = "; ".join(
            str(item.get("name", "")) for item in interventions if item.get("name")
        )
        title = str(identification.get("briefTitle", ""))
        reason = str(status.get("whyStopped") or "")
        target, mechanism = trial_target_mapping(
            f"{intervention_text} {title}"
        )
        rows.append(
            {
                "nct_id": identification.get("nctId", ""),
                "title": title,
                "status": status.get("overallStatus", ""),
                "reason": reason,
                "reason_category": classify_reason(reason),
                "interventions": intervention_text,
                "target": target,
                "mechanism": mechanism,
            }
        )
    trials = pd.DataFrame(rows)
    trials.to_csv(DATA / "clinicaltrials_stop_audit.csv", index=False)

    summary = (
        trials.groupby("reason_category")
        .size()
        .reset_index(name="count")
        .sort_values(["count", "reason_category"], ascending=[False, True])
    )
    summary["percent"] = summary["count"] / len(trials) * 100
    summary.to_csv(TABLES / "table4_trial_stop_summary.csv", index=False)

    safety = trials[trials["reason_category"] == "Safety or toxicity"].copy()
    safety.to_csv(TABLES / "tableS4_trial_safety_audit.csv", index=False)

    con = sqlite3.connect(CHEMBL_DB)
    con.row_factory = sqlite3.Row
    drug_terms = {
        "TELCAGEPANT": "CALCRL/RAMP1",
        "RASEGLURANT": "GRM5",
        "FROVATRIPTAN SUCCINATE": "HTR1B/HTR1D",
        "ELPETRIGINE": "CACNA1A",
        "TOPIRAMATE": "",
    }
    drug_rows = []
    for name in drug_terms:
        records = con.execute(
            """
            SELECT md.pref_name, md.chembl_id, md.max_phase,
                   td.pref_name AS target_name, dm.action_type,
                   dm.mechanism_of_action
            FROM molecule_dictionary md
            LEFT JOIN drug_mechanism dm ON dm.molregno = md.molregno
            LEFT JOIN target_dictionary td ON td.tid = dm.tid
            WHERE upper(md.pref_name) = ?
            """,
            (name,),
        ).fetchall()
        for record in records:
            drug_rows.append(
                {
                    **dict(record),
                    "expected_target": drug_terms[name],
                }
            )
    con.close()
    pd.DataFrame(drug_rows).to_csv(
        TABLES / "tableS5_chembl_drug_targets.csv", index=False
    )

    print(summary.to_string(index=False))
    print("\nSafety cases:")
    print(
        safety[
            ["nct_id", "interventions", "target", "mechanism", "reason"]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    main()
