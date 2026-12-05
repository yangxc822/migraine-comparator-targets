from __future__ import annotations

import json
import re
from collections import Counter
from pathlib import Path

import pandas as pd

from common import DATA, TABLES


RAW = DATA / "raw"


def classify_reason(reason: str) -> str:
    text = (reason or "").strip().lower()
    if not text:
        return "Missing reason"
    if re.search(r"(no|not)[^.]{0,25}safety|not related to safety|no safety concerns", text):
        if re.search(r"fund|sponsor|business|company|corporate|strategic|commercial", text):
            return "Funding or business"
        return "Other"
    if re.search(
        r"safety|adverse|liver|hepatic|transamin|\balt\b|\bast\b|toxicity|tolerab",
        text,
    ):
        return "Safety or toxicity"
    if re.search(r"efficacy|futility|lack of effect|no difference|failed|negative", text):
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


def target_mapping(intervention: str, title: str) -> tuple[str, str]:
    text = f"{intervention} {title}".lower()
    if "telcagepant" in text or "mk-0974" in text:
        return "CALCRL/RAMP1", "CGRP receptor antagonist"
    if "raseglurant" in text or "adx10059" in text:
        return "GRM5", "mGluR5 modulator"
    if "frovatriptan" in text or "frova" in text:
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
    records = []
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
        target, mechanism = target_mapping(intervention_text, title)
        records.append(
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
    frame = pd.DataFrame(records)
    frame.to_csv(DATA / "clinicaltrials_stop_audit.csv", index=False)

    summary = (
        frame.groupby("reason_category", dropna=False)
        .size()
        .reset_index(name="n")
        .sort_values(["n", "reason_category"], ascending=[False, True])
    )
    summary.to_csv(TABLES / "table4_trial_stop_summary.csv", index=False)

    safety = frame[frame["reason_category"] == "Safety or toxicity"].copy()
    safety.to_csv(TABLES / "tableS4_trial_safety_audit.csv", index=False)
    print(summary.to_string(index=False))
    print("\nSafety-toxicity records:")
    print(safety[["nct_id", "interventions", "target", "reason"]].to_string(index=False))


if __name__ == "__main__":
    main()
