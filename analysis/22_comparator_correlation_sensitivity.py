from __future__ import annotations

import json
import math
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
TABLES = ROOT / "tables"
PRIMARY = "G6_MIGRAINE"
RHO_SCENARIOS = [0.0, 0.25, 0.50, 0.75, 0.95]


def bh_adjust(values: list[float]) -> list[float]:
    count = len(values)
    if not count:
        return []
    order = sorted(range(count), key=lambda index: values[index])
    adjusted = [1.0] * count
    running = 1.0
    for rank in range(count, 0, -1):
        index = order[rank - 1]
        running = min(running, values[index] * count / rank)
        adjusted[index] = min(1.0, running)
    return adjusted


def two_sided_p(z: float) -> float:
    if not math.isfinite(z):
        return 1.0
    return math.erfc(abs(z) / math.sqrt(2.0))


def classify_tier(
    mhc: bool,
    n_qualified: int,
    n_predominant: int,
    n_similar: int,
    n_opposite: int,
) -> str:
    fraction = n_predominant / n_qualified if n_qualified else float("nan")
    if mhc:
        return "MHC-excluded"
    if n_qualified >= 4 and n_predominant == n_qualified:
        return "Tier 1 (all qualified)"
    if n_qualified >= 4 and fraction >= 0.75 and n_opposite == 0:
        return "Tier 2 (>=75%)"
    if n_qualified >= 3 and fraction >= 0.60 and n_opposite == 0:
        return "Tier 3 (exploratory)"
    if n_similar > 0:
        return "Shared"
    return "Uncertain"


def build_scenario(
    comparisons: pd.DataFrame,
    leads: pd.DataFrame,
    rho_raw: float,
    scenario: str,
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    frame = comparisons.copy()
    # delta = abs(primary) - sign(primary) * comparator, which equals
    # sign(primary) * (primary - comparator). Since the multiplying sign is
    # squared when forming the variance, the covariance term uses rho_raw
    # directly and does not reverse sign for any beta-sign configuration.
    frame["rho_aligned"] = rho_raw
    frame["delta_var_adjusted"] = (
        frame["primary_se"] ** 2
        + frame["comparator_se"] ** 2
        - 2.0
        * frame["rho_aligned"]
        * frame["primary_se"]
        * frame["comparator_se"]
    )
    frame["delta_se_adjusted"] = frame["delta_var_adjusted"].map(
        lambda value: math.sqrt(value) if value > 0 else float("nan")
    )
    frame["delta_z_adjusted"] = (
        frame["delta"] / frame["delta_se_adjusted"]
    )
    frame["delta_p_adjusted"] = frame["delta_z_adjusted"].map(two_sided_p)
    valid = frame["delta_p_adjusted"].notna()
    frame["delta_fdr_adjusted"] = 1.0
    frame.loc[valid, "delta_fdr_adjusted"] = bh_adjust(
        frame.loc[valid, "delta_p_adjusted"].astype(float).tolist()
    )

    def relation(row: pd.Series) -> str:
        if not bool(row["available"]) or not math.isfinite(
            float(row["delta_p_adjusted"])
        ):
            return "missing"
        if not bool(row["power_qualified"]):
            return "power-limited"
        if row["delta_fdr_adjusted"] < 0.05 and row["delta"] > 0:
            return "migraine-predominant"
        if row["delta_fdr_adjusted"] < 0.05 and row["delta"] < 0:
            return "comparator-predominant"
        return "similar"

    frame["relation_adjusted"] = frame.apply(relation, axis=1)
    frame["scenario"] = scenario
    frame["rho_raw"] = rho_raw

    rows = []
    for _, lead in leads.iterrows():
        selected = frame[frame["lead_id"] == lead["lead_id"]]
        qualified = selected[selected["relation_adjusted"] != "power-limited"]
        n_qualified = len(qualified)
        n_predominant = int(
            (qualified["relation_adjusted"] == "migraine-predominant").sum()
        )
        n_similar = int(
            (qualified["relation_adjusted"] == "similar").sum()
        )
        n_opposite = int(
            (qualified["relation_adjusted"] == "comparator-predominant").sum()
        )
        rows.append(
            {
                "scenario": scenario,
                "rho_raw": rho_raw,
                "lead_id": lead["lead_id"],
                "mhc": bool(lead["mhc"]),
                "n_power_qualified": n_qualified,
                "n_migraine_predominant": n_predominant,
                "n_similar": n_similar,
                "n_comparator_predominant": n_opposite,
                "predominant_fraction": (
                    n_predominant / n_qualified if n_qualified else float("nan")
                ),
                "tier_adjusted": classify_tier(
                    bool(lead["mhc"]),
                    n_qualified,
                    n_predominant,
                    n_similar,
                    n_opposite,
                ),
            }
        )
    lead_summary = pd.DataFrame(rows)
    tier1 = int((lead_summary["tier_adjusted"] == "Tier 1 (all qualified)").sum())
    tier2 = int((lead_summary["tier_adjusted"] == "Tier 2 (>=75%)").sum())
    summary = {
        "scenario": scenario,
        "rho_raw": rho_raw,
        "migraine_predominant": int(
            (frame["relation_adjusted"] == "migraine-predominant").sum()
        ),
        "similar": int((frame["relation_adjusted"] == "similar").sum()),
        "comparator_predominant": int(
            (frame["relation_adjusted"] == "comparator-predominant").sum()
        ),
        "power_limited": int(
            (frame["relation_adjusted"] == "power-limited").sum()
        ),
        "tier1": tier1,
        "tier2": tier2,
        "tier1_or_tier2": tier1 + tier2,
        "tier3": int(
            (lead_summary["tier_adjusted"] == "Tier 3 (exploratory)").sum()
        ),
        "shared": int((lead_summary["tier_adjusted"] == "Shared").sum()),
        "uncertain": int((lead_summary["tier_adjusted"] == "Uncertain").sum()),
    }
    return frame, lead_summary, summary


def main() -> None:
    comparisons = pd.read_csv(DATA / "comparator_effect_comparisons.csv")
    comparisons = comparisons[comparisons["available"] == True].copy()
    leads = pd.read_csv(TABLES / "table3_locus_specificity_summary.csv")
    base_tiers = leads.set_index("lead_id")["tier"]

    scenario_frames = []
    lead_frames = []
    summary_rows = []
    for rho in RHO_SCENARIOS:
        frame, lead_summary, summary = build_scenario(
            comparisons,
            leads,
            rho,
            f"rho_{rho:.2f}",
        )
        scenario_frames.append(frame)
        lead_frames.append(lead_summary)
        baseline = set(
            base_tiers[
                base_tiers.isin(
                    ["Tier 1 (all qualified)", "Tier 2 (>=75%)"]
                )
            ].index
        )
        adjusted = set(
            lead_summary.loc[
                lead_summary["tier_adjusted"].isin(
                    ["Tier 1 (all qualified)", "Tier 2 (>=75%)"]
                ),
                "lead_id",
            ]
        )
        summary["tier12_retained_from_primary"] = len(baseline & adjusted)
        summary["tier12_lost_from_primary"] = len(baseline - adjusted)
        summary["tier12_added_vs_primary"] = len(adjusted - baseline)
        summary_rows.append(summary)

    comparison_output = pd.concat(scenario_frames, ignore_index=True)
    lead_output = pd.concat(lead_frames, ignore_index=True)
    summary_output = pd.DataFrame(summary_rows)

    comparison_output.to_csv(
        DATA / "comparator_correlation_sensitivity.csv", index=False
    )
    lead_output.to_csv(
        TABLES / "comparator_correlation_tiers.csv", index=False
    )
    summary_output.to_csv(
        TABLES / "tableS6_comparator_correlation_sensitivity.csv", index=False
    )
    (DATA / "comparator_correlation_sensitivity.json").write_text(
        json.dumps(
            {
                "method": (
                    "Sensitivity grid for the correlation between unaligned "
                    "migraine and comparator log-odds estimates. The direction-"
                    "aligned delta equals sign(primary_beta) times "
                    "(primary_beta - comparator_beta); the squared sign factor "
                    "is one, so every scenario uses rho_raw directly in "
                    "Var(delta)."
                ),
                "rho_scenarios": RHO_SCENARIOS,
                "summary": summary_rows,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(summary_output.to_string(index=False))


if __name__ == "__main__":
    main()
