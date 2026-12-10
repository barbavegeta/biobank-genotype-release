import numpy as np
import pandas as pd

from biobank_release.qc import (
    Thresholds,
    apply_policy,
    concordance,
    genetic_sex,
    plate_rule_failure,
    plate_rule_replicate_and_control,
    plate_sex_discordance,
    rule_call_rate,
    rule_missing_self_reported_sex,
    rule_replicate_lower_call_rate,
    rule_sex_discordance,
    rule_tga,
)

T = Thresholds()


def test_call_rate_threshold_is_strictly_below_97():
    assert rule_call_rate(pd.Series([0.9699, 0.97, 0.99]), T).tolist() == [True, False, False]


def test_genetic_sex_from_f_and_autosomal_call_rate():
    f = pd.Series([0.05, 0.95, 0.65, 0.95, np.nan])
    acr = pd.Series([0.99, 0.99, 0.99, 0.96, 0.99])
    assert genetic_sex(f, acr, T).tolist() == ["Female", "Male", "Unknown", "Unknown", "Unknown"]


def test_missing_self_reported_sex():
    s = pd.Series(["Male", np.nan, "Prefer not to answer", "Intersex"])
    part = pd.Series([True, True, True, True])
    assert rule_missing_self_reported_sex(s, part).tolist() == [False, True, True, False]
    assert not rule_missing_self_reported_sex(pd.Series([np.nan]), pd.Series([False])).any()  # control


def test_sex_discordance_intersex_and_unknown():
    s = pd.Series(["Male", "Female", "Intersex", "Male", np.nan, "Female"])
    g = pd.Series(["Male", "Male", "Female", "Unknown", "Female", "Unknown"])
    part = pd.Series([True] * 6)
    # Intersex never discordant; Unknown genetic sex quarantined; missing handled by its own rule
    assert rule_sex_discordance(s, g, part).tolist() == [False, True, False, True, False, True]


def test_tga_range():
    assert rule_tga(pd.Series([0.69, 0.7, 1.3, 1.31, np.nan]), T).tolist() == [True, False, False, True, True]


def test_concordance_over_sites_called_in_both():
    a = np.array([0, 1, 2, -1, 2], dtype=np.int8)
    b = np.array([0, 2, 2, 1, -1], dtype=np.int8)
    assert concordance(a, b) == (3, 2, 2 / 3)


def test_plate_rule_needs_both_replicate_and_control_to_fail():
    p = pd.DataFrame({"replicate_concordance": [0.98, 0.98, 0.995], "control_concordance": [0.995, 0.98, 0.98]},
                     index=["P1", "P2", "P3"])
    assert plate_rule_replicate_and_control(p, T).tolist() == [False, True, False]


def _plate_df(n=96, plate="P1"):
    return pd.DataFrame({"plate": plate, "is_participant": True, "self_reported_sex": "Female",
                         "genetic_sex": "Female"}, index=range(n))


def test_plate_sex_discordance_denominator_and_threshold():
    df = _plate_df()
    df.loc[0:3, "genetic_sex"] = "Male"           # 4 discordant
    df.loc[90:95, "self_reported_sex"] = np.nan   # 6 missing: outside the denominator
    df.loc[89, "genetic_sex"] = "Unknown"         # outside the denominator
    df.loc[88, "self_reported_sex"] = "Intersex"  # in the denominator, never discordant
    g = plate_sex_discordance(df, T)
    assert g.loc["P1", "sex_evaluable"] == 89 and g.loc["P1", "sex_discordant"] == 4
    assert g.loc["P1", "fail_sex_discordance"]    # 4/89 = 4.5% > 4%
    df.loc[3, "genetic_sex"] = "Female"
    assert not plate_sex_discordance(df, T).loc["P1", "fail_sex_discordance"]  # 3/89 = 3.4%


def test_plate_failure_at_90_excluded():
    df = pd.DataFrame({"plate": ["P1"] * 96 + ["P2"] * 96})
    primary = pd.Series([True] * 90 + [False] * 6 + [True] * 89 + [False] * 7)
    assert plate_rule_failure(df, primary, T).to_dict() == {"P1": True, "P2": False}


def test_replicate_lower_call_rate_and_edge_tiebreak():
    df = pd.DataFrame({"plate": ["P1", "P1", "P2", "P2"], "participant_id": ["a", "a", "b", "b"],
                       "technical_replicate": True, "call_rate": [0.99, 0.98, 0.99, 0.99],
                       "edge": [True, False, False, True]})
    assert rule_replicate_lower_call_rate(df).tolist() == [False, True, False, True]


def test_apply_policy_end_to_end():
    n = 96
    df = pd.DataFrame({"plate": "P1", "well": [f"W{i}" for i in range(n)], "edge": False, "is_control": False,
                       "is_participant": True, "participant_id": [f"p{i}" for i in range(n)],
                       "technical_replicate": False, "call_rate": 0.995, "autosomal_call_rate": 0.995,
                       "x_f": 0.0, "tga_control_value": 1.0, "self_reported_sex": "Female"})
    df.loc[95, ["is_control", "is_participant", "participant_id", "self_reported_sex"]] = [True, False, "", np.nan]
    df.loc[0, "call_rate"] = 0.95
    df.loc[1, "tga_control_value"] = 0.5
    df.loc[2, "self_reported_sex"] = "Male"
    df.loc[[10, 11], "participant_id"] = "p10"
    df.loc[[10, 11], "technical_replicate"] = True
    df.loc[11, "call_rate"] = 0.994
    plates = pd.DataFrame({"replicate_concordance": [0.999], "control_concordance": [0.999]}, index=["P1"])
    out, pl = apply_policy(df, plates, T)
    ex = out.set_index("well")["exclusion_reasons"]
    assert ex["W0"] == "call_rate" and ex["W1"] == "tga" and ex["W2"] == "sex_discordance"
    assert ex["W95"] == "control" and ex["W11"] == "replicate_lower_call_rate" and ex["W10"] == ""
    assert not pl.loc["P1", "fail_sex_discordance"]   # 1/94 discordant
    assert out["excluded"].sum() == 5
