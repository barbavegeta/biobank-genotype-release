import pandas as pd

from biobank_release.qcscore import score


def test_score_separates_false_positives_from_plate_collateral():
    qc = pd.DataFrame({"barcode": list("abcdef"), "plate": ["P1"] * 3 + ["P2"] * 3, "is_participant": True,
                       "excluded": [True, True, False, True, False, True],
                       "exclusion_reasons": ["sex_discordance,plate_sex_discordance", "plate_sex_discordance", "",
                                             "call_rate", "", "control"]})
    truth = pd.DataFrame({"barcode": list("abcdef"), "problems": ["sex_mislabel", "", "", "", "", ""]})
    plates = pd.DataFrame({"plate": ["P1", "P2"]})
    table, s = score(qc, plates, truth, {"plates": {}})
    assert table.set_index("injected_problem").loc["sex_mislabel", "caught_by_expected_rule"] == 1
    assert s["clean_wells_excluded_by_sample_level_rule (false positives)"] == 1        # d: call_rate
    assert s["false_positives_by_rule"] == {"call_rate": 1}
    assert s["clean_wells_lost_to_plate_exclusions"]["P1"]["clean_wells_lost"] == 1     # b
