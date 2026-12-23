"""Year-and-replicate BLUE versus the unweighted plot mean."""

import pandas as pd

from genetics.phenotype.blue import genotype_blue, mean_and_blue_wide


def test_blue_recovers_year_shift_the_mean_misses():
    # G1 is observed only in the low year. G2 is observed in both years, which
    # identifies a +2 year effect. BLUE predicts G1 in the high year as well.
    rows = [
        ("G1", "2018", "R1", 10.0),
        ("G1", "2018", "R2", 10.0),
        ("G2", "2018", "R1", 20.0),
        ("G2", "2018", "R2", 20.0),
        ("G2", "2019", "R1", 22.0),
        ("G2", "2019", "R2", 22.0),
    ]
    plot = pd.DataFrame(rows, columns=["IID", "trial_year", "rep", "value"])
    plot["trait"] = "PH"
    blue = genotype_blue(plot)
    raw = plot.groupby("IID")["value"].mean()
    assert raw.loc["G1"] == 10.0
    assert abs(blue.loc["G1"] - 11.0) < 1e-6
    assert abs(blue.loc["G2"] - 21.0) < 1e-6


def test_wide_table_carries_mean_and_blue():
    plot = pd.DataFrame(
        {
            "IID": ["G1", "G1", "G2", "G2"],
            "trial_year": ["2018", "2019", "2018", "2019"],
            "rep": ["R1", "R1", "R1", "R1"],
            "trait": ["DTH", "DTH", "DTH", "DTH"],
            "value": [100, 110, 120, 130],
        }
    )
    wide = mean_and_blue_wide([plot])
    assert list(wide.columns) == ["FID", "IID", "DTH_mean", "DTH_blue"]
    assert set(wide["FID"]) == {0}
    g1 = wide.loc[wide["IID"] == "G1"].iloc[0]
    assert abs(g1["DTH_mean"] - 105.0) < 1e-6
    assert abs(g1["DTH_blue"] - 105.0) < 1e-6
