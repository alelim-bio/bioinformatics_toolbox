import metagene_profile as mp
import numpy as np
import pandas as pd
import pytest

# Worked example from tutorials/Profile_plots.md:
# 1,000 nt transcript, 5' UTR 1-200, CDS 201-800, 3' UTR 801-1000.
TX = {"cds_start": 201, "cds_end": 800, "tx_length": 1000}


@pytest.mark.parametrize(
    ("position", "region", "fraction"),
    [
        (25, "5UTR", 24.5 / 200),
        (200, "5UTR", 199.5 / 200),
        (201, "CDS", 0.5 / 600),
        (750, "CDS", 549.5 / 600),
        (850, "3UTR", 49.5 / 200),
        (1000, "3UTR", 199.5 / 200),
    ],
)
def test_relative_position(position, region, fraction):
    got_region, got_fraction = mp.relative_position(position, **TX)
    assert got_region == region
    assert got_fraction == pytest.approx(fraction)
    assert 0 < got_fraction < 1


def test_position_outside_transcript():
    with pytest.raises(ValueError):
        mp.relative_position(1001, **TX)


def test_scale_sites_equal_widths():
    sites = pd.DataFrame({"transcript_id": ["g1"] * 3, "position": [25, 500, 925]})
    regions = pd.DataFrame(
        {
            "transcript_id": ["g1"],
            "tx_length": [1000],
            **{k: [v] for k, v in TX.items() if k != "tx_length"},
        }
    )
    scaled = mp.scale_sites(sites, regions, mp.region_widths(regions, "equal"))
    assert list(scaled["region"]) == ["5UTR", "CDS", "3UTR"]
    np.testing.assert_allclose(scaled["metagene"], [24.5 / 200, 1 + 299.5 / 600, 2 + 124.5 / 200])


def test_median_widths_and_bin_edges():
    regions = pd.DataFrame(
        {
            "transcript_id": ["a", "b"],
            "tx_length": [1000, 1600],
            "cds_start": [101, 201],
            "cds_end": [700, 1400],
        }
    )
    widths = mp.region_widths(regions, "median")
    # median 5' UTR 150, CDS 900, 3' UTR 250
    assert widths == pytest.approx({"5UTR": 150 / 900, "CDS": 1.0, "3UTR": 250 / 900})
    edges = mp.bin_edges(widths, bins_per_cds=30)
    assert edges[0] == 0
    assert edges[-1] == pytest.approx(sum(widths.values()))
    for boundary in (widths["5UTR"], widths["5UTR"] + 1):
        assert np.isclose(edges, boundary).any()
