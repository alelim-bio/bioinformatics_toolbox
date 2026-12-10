import numpy as np
import pandas as pd
import volcano_plot as vp


def test_classify_uses_log2_threshold():
    lfc = pd.Series([1.5, -1.5, 0.5, 3.0])
    padj = pd.Series([0.01, 0.01, 0.001, 0.2])
    assert list(vp.classify(lfc, padj, alpha=0.05, lfc_threshold=1.0)) == ["up", "down", "ns", "ns"]


def test_load_results_handles_na_and_zero(tmp_path):
    csv = tmp_path / "res.csv"
    pd.DataFrame(
        {
            "baseMean": [10, 20, 30, 40],
            "log2FoldChange": [2.0, -2.0, 0.1, np.nan],
            "padj": [0.0, 1e-10, np.nan, 0.5],
        },
        index=["g1", "g2", "g3", "g4"],
    ).to_csv(csv)
    df, n_na, n_zero = vp.load_results(csv, "log2FoldChange", "padj")
    assert (n_na, n_zero) == (2, 1)
    assert list(df.index) == ["g1", "g2"]
    assert df.loc["g1", "padj"] == 1e-10


def test_main_writes_figure(tmp_path):
    rng = np.random.default_rng(0)
    n = 500
    pd.DataFrame(
        {"log2FoldChange": rng.normal(0, 1.5, n), "padj": rng.uniform(0, 1, n) ** 3},
        index=[f"gene{i}" for i in range(n)],
    ).to_csv(tmp_path / "res.csv")
    out = tmp_path / "volcano.png"
    assert vp.main([str(tmp_path / "res.csv"), "-o", str(out), "--title", "KO vs WT"]) == 0
    assert out.stat().st_size > 10_000
