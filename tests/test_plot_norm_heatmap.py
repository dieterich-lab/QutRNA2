"""test_plot_norm_heatmap.py - coverage panels of the normalized heatmap

input:   a coverage table built in the test
output:  pytest assertions
usage:   pytest tests/test_plot_norm_heatmap.py
env:     pandas and matplotlib
"""
from argparse import Namespace

import matplotlib

matplotlib.use("Agg")
import pandas as pd
import plot_norm_heatmap as heatmap

# two blocks whose coverage differs a hundredfold
GROUPS = [("low", ["tRNA-A", "tRNA-B"]), ("high", ["tRNA-C", "tRNA-D"])]
COVERAGE = {"tRNA-A": 100, "tRNA-B": 200, "tRNA-C": 10000, "tRNA-D": 20000}


def draw(*, split):
    """Return the coverage axes of a figure laid out from GROUPS."""
    table = pd.DataFrame({"contig": list(COVERAGE),
                          "coverage1": list(COVERAGE.values()),
                          "coverage2": list(COVERAGE.values())})
    rows, _ = heatmap.layout(GROUPS, gap=int(split))
    spans = heatmap.spans(rows, split=split)
    _, _, bars = heatmap.panel(3, len(rows), list(COVERAGE), ["1", "2", "3"],
                               spans=spans)
    heatmap.coverage_bars(bars, spans, table, rows, ["WT", "KO"])
    return bars


def test_split_gives_one_coverage_axes_per_block():
    """Each block's bars set their own x range. A shared range would put the
    low block's bars at 1 per cent of the axes width."""
    bars = draw(split=True)
    assert len(bars) == 2
    low, high = (axes.get_xlim()[1] for axes in bars)
    assert 200 <= low < 1000
    assert high >= 20000


def test_split_blocks_hold_only_their_own_trnas():
    """The y tick labels of each coverage axes are its block's tRNAs."""
    bars = draw(split=True)
    assert [[tick.get_text() for tick in axes.get_yticklabels()]
            for axes in bars] == [["tRNA-A", "tRNA-B"], ["tRNA-C", "tRNA-D"]]


def test_without_split_one_axes_spans_every_row():
    """Grouped blocks keep one coverage axes and one x range."""
    bars = draw(split=False)
    assert len(bars) == 1
    assert bars[0].get_xlim()[1] >= 20000


def test_block_label_is_the_range_of_the_higher_bar():
    """A block label's range is the higher condition's median over its
    tRNAs. KO reads are five times WT's on every second tRNA."""
    wt = [50, 80, 120, 200, 300, 500, 800, 1300]
    ko = [n * 5 if i % 2 else n for i, n in enumerate(wt)]
    trnas = [f"tRNA-{i}" for i in range(len(wt))]
    table = pd.DataFrame({"contig": trnas,
                          "bases11": [f"{n},0,0,0" for n in wt],
                          "deletions11": 0,
                          "bases21": [f"{n},0,0,0" for n in ko],
                          "deletions21": 0})
    table = table.assign(coverage1=heatmap.coverage(table, 1),
                         coverage2=heatmap.coverage(table, 2))
    reads = dict(zip(trnas, map(max, wt, ko)))
    for label, block in heatmap.blocks(table, trnas,
                                       Namespace(coverage_split=True)):
        low, high = map(int, label.split(" ")[0].split("-"))
        assert low == min(reads[trna] for trna in block)
        assert high == max(reads[trna] for trna in block)


def test_gap_row_precedes_every_label_but_the_first():
    """layout(gap=1) puts one empty row before the second block's label."""
    rows, labels = heatmap.layout(GROUPS, gap=1)
    assert rows == [None, "tRNA-A", "tRNA-B", None, None, "tRNA-C", "tRNA-D"]
    assert labels == [(0, "low"), (4, "high")]
