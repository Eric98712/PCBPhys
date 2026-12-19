"""Exercise the short example that readers can run from a clean checkout."""

import json
from math import isclose
from pathlib import Path
from xml.etree import ElementTree

from examples import compare_routes
from tools import readme_figure


def test_readme_example_works_outside_the_checkout(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    results = list(compare_routes.compare())
    assert [row["id"] for row in results] == ["wide", "slot", "tighter", "segmented", "wider"]
    assert [row["status"] for row in results] == ["ok", "abstain", "ok", "abstain", "ok"]
    lines = [compare_routes.describe(row) for row in results]
    assert "NEXT 8.225% -> 2.564% (lower)" in lines[0]
    assert "reference_gap on In1.Cu at (125, 76) mm" in lines[1]
    assert "load_reversal" in lines[3]
    root = Path(__file__).resolve().parents[1]
    for name in ("README.md", "README.en.md"):
        assert "\n".join(lines) in (root / name).read_text(encoding="utf-8")
    assert not list(tmp_path.iterdir())


def test_figure_tracks_four_port_samples():
    svg = readme_figure.render()
    assert readme_figure.FIGURE.read_bytes() == svg.encode("utf-8")
    chart = ElementTree.fromstring(svg)
    traces = chart.findall(".//{http://www.w3.org/2000/svg}polyline")
    assert [len(line.attrib["points"].split()) for line in traces] == [141, 141]
    for board in ("partial-4", "partial-4-wide"):
        model = readme_figure.next_percent(readme_figure.DATA / f"{board}.s4p")
        report = json.loads((readme_figure.DATA / f"{board}.json").read_bytes())
        assert isclose(max(model), 100 * report["metrics"]["next"]["peak_abs"], rel_tol=1e-14)
