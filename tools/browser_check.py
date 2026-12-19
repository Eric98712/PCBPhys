"""Optional off-line browser QA for both bundled local HTML reports."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "artifacts"


def read(name):
    return json.loads((OUT / (name + ".json")).read_bytes())


def check(condition, message):
    if not condition:
        raise ValueError(message)


def run(chrome=None, screenshots=False):
    errors = []
    remote = []
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=chrome, headless=True)
        page = browser.new_page(viewport={"width": 1380, "height": 1050}, device_scale_factor=1)
        page.on("pageerror", lambda e: errors.append(str(e)))
        page.on(
            "request",
            lambda request: (
                remote.append(request.url) if request.url.startswith(("http:", "https:")) else None
            ),
        )

        def screenshot(name):
            if screenshots:
                page.screenshot(path=str(OUT / (name + ".png")), full_page=True)

        def check_viewport():
            for width in (320, 375, 400, 600, 768, 820, 1024, 1380):
                page.set_viewport_size({"width": width, "height": 1050})
                check(
                    page.evaluate("document.documentElement.scrollWidth - window.innerWidth") <= 0,
                    f"Viewport overflow at {width}px",
                )

        page.goto((OUT / "index.html").as_uri())
        check_viewport()
        screenshot("overview")
        references = read("return_sweep")["runs"]
        for anchor in page.locator("a").all():
            href = anchor.get_attribute("href")
            if href and not href.startswith("#"):
                check((OUT / href).is_file(), f"Missing link {href}")
        # Run actual browser click and change handlers for all 288 conditions.
        records = page.evaluate(
            """rows=>rows.flatMap(row=>[0,1,2,3].map(drive=>{
          const select=(name,v)=>document.querySelector("#"+name+" button[data-v='"+v+"']").click();
          select("drive",drive);select("width",row.neck_mm);select("thickness",row.top_copper_um);
          const contact=document.getElementById("contact");
          contact.value=row.contact;contact.dispatchEvent(new Event("change"));
          return ["remote","local"].map(id=>["","Interval","Sign","Worst","Budget"].map(suffix=>document.getElementById(id+suffix).textContent));
        }))""",
            references,
        )
        more = read("return_sweep")["refinements"]

        def outward(s, pair, digits):
            parts = s.removesuffix(" µV").strip("[]").replace("−", "-").split(", ")
            low, high = map(float, parts)
            return (
                0 <= pair[0] - low <= 10**-digits + 1e-10 and 0 <= high - pair[1] <= 10**-digits + 1e-10
            )

        for i, row in enumerate(references):
            ref = next(
                (x for x in more if x["coarse_enclosure_sha256"] == row["enclosure_sha256"]), None
            )
            w = ref["refined_worst_abs_uv"] if ref else row["worst_abs_uv"]
            limits = ref["refined_budgets"] if ref else row["budgets"]
            for j, source in enumerate(("power_only", "analog_only", "balanced", "opposed")):
                a, b = [(1, 0), (0, 1), (1, 1), (1, -1)][j]
                for k, name in enumerate(("remote", "local")):
                    v, interval, sign, worst, budget = records[i * 4 + j][k]
                    actual = float(v.replace("−", "-"))
                    expected = a * row["power_" + name + "_uv"] + b * row["analog_" + name + "_uv"]
                    pair = row["intervals_uv"][source][name]
                    target_sign = (
                        "正极性" if pair[0] > 0 else "负极性" if pair[1] < 0 else "跨零 · 极性未定"
                    )
                    check(
                        abs(actual - expected) <= 0.000501,
                        f"Rendered value mismatch, row {i}, {source}, {name}",
                    )
                    check(
                        outward(interval, pair, 2) and sign == target_sign,
                        f"Interval mismatch at row {i}",
                    )
                    check(outward(worst, w[name], 3), f"Budget interval mismatch at row {i}")
                    check(
                        budget
                        == {"within": "满足预算", "exceeded": "超过预算", "undecided": "暂不能判断"}[
                            limits[name]
                        ],
                        f"Decision mismatch at row {i}",
                    )
        page.locator("#showRefinement").click()
        check("跨过 10" in page.locator("#hintBudget").inner_text(), "Refinement selection")
        check_viewport()
        via_text = page.locator("#viaRows").inner_text()
        check("479.78" in via_text and "592.31" in via_text, "Wrong via data")
        bridge = page.locator("#cornerTable b").all_inner_texts()
        check(bridge == ["0.000", "+100.000", "−100.000", "0.000"], "Bridge corner labels")
        solid = page.locator("#solidPairs").inner_text()
        check(
            "−5.261" in solid and "+5.261" in solid and "−10.522" in solid, "C0 three-dimensional check"
        )
        check("−5.277" in page.locator("#solidData").inner_text(), "C0 sheet values")
        check("−10.5171" in page.locator("#highSolid").inner_text(), "C0 P2 top contact sign")
        check("0.64 nV" in page.locator("#highEvidence").inner_text(), "C0 quadratic comparison")
        high = read("bounds/adaptive_summary")["runs"]
        ordered = {(r["neck_mm"], r["top_copper_um"], r["contact"]): r for r in high}
        views = page.evaluate(
            """rows=>rows.flatMap(row=>[0,1,2,3].map(drive=>{
          document.querySelector("#drive button[data-v='"+drive+"']").click();
          for(const [name,v] of [["width",row.neck_mm],["thickness",row.top_copper_um]])
              document.querySelector("#"+name+" button[data-v='"+v+"']").click();
          const c=document.getElementById("contact");c.value=row.contact;c.dispatchEvent(new Event("change"));
          const visible=!document.getElementById("highResult").hidden;
          return [visible,document.getElementById("highUnavailable").hidden,
           ...Array.from(document.querySelectorAll("#highIntervals b"),v=>v.textContent),
           ...["highWorst","highDecision","highMatch"].map(k=>document.getElementById(k).textContent)];
        }))""",
            references,
        )
        for i, item in enumerate(references):
            key = item["neck_mm"], item["top_copper_um"], item["contact"]
            for j, case in enumerate(("power_only", "analog_only", "balanced", "opposed")):
                shown, hidden, far, near, worst, decision, matched = views[4 * i + j]
                check(shown == hidden == (key in ordered), "Unsupported high-order state")
                if not shown:
                    continue
                row = ordered[key]
                check(
                    outward(far, row["intervals_uv"][case]["remote"], 3)
                    and outward(near, row["intervals_uv"][case]["local"], 3),
                    "High-order case interval",
                )
                check(outward(worst, row["worst_abs_uv"]["local"], 3), "High-order worst interval")
                check(
                    decision
                    == {"within": "满足预算", "exceeded": "超过预算", "undecided": "暂不能判断"}[
                        row["near_6uv"]
                    ],
                    "High-order 6 uV decision",
                )
                check("1 µV" in matched, "Missing high-order margin")
        page.locator("#showRefinement").click()
        check_viewport()
        page.goto((OUT / "shared-return.html").as_uri())
        check_viewport()
        screenshot("shared-return")
        report = read("shared_return")
        for button, key in (("two", "both"), ("cancel", None), ("one", "power_only")):
            page.locator("#" + button).click()
            status = page.locator("#status").inner_text()
            check(status == ("通过" if key else "弃权"), "Wrong matrix status")
            if key:
                row = next(r for r in report["cases"] if r["id"] == key)
                for probe in ["remote", "local"]:
                    value = float(page.locator("#" + probe).inner_text())
                    check(
                        abs(value - row["observation_v"][probe] * 1e6) < 0.0051, "Bad displayed voltage"
                    )
            else:
                for suffix in ("Remote", "Local"):
                    check(
                        "极性未定" in page.locator("#d" + suffix).inner_text(), "Missing polarity gate"
                    )
        page.locator("#density").click()
        screenshot("density-preview")
        page.set_viewport_size({"width": 400, "height": 890})
        screenshot("mobile-preview")
        browser.close()
    check(not errors and not remote, f"Browser errors {errors} or network requests {remote}")
    return {
        "status": "ok",
        "pages": 2,
        "c0_conditions": len(records),
        "adaptive_conditions": sum(row[0] for row in views),
        "unsupported_adaptive_conditions": sum(not row[0] for row in views),
        "viewports_per_page": 8,
        "external_requests": len(remote),
        "javascript_errors": len(errors),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chrome")
    parser.add_argument("--screenshots", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.chrome, args.screenshots), indent=2))
