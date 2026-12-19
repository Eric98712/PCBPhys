"""Exercise offline sampling visualizations against both sets of native readings."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "artifacts/stream"


def need(condition, message):
    if not condition:
        raise ArithmeticError(message)


def check_caprange(page, width, screenshots):
    ref = json.loads((OUT / "caprange-check.json").read_bytes())
    page.goto((OUT / "caprange.html").as_uri())
    page.wait_for_function("document.querySelectorAll('#plot polyline').length === 2")
    need(page.locator("script[src],iframe,img,link").count() == 0, "offline range assets")
    for href in page.locator("a").evaluate_all("as=>as.map(a=>a.getAttribute('href'))"):
        need((OUT / href).is_file(), f"missing range link {href}")
    if screenshots and width in (1320, 412, 320):
        path = OUT / "caprange.png" if width == 1320 else ROOT / f"run/caprange-{width}.png"
        path.parent.mkdir(parents=True, exist_ok=True)
        page.screenshot(path=str(path), full_page=True)
    slider = page.locator("#cap")
    for v in (2, 2.85, 5, 5.85, 10):
        page.locator(f'button[data-pf="{v}"]').click()
        need(page.locator("#unit").inner_text() == f"{v:.2f} pF", "wrong capacitance")
        for i, name in enumerate(("pair", "wide")):
            expected = ref["cases"][name]["grid_peaks_v"][ref["grid_pf"].index(v)]
            value = float(page.locator(f"#val{i}").inner_text())
            need(abs(value - 1000 * expected) <= 0.000051, "range peak")
            label = "高于预算" if expected > 1e-3 else "不高于预算"
            need(page.locator(f"#tag{i}").inner_text() == label, "range limit")
            key = f"{name}-{v}pF"
            raw = page.locator(f"#check{i}").inner_text()
            if key in ref["circuits"]:
                val = ref["circuits"][key]["circuit_160_v"]
                need(f"{val * 1e3:.4f} mV" in raw, "circuit label")
            else:
                need("无单独电路复核" in raw, "missing circuit must stay unavailable")
        need(page.evaluate("document.documentElement.scrollWidth<=window.innerWidth"), "range overflow")
    page.locator('[data-mode="three"]').click()
    need(page.locator("#plot polyline").count() == 0, "do not interpolate three test points")
    for key, expected in (("Home", "2"), ("ArrowRight", "5"), ("ArrowRight", "10"), ("ArrowLeft", "5")):
        slider.press(key)
        need(slider.input_value() == expected, "discrete keyboard navigation")
    page.locator('[data-mode="interval"]').click()
    slider.press("ArrowRight")
    need(slider.input_value() == "5.05", "range keyboard step")
    page.locator("#plot").click(position={"x": 94, "y": 70})
    need(slider.input_value() != "5.05", "range chart selection")
    need(page.locator("#compare tr").count() == 2, "interval comparison")
    rows = page.evaluate("""() => db.grid_pf.map((v,i)=>{
        const el=document.querySelector('#cap');el.value=v;el.dispatchEvent(new Event('input'));
        return [Number($('val0').textContent),Number($('val1').textContent)]
    })""")
    for i, values in enumerate(rows):
        for name, val in zip(("pair", "wide"), values, strict=True):
            need(abs(val - ref["cases"][name]["grid_peaks_v"][i] * 1e3) <= 0.000051, "range grid")
    return 2 * len(rows)


def check(chrome, screenshots):
    ref = json.loads((OUT / "windows.json").read_bytes())
    phase = json.loads((OUT / "timing.json").read_bytes())["phase"]["readings_v"]
    need(len(phase) == 128, "expected 128 distinct windows")
    errors, external = [], []
    count, changes, sizes, capacitances = 0, 0, 0, 0
    with sync_playwright() as handle:
        browser = handle.chromium.launch(executable_path=chrome, headless=True)
        page = browser.new_page(viewport={"width": 1320, "height": 1000})
        page.on("pageerror", lambda err: errors.append(str(err)))
        page.on(
            "request",
            lambda req: external.append(req.url) if not req.url.startswith("file:") else None,
        )
        for width in (1320, 1024, 768, 412, 320):
            page.set_viewport_size({"width": width, "height": 1000})
            page.goto((OUT / "index.html").as_uri())
            page.wait_for_function("document.querySelectorAll('#wave polyline').length === 2")
            if not sizes:
                scan = page.evaluate(
                    """() => Array.from({length:128}, (_,i) =>
                    read('gap30', '5', 150 + 20*i, 250 + 20*i).value)"""
                )
                for i, (js, py) in enumerate(zip(scan, phase, strict=True)):
                    need(math.isclose(js, py, abs_tol=1e-13, rel_tol=1e-10), f"window {i}")
            sizes += 1
            need(page.locator("script[src],iframe,img,link").count() == 0, "offline assets")
            for href in page.locator("a").evaluate_all("as=>as.map(a=>a.getAttribute('href'))"):
                need((OUT / href).is_file(), f"missing link {href}")
            if screenshots and width in (1320, 412, 320):
                path = OUT / "preview.png" if width == 1320 else ROOT / f"run/window-{width}.png"
                path.parent.mkdir(parents=True, exist_ok=True)
                page.screenshot(path=str(path), full_page=True)
            for kind in ("late", "early", "instant", "later"):
                page.locator(f'#preset button[data-v="{kind}"]').click()
                if kind == "instant":
                    need(page.locator("#timevalue").inner_text().endswith("单点"), "instant")
                for p in (2, 5, 10):
                    page.locator(f'#load button[data-v="{p}"]').click()
                    for gap in ("gap30", "gap80"):
                        page.locator(f'#gap button[data-v="{gap}"]').click()
                        detail = page.evaluate(
                            """() => Object.fromEntries(['worst','mean','shift','verdict','spice','interval','allpeak','ccap','cgap'].map(k=>[k,document.getElementById(k).textContent]))"""
                        )
                        tag = f"{gap}-{p}pF"
                        case = ref["cases"][tag]
                        expected = case["windows"][kind]
                        si = expected["si"]
                        for key, val in [
                            ("worst", si["worst_abs_v"]),
                            ("mean", si["uniform_mean_v"]),
                            ("spice", expected["ngspice_160"]["worst_abs_v"]),
                            ("allpeak", case["peak_v"]),
                        ]:
                            parsed = float(detail[key].split()[0])
                            tol = (
                                0.00051
                                if abs(val * 1000) >= 10
                                else 0.000051
                                if abs(val * 1000) >= 0.01
                                else 0.0000051
                            )
                            need(abs(parsed - val * 1000) <= tol, f"{key} {kind} {tag} {width}")
                        need(
                            math.isclose(
                                float(detail["shift"].split()[0]),
                                si["observed_change_v"] * 1e6,
                                rel_tol=0.006,
                                abs_tol=0.0051,
                            ),
                            "numerical change",
                        )
                        expected_label = {
                            "within": "预算内",
                            "exceeded": "超出预算",
                            "uncertain": "未定",
                        }[si["worst_case_budget"]]
                        need(detail["verdict"] == expected_label, "budget")
                        need(
                            detail["ccap"] == str(p) + " pF"
                            and f"{case['gap_mm']:.2f}" in detail["cgap"],
                            "drawing controls",
                        )
                        need(page.locator("#cases tr.active").count() == 1, "highlight")
                        need(
                            page.evaluate("document.documentElement.scrollWidth<=window.innerWidth"),
                            "page overflow",
                        )
                        count += 1
            slider = page.locator("#time")
            for button in ("wide", "zoom"):
                page.locator(f'#scale button[data-v="{button}"]').click()
                for key, value in [
                    ("Home", "100"),
                    ("ArrowRight", "105"),
                    ("End", "3400"),
                    ("ArrowLeft", "3395"),
                ]:
                    slider.press(key)
                    need(
                        slider.input_value() == value
                        and page.locator("#timevalue").inner_text().startswith(value + " ps"),
                        "slider",
                    )
                    paths = page.locator("#wave polyline").evaluate_all(
                        "xs=>xs.map(x=>x.getAttribute('points'))"
                    )
                    need(
                        len(paths) == 2
                        and all(len(s) > 1000 and "NaN" not in s and "Infinity" not in s for s in paths),
                        "curve values",
                    )
                    boxes = page.locator("#wave").evaluate(
                        """s=>Array.from(s.querySelectorAll('text')).map(t=>{let b=t.getBBox();return [b.x,b.x+b.width,s.viewBox.baseVal.width]})"""
                    )
                    need(all(l >= -1 and r < w + 1 for l, r, w in boxes), "clipped axis labels")
                    changes += 1
            page.locator("#wave").click(position={"x": 115, "y": 85})
            need(slider.input_value() != "3395", "chart selection")
            if screenshots and width in (1320, 412):
                page.locator('#scale button[data-v="wide"]').click()
                page.locator('#preset button[data-v="early"]').click()
                page.screenshot(path=str(ROOT / f"run/window-early-{width}.png"), full_page=True)
            capacitances += check_caprange(page, width, screenshots)
            need(not errors and not external, f"{errors} {external}")
        browser.close()
    return {
        "widths": sizes,
        "reference_combinations": count,
        "distinct_windows": len(phase),
        "caprange_values": capacitances,
        "slider_checks": changes,
        "page_errors": errors,
        "network_requests": external,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chrome")
    parser.add_argument("--screenshots", action="store_true")
    args = parser.parse_args()
    print(json.dumps(check(args.chrome, args.screenshots)))
