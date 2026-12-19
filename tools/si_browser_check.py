"""Optional offline checks for the generated SI page using a clean headless browser."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "artifacts/si"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def run(executable, screenshots):
    errors = []
    external = []
    readouts = 0
    resized = 0
    cursors = None
    with sync_playwright() as driver:
        browser = driver.chromium.launch(executable_path=executable, headless=True)
        page = browser.new_page(viewport={"width": 1320, "height": 1020}, device_scale_factor=1)
        page.on("pageerror", lambda err: errors.append(str(err)))
        page.on(
            "request",
            lambda req: external.append(req.url) if req.url.startswith(("http:", "https:")) else None,
        )
        page.goto((OUT / "index.html").as_uri())
        page.wait_for_selector("#tabs button", timeout=6000)
        for width in (1320, 1024, 768, 412, 320):
            page.set_viewport_size({"width": width, "height": 1030})
            page.wait_for_function("w => renderedWidth === w && innerWidth === w", arg=width)
            if cursors is not None:
                check(
                    page.locator("svg.chart").first.evaluate("el => el === document.activeElement"),
                    f"Chart focus lost after resize to {width}",
                )
                check(
                    page.locator(".readout").all_text_contents() == cursors,
                    f"Cursor reset after resize to {width}",
                )
                resized += 1
            for idx, tag in enumerate(("step", "pair", "sampling", "vna", "circuit")):
                page.locator("#tabs button").nth(idx).click()
                if screenshots and (width == 1320 or (width == 412 and idx in (0, 2, 4))):
                    dest = (
                        OUT / "preview.png"
                        if width == 1320 and idx == 0
                        else ROOT / "run" / f"{tag}-{width}.png"
                    )
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    page.screenshot(path=str(dest), full_page=True)
                for choice in range(2 if idx == 3 else 3):
                    page.locator("#choice button").nth(choice).click()
                    if page.evaluate("document.documentElement.scrollWidth-window.innerWidth") > 0:
                        raise ArithmeticError(f"Overflow {tag} {choice} {width}")
                    check(page.locator("svg.chart").count() == 2, "Missing plot")
                    expected_lines = 3 if tag == "circuit" else 4
                    check(page.locator("polyline").count() == expected_lines, "Missing curve")
                    check(
                        page.locator("svg.chart .markers circle").count() == expected_lines,
                        "Missing cursor",
                    )
                    check("NaN" not in page.locator("body").inner_text(), "NaN in plot")
                    visible = page.locator(".metric strong").all_text_contents()
                    expected = page.evaluate("""() => {
                    const k=settings[mode];
                    if(mode==='circuit'){
                      const c=data[mode][k];
                      return [c.si_peak,c.raw_peak].map(row=>(Math.abs(row.voltage_v)*1000).toFixed(3)+'mV');
                    }
                    if(mode==='vna')return [k?'transfer':'model',k?'tug4':'tug'].map(n=>data.vna.features[n].peak_GHz.toFixed(2)+'GHz');
                    return data[mode][k].map(d=>mode==='step'?d.metrics.max_s11_abs.toFixed(3):
                    (1000*d.metrics[mode==='pair'?'fext_peak_v':'loaded_far_peak_v']).toFixed(2)+'mV');
                    }""")
                    check(visible == expected, f"Metric discrepancy {visible} {expected}")
                    first = page.locator(".chart").first
                    first.focus()
                    before = page.locator(".readout").first.text_content()
                    first.press("ArrowRight")
                    after = page.locator(".readout").first.text_content()
                    check(before != after, f"Keyboard cursor did not move at {width} {tag} {choice}")
                    if width == 1320:
                        for href in page.locator("a").evaluate_all(
                            "as=>as.map(a=>a.getAttribute('href'))"
                        ):
                            check((OUT / href).is_file(), f"Missing link {href}")
                    readouts += len(visible)
            page.mouse.move(1, 1)
            page.locator("svg.chart").last.press("ArrowLeft")
            page.locator("svg.chart").first.focus()
            cursors = page.locator(".readout").all_text_contents()
        browser.close()
    check(not errors and not external, f"Unexpected browser activity: {errors} {external}")
    print(
        json.dumps(
            {
                "readouts": readouts,
                "widths": 5,
                "cursor_resizes": resized,
                "external_requests": external,
                "page_errors": errors,
            }
        )
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--chrome", type=Path)
    cli.add_argument("--screenshots", action="store_true")
    args = cli.parse_args()
    run(args.chrome, args.screenshots)
