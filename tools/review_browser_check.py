"""Offline smoke tests of the actual five-board HTML demo at desktop and mobile widths."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
LANDING = ROOT / "artifacts/review/index.html"


def check(index: Path, *, chrome: Path | None, screenshots: Path | None):
    if screenshots:
        screenshots.mkdir(exist_ok=True, parents=True)
    errors = []
    cases = ("step", "control", "pair", "slot", "plane")
    widths = (1280, 1024, 768, 390, 320)
    clicks = 0
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=str(chrome) if chrome else None, headless=True)
        ctx = browser.new_context(offline=True, reduced_motion="reduce", device_scale_factor=1)
        page = ctx.new_page()
        page.set_default_timeout(4500)
        page.on("pageerror", lambda exc: errors.append(str(exc)))
        page.on(
            "request", lambda req: errors.append(req.url) if not req.url.startswith("file:") else None
        )
        page.goto(index.resolve().as_uri())
        data = json.loads(page.locator("#data").text_content())
        assert set(data["cases"]) == set(cases) and len(data["variants"]) == 9
        for width in widths:
            page.set_viewport_size({"width": width, "height": 950})
            for name in cases:
                case = data["cases"][name]
                selector = f'#cases [data-id="{name}"]'
                page.locator(selector).click()
                clicks += 1
                assert page.locator(selector).get_attribute("aria-pressed") == "true"
                assert page.locator("#title").inner_text() == case["name"]
                assert page.locator("#verdict").get_attribute("class") == "status " + case["verdict"]
                assert page.evaluate("document.documentElement.scrollWidth") == width
                assert page.locator("#board polygon").count() >= 2
                assert page.locator("#plot").is_visible() == (name != "slot")
                if name != "slot":
                    assert page.evaluate("""() => {
                        const c=document.getElementById("plot");
                        const a=c.getContext("2d").getImageData(0,0,c.width,c.height).data;
                        return a.filter((v,k)=>k%4===3 && v>0).length > 500;
                    }""")
                if screenshots and width in (1280, 390) and name in ("step", "plane"):
                    out = screenshots / f"{name}-{width}.png"
                    if out.is_symlink() or (out.exists() and out.stat().st_nlink > 1):
                        raise ValueError("Use a new detached screenshot path")
                    page.screenshot(path=str(out), full_page=True)
                if name == "step":
                    assert "78.33" in page.locator("#stats").inner_text()
                    assert "baaf12a900000012" in page.locator("#locations").inner_text()
                    page.locator("#action button").click()
                    assert "等宽基线" in page.locator("#title").inner_text()
                    clicks += 1
                elif name == "pair":
                    assert "L3" in page.locator("#layer").inner_text()
                    assert "L2 / L4" in page.locator("#layer").inner_text()
                elif name == "slot":
                    assert page.locator("#viewGap").is_visible()
                    assert "34.29" in page.locator("#locations").inner_text()
                elif name == "plane":
                    for port in (0, 1):
                        page.locator("#mode button").nth(port).click()
                        clicks += 1
                        for i, row in enumerate(data["variants"]):
                            page.locator("#matrix button").nth(i).click()
                            clicks += 1
                            check = json.loads(page.locator("#evidence").text_content())
                            assert check["task_sha256"] == row["task_sha256"]
                            assert check["markers"] == row["markers"]
                            assert (
                                row["probes"][port]["observe"] in page.locator("#locations").inner_text()
                            )
                            assert (
                                page.locator("#matrix button").nth(i).get_attribute("aria-pressed")
                                == "true"
                            )
                            assert page.evaluate("document.documentElement.scrollWidth") == width
                    page.locator("#action button").click()
                    clicks += 1
                    assert json.loads(page.locator("#evidence").text_content())["c2"] == {
                        "c_nf": 100,
                        "l_nh": 0.48,
                    }
                    page.locator("details summary").click()
                    assert page.locator("#evidence").is_visible()
                    page.locator("details summary").click()
                    clicks += 2
        browser.close()
    if errors:
        raise RuntimeError(errors)
    return {"status": "ok", "widths": list(widths), "clicks": clicks, "offline": True}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chrome", type=Path, help="Local Chrome path if Playwright has no browser")
    parser.add_argument("--screenshots", type=Path, help="Optional detached preview folder")
    parser.add_argument("--index", type=Path, default=LANDING)
    options = parser.parse_args()
    print(json.dumps(check(options.index, chrome=options.chrome, screenshots=options.screenshots)))
