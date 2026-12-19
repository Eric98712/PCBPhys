"""Exercise the delivered offline report at five widths with local Chromium."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "artifacts/loop"


def need(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def check_single(page, width, screenshots):
    total = 0
    for name in ("slot-offset", "via-skew", "via-missing"):
        result = json.loads((OUT / (name + ".json")).read_bytes())
        page.goto((OUT / "reports" / (name + ".html")).as_uri())
        tag = f"{name} {width}"
        need(page.locator("#name").inner_text() == result["name"], "Report title " + tag)
        need(result["result_sha256"] in page.locator("#hash").inner_text(), "Report id " + tag)
        need(page.locator("script[src],link,iframe,img").count() == 0, "External assets " + tag)
        if name == "via-missing":
            need(page.locator("#value,#pos,#post,#chart").count() == 0, "Score on refusal " + tag)
            need("no_return_conductor" in page.locator("#body").inner_text(), "Refusal " + tag)
        else:
            expected = f"{result['metrics']['value_nh']:.4f} nH"
            need(page.locator("#value").text_content() == expected, "Report value " + tag)
            control = page.locator("#pos")
            need(page.locator(".plot svg").count() == 1, "Missing drawing " + tag)
            if name == "slot-offset":
                need(len(page.locator("#half").get_attribute("d")) > 1500, "Missing lines " + tag)
                need(page.locator("#chart polyline").count() == 2, "Missing curves " + tag)
                need("穿过开槽" in page.locator("#tooltip").inner_text(), "At centre " + tag)
                first = page.locator("#chart polyline").first.get_attribute("points")
                control.press("End")
                need("连续参考面" in page.locator("#tooltip").inner_text(), "Outside " + tag)
                need(
                    first != page.locator("#chart polyline").first.get_attribute("points"),
                    "Fixed curve " + tag,
                )
                control.press("Home")
            else:
                need(page.locator("#post option").count() == 3, "Post list " + tag)
                need(page.locator(".barrel").count() == 3, "Via count " + tag)
                field = result["fields"]
                first_angle = field["angle_deg"][0]
                last_angle = field["angle_deg"][-1]
                ratio = (360 - last_angle) / (360 + first_angle - last_angle)
                posts = [result["resolved"]["signal"], *result["resolved"]["returns"]]
                for i, post in enumerate(posts):
                    page.select_option("#post", str(i))
                    data = field["signed_current_per_rad"][post["id"]]
                    control.press("Home")
                    start = page.locator("#marker").get_attribute("cy")
                    need(
                        f"{data[0] * ratio + data[-1] * (1 - ratio):.5f} A/rad"
                        in page.locator("#tooltip").inner_text(),
                        "Origin " + tag,
                    )
                    control.press("End")
                    need(page.locator("#reading").inner_text() == "359.9°", "Angle " + tag)
                    need(page.locator("#marker").get_attribute("cy") != start, "Post locator " + tag)
                page.select_option("#post", "1")
                control.press("Home")
        if screenshots and width in (1320, 412):
            dest = ROOT / f"run/report-{name}-{width}.png"
            dest.parent.mkdir(parents=True, exist_ok=True)
            page.screenshot(path=str(dest), full_page=True)
        page.locator("summary").click()
        need("code_sha256" in page.locator("#detail").inner_text(), "Source " + tag)
        need(
            page.evaluate("document.documentElement.scrollWidth <= window.innerWidth"),
            "Single overflow " + tag,
        )
        need("undefined" not in page.locator("#body").inner_text(), "Invalid " + tag)
        need("NaN" not in page.locator("#body").inner_text(), "Non-numeric " + tag)
        total += 1
    return total


def run(executable, screenshots):
    errors = []
    external = []
    tested = 0
    slides = 0
    samples = 0
    singles = 0
    with sync_playwright() as driver:
        browser = driver.chromium.launch(executable_path=executable, headless=True)
        page = browser.new_page(viewport={"width": 1320, "height": 1050}, device_scale_factor=1)
        page.on("pageerror", lambda err: errors.append(str(err)))
        page.on(
            "request",
            lambda req: external.append(req.url) if req.url.startswith(("http:", "https:")) else None,
        )
        page.goto((OUT / "index.html").as_uri())
        page.wait_for_selector("#tabs button", timeout=10000)
        for width in (1320, 1024, 768, 412, 320):
            page.set_viewport_size({"width": width, "height": 1050})
            for mode, count in (("slot", 4), ("via", 5), ("em", 7), ("quality", 5)):
                page.locator(f'#tabs button[data-key="{mode}"]').click()
                need(page.locator("#choices button").count() == count, "Missing cases")
                for i in range(count):
                    page.locator("#choices button").nth(i).click()
                    name = page.locator('#choices [aria-pressed="true"]').get_attribute("data-key")
                    tag = f"{width} {mode} {name}"
                    need(page.locator("#metric").count() == 1, "Missing metric " + tag)
                    need("NaN" not in page.locator("#lab").inner_text(), "Non-numeric display " + tag)
                    need("undefined" not in page.locator("#lab").inner_text(), "Missing value " + tag)
                    need(
                        page.evaluate("document.documentElement.scrollWidth <= window.innerWidth"),
                        "Overflow " + tag,
                    )
                    need(
                        page.evaluate(
                            """() => [...document.querySelectorAll('#tabs button')].every(b=>b.scrollWidth<=b.clientWidth+1)"""
                        ),
                        "Tab overflow " + tag,
                    )
                    if mode != "quality":
                        target = page.evaluate("""() => {
                        let k=chosen[mode];
                        if (mode==="em"&&k==="pulse") return (1000*Math.max(...Object.values(EM.pulse.changes).map(p=>Math.abs(p.moment_minus_short_pulse_nh)))).toFixed(3)+"pH";
                        if (mode==="em"&&k==="vna") return EM.vna.calibrations.TUG.odd_minus_chain_ps.toFixed(3)+"ps";
                        return (mode==='em'?(k==='via'?EM.via.levels['6'].changes['far-near'].fdtd_delta_nh:k==='coupon'?EM.holdout.cases.thick8.excess_nh:EM.slot.cases[k].excess_nh):R[k].metrics.value_nh).toFixed(3)+'nH';
                        }""")
                        need(page.locator("#metric").text_content() == target, "Metric " + tag)
                    elif mode == "quality":
                        need("abstain" in page.locator("#lab").inner_text(), "Refusal " + tag)
                    if name == "survey":
                        for retry in (0, 1):
                            page.locator(f"button[data-retry='{retry}']").click()
                            result = page.evaluate("""() => {
                            const db=data.survey;
                            const rows=db.rows.map(r=>showRefined?(db.retries[r.input.name]||r):r);
                            const rejected=rows.filter(r=>r.status!=='ok').length;
                            const matrix=[...document.querySelectorAll('.matrix button')];
                            if(matrix.length!==rows.length||matrix.filter(b=>b.matches('.reject')).length!==rejected)return null;
                            for (const [i,r] of rows.entries()){
                              document.querySelector('.matrix [data-index="'+i+'"]').click();
                              const active=document.querySelector('.matrix [aria-pressed="true"]');
                              const k=r.input.geometry.kind==='slot'?'slot':'barrel';
                              const expected=r.status==='ok'?r[k].primary.inductance_nh.toFixed(3)+'nH':'本例弃权';
                              if(Number(active.dataset.index)!==i || document.querySelector('#metric').textContent!==expected) return null;
                              if(document.documentElement.scrollWidth>window.innerWidth)return null;
                            }
                            return [rows.length,rejected];
                            }""")
                            need(result == [112, (26, 4)[retry]], "Survey states " + tag)
                            samples += result[0]
                        page.locator(".matrix button[data-index='48']").click()
                        need("自动复算阶数" in page.locator("#lab").inner_text(), "Retry history " + tag)
                    if mode == "em" and name == "pulse":
                        need(page.locator("#lab polyline").count() == 4, "Pulse envelopes " + tag)
                        need(page.locator("#lab tbody tr").count() == 6, "Pulse changes " + tag)
                        need(
                            page.locator("#lab > .grid:first-child polyline").evaluate_all(
                                "nodes => nodes.length===2 && nodes.every(n=>n.getAttribute('points').split(' ').length===160)"
                            ),
                            "Envelope points " + tag,
                        )
                        need(
                            page.locator("#tail polyline").evaluate_all(
                                "nodes => nodes.length===2 && nodes.every(n=>n.getAttribute('points').split(' ').length===EM.tail.trace.length)"
                            ),
                            "tail trace " + tag,
                        )
                        need(
                            page.evaluate("""()=>{
                            const text=document.querySelector('#lab').innerText;
                            return text.includes('未通过复核的工况') &&
                                document.querySelector('#tail').innerText.includes((EM.tail.moment_drift_nh*1000).toFixed(3))
                        }"""),
                            "tail result " + tag,
                        )
                    if mode == "em" and name == "vna":
                        need(page.locator("#lab polyline").count() == 3, "Missing VNA curves")
                        need("36.6139" in page.locator("#lab").inner_text(), "VNA holdout")
                    if mode in ("slot", "via"):
                        need(
                            page.locator(".view svg").count() == 1
                            and page.locator("#curve svg").count() == 1,
                            "Drawing " + tag,
                        )
                        control = page.locator("#cursor")
                        control.press("Home")
                        start = page.locator("#cursorValue").text_content()
                        control.press("End")
                        need(start != page.locator("#cursorValue").text_content(), "Slider " + tag)
                        control.press("Home")
                        if mode == "slot" and i < 3:
                            need(page.locator("#half path").count() == 24, "Missing streamlines " + tag)
                            need(
                                page.locator("#probeText").text_content() == "穿过开槽",
                                "Inside gap " + tag,
                            )
                        if mode == "via":
                            need(
                                page.locator(".view polygon").count() == [2, 2, 3, 3, 5][i],
                                "Barrel contours " + tag,
                            )
                        slides += 1
                    if screenshots and width in (1320, 412) and i in (0, 2, 3, 4, 5, 6):
                        dest = (
                            OUT / "preview.png"
                            if mode == "slot" and width == 1320 and not i
                            else ROOT / f"run/loop-{mode}-{i}-{width}.png"
                        )
                        dest.parent.mkdir(parents=True, exist_ok=True)
                        page.screenshot(path=str(dest), full_page=True)
                    if width == 1320:
                        for href in page.locator("a").evaluate_all(
                            "as=>as.map(a=>a.getAttribute('href'))"
                        ):
                            need((OUT / href).is_file(), "Missing linked file " + str(href))
                    tested += 1
        for width in (1320, 1024, 768, 412, 320):
            page.set_viewport_size({"width": width, "height": 1050})
            singles += check_single(page, width, screenshots)
        browser.close()
    need(not errors and not external, f"Page errors or external requests {errors}, {external}")
    return {
        "widths": 5,
        "views": tested,
        "slider_checks": slides,
        "survey_checks": samples,
        "single_reports": singles,
        "external_requests": external,
        "page_errors": errors,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--chrome", type=Path)
    cli.add_argument("--screenshots", action="store_true")
    args = cli.parse_args()
    print(json.dumps(run(args.chrome, args.screenshots)))
