"""Offline Chromium checks of live multilayer controls and visible numerical labels."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from urllib.parse import unquote, urlsplit

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "artifacts/multilayer"
PAGE = OUT / "index.html"


def check(chrome, screenshots, *, draft=False):
    values = json.loads((OUT / "summary.json").read_bytes())
    errors, external, links = [], [], set()
    with sync_playwright() as api:
        browser = api.chromium.launch(executable_path=str(chrome) if chrome else None, headless=True)
        page = browser.new_page(viewport={"width": 1380, "height": 1080}, device_scale_factor=1)
        page.set_default_timeout(4000)
        page.on("pageerror", lambda err: errors.append(str(err)))
        page.on(
            "request", lambda req: external.append(req.url) if not req.url.startswith("file:") else None
        )
        page.goto(PAGE.resolve().as_uri())

        def click(key, item):
            el = page.locator(f'button[data-key="{key}"][data-id="{item}"]')
            el.click()
            assert el.get_attribute("aria-pressed") == "true"

        def select(key, item):
            page.locator(f'select[data-change="{key}"]').select_option(str(item))

        def verify(*expected):
            actual = page.locator("#content").inner_text()
            assert all(str(s) in actual for s in expected), (expected, actual[:250])
            assert not any(word in actual for word in ("NaN", "undefined", "Infinity", "null"))
            issues = page.evaluate("""() => {
             const bad = [], total=document.documentElement.clientWidth;
             if (document.documentElement.scrollWidth>total+1) bad.push("page overflow");
             document.querySelectorAll("a, button,select,section,td,th,.value").forEach(e=>{
               const b=e.getBoundingClientRect(); if(b.width && (b.left<-.5 || b.right>total+1 || e.scrollWidth>e.clientWidth+2)) bad.push(e.outerHTML.slice(0,120));
             });
             document.querySelectorAll("svg[role=img] text").forEach(el=>{
               const b=el.getBBox(),s=el.ownerSVGElement.viewBox.baseVal;
               if(b.x<-.5 || b.y< -2 || b.x+b.width>s.width+1 || b.y+b.height>s.height+3)bad.push("SVG "+el.textContent);
             });return bad}""")
            assert not issues, issues[:4]
            for raw in page.locator("a").evaluate_all(
                "(elements)=>elements.map(a=>a.getAttribute('href'))"
            ):
                url = urlsplit(raw)
                assert not url.scheme and not url.netloc
                dest = (OUT / unquote(url.path)).resolve()
                assert dest.is_relative_to(ROOT) and dest.is_file(), raw
                links.add(raw)
            assert not errors and not external, (errors, external)

        for width in (1380, 1050, 768, 390, 320):
            page.set_viewport_size({"width": width, "height": 1000})
            page.emulate_media(reduced_motion="reduce")
            click("tab", "stack")
            click("board", "buried-6")
            click("metric", "tdr")
            verify("86.91", "332.45", "In2.Cu", "时差绝对值", "查看相位时延对照")
            if screenshots and width in (1380, 390):
                page.screenshot(
                    path=OUT / ("preview.png" if width == 1380 else "mobile.png"), full_page=True
                )
            for key, data in values["si"].items():
                if page.locator(f'button[data-key="board"][data-id="{key}"]').count():
                    click("board", key)
                else:
                    select("board", key)
                if data.get("reason"):
                    verify(data["reason"], data["affected"], "停止常规 SI 评分")
                    assert page.locator("#content a[href$='.s4p']").count() == 0
                else:
                    verify(
                        f"{data['differential_ohm']:.2f}",
                        f"{data['metrics']['max_flight_ps']:.2f}",
                        data["layer"],
                    )
                    assert page.locator("#content a[href$='.s4p']").count() == 1
                    click("metric", "s11")
                    verify("dB", "GHz")
                    click("metric", "tdr")
            click("tab", "sense")
            for pf in ("2", "5", "10"):
                click("pf", pf)
                a = values["sampling"]["buried-6"]["runs"][pf]
                b = values["sampling"]["buried-6-wide"]["runs"][pf]
                verify(
                    f"{a['peak_uv']:.2f}",
                    f"{b['peak_uv']:.2f}",
                    f"{100 - 100 * b['peak_uv'] / a['peak_uv']:.1f}%",
                )
                independent = values["reference"]["sampling"]["samples"]
                verify(
                    f"{independent[f'buried-6-{pf}pF']:.3f}",
                    f"{independent[f'buried-6-wide-{pf}pF']:.3f}",
                )
                slider = page.locator("#sampleT")
                slider.press("Home")
                slider.press("ArrowRight")
                assert page.locator("#sampleTime").text_content() == "5 ps"
                readout = page.locator("#readouts").inner_text()
                for data in (a, b):
                    wave = data["wave"]
                    j = next(i for i, p in enumerate(wave) if p[0] >= 5)
                    x, u = wave[j - 1]
                    y, v = wave[j]
                    assert f"{u + (v - u) * (5 - x) / (y - x):.2f}" in readout
            click("tab", "via")
            for xv, length in ((110, 0.2125), (125, 0.8375), (140, 0.7625)):
                click("viaX", str(xv))
                verify(f"{length:.4f}")
            click("hop", "hop-6-mixed")
            verify("VDD", "停止评分")
            click("hop", "hop-6")
            verify("已识别直连回流孔")
            for i in (1, 2, 3):
                click("slot", str(i))
                for flag in ("far", "near", "double"):
                    click("topology", flag)
                    r = values["loop"][f"barrel-6-{flag}-{i}"]
                    verify(f"{r['nh']:.4f}", " ↔ ".join(r["layers"]))
                    if flag == "double":
                        verify("50.0%")
            click("tab", "dc")
            for n in (4, 6):
                click("dcN", str(n))
                for model in ("shell", "axial"):
                    select("dcModel", model)
                    r = values["dc"]["supply-" + str(n) + ("-shell" if model == "shell" else "")]
                    for load in ("load", "tapped"):
                        click("dcLoad", load)
                        verify(
                            f"{r[load]['port_mv']:.4f}",
                            f"{r[load]['sense_mv']:.4f}",
                            f"{r[load]['loss_mw']:.4f}",
                        )
            click("tab", "proof")
            verify("独立截面求解", "电路复核")
            if not draft or "launch" in values["reference"]:
                methods = values["reference"]["launch"]
                skew = values["reference"]["modes"]["summary"]["fine6_skew_ps"]
                probe = page.locator("select[data-change='probeMethod']")
                assert len(skew) == 13 and probe.locator("option").count() == 7
                for method in (*sorted(methods["dense"]["15"]), "nominal"):
                    select("probeMethod", method)
                    assert probe.input_value() == method
                    expected = []
                    for part in methods["dense"].values():
                        diff = [abs(x - y) for x, y in zip(part[method], skew, strict=True)]
                        expected.append(f"{max(diff) * 1000:.2f} fs")
                    for part in methods["middle"].values():
                        lo, hi = part[method]
                        expected.append(f"{lo:.4f} 至 {hi:.4f}")
                    verify(*expected)
                    slider = page.locator("#probeIndex")
                    for key, index in (("Home", 0), ("ArrowRight", 1), ("End", 12)):
                        slider.press(key)
                        assert (
                            page.locator("#probeFrequency").inner_text() == f"{1 + index * 0.25:.2f} GHz"
                        )
                        readings = page.locator("#probeNumbers td:last-child").all_inner_texts()
                        expected_fs = [
                            skew[index],
                            values["reference"]["modes"]["summary"]["fast6_skew_ps"],
                            *(methods["dense"][k][method][index] for k in ("15", "30")),
                        ]
                        assert readings == [f"{v * 1000:.2f}" for v in expected_fs], (
                            readings,
                            expected_fs,
                        )
                verify("未定", "4.00 GHz")
            if not draft:
                verify(
                    "45",
                    "网格加密",
                    "本机用时",
                    "改版差值",
                    "模态时延差",
                    "无端口本征模",
                    "54.83",
                    "-35.43",
                )
                via = values["reference"]["via"]
                summary = via["summary"]
                verify(
                    "五个时窗",
                    f"{summary['max_tail_fraction'] * 100:.2f}%",
                    f"{summary['max_delta_final_cut_change_nh']:.4f} nH",
                    f"{summary['max_delta_last_grid_change_nh']:.4f} nH",
                    *(f"{x:.4f} nH" for d in via["levels"].values() for x in d.values()),
                )
                for n in (4, 6):
                    click("proofN", str(n))
                    for mode in ("odd", "even"):
                        click("proofMode", mode)
                        verify("最密网格", "GHz")
            if not draft or "windows" in values["reference"]:
                click("tab", "demo")
                demos = values["reference"]["windows"]
                for bid, board in enumerate(demos["boards"]):
                    select("demoBoard", bid)
                    if bid == 0 and (not draft or len(board.get("inner", [])) == 6):
                        verify("CM5 的内层", "123 个候选", "4.45", "4.60", "69", "54")
                        assert page.locator("a[href^='reference/inner/']").count() == 6
                    if bid != 0:
                        assert page.locator("a[href^='reference/inner/']").count() == 0
                    if board["font_notes"]:
                        verify(f"{board['font_notes']} 条字体替换提示")
                    else:
                        assert "字体替换提示" not in page.locator("#content").inner_text()
                    if not draft:
                        verify("原生提取", "读板和重铺", f"{board['timing']['total'] / 1000:.2f} s")
                    assert page.locator("select[data-change='demoWindow']").input_value() == "0"
                    for wid, row in enumerate(board["rows"]):
                        if width not in (1380, 320) and wid > 0:
                            continue
                        select("demoWindow", wid)
                        z = row["z_quasistatic_ohm"]
                        pair = len(z) == 2
                        verify(
                            "端口间距",
                            board["name"],
                            f"{row['length_mm']:.3f}",
                            f"{(2 * z[1] if pair else z[0]):.2f}",
                            *(p["net"] for p in row["ports"]),
                        )
                        for scenario in ("bare", "guard", "coated"):
                            click("demoCase", scenario)
                            result = row["modes"][scenario]["z_ohm"]
                            reading = 2 * result[1] if pair else result[0]
                            verify(f"{reading:.3f} Ω", "独立 P2 有限元")
                            assert f"{reading:.3f} Ω" in page.locator("#content tr.hi").inner_text()
                            if (
                                screenshots
                                and width == 1380
                                and bid == wid == 0
                                and scenario == "coated"
                            ):
                                page.screenshot(path=OUT / "windows.png", full_page=True)
            print(f"{width}px controls OK", flush=True)
        browser.close()
    if errors or external:
        raise RuntimeError((errors, external))
    return {"widths": 5, "links": len(links), "external_requests": 0, "page_errors": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chrome", type=Path)
    parser.add_argument("--screenshots", action="store_true")
    parser.add_argument(
        "--draft",
        action="store_true",
        help="Allow partial reference reports during independent solver runs",
    )
    options = parser.parse_args()
    print(check(options.chrome, options.screenshots, draft=options.draft))
