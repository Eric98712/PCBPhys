"""Exercise the self-contained coupling explorer in offline Chromium."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from urllib.parse import unquote, urlsplit

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "artifacts/coupling"
PAGE = OUT / "index.html"
WIDTHS = (1380, 1050, 768, 390, 320)


def check(chrome, screenshots, *, draft=False):
    values = json.loads((OUT / "summary.json").read_bytes())
    errors, external, links = [], [], set()
    with sync_playwright() as api:
        browser = api.chromium.launch(executable_path=str(chrome) if chrome else None, headless=True)
        context = browser.new_context(
            viewport={"width": 1380, "height": 1080},
            device_scale_factor=1,
            offline=True,
            reduced_motion="reduce",
        )
        # Verify the bytes handed to the clipboard without touching the user's clipboard.
        context.add_init_script("""Object.defineProperty(navigator, 'clipboard',
            {value:{writeText:async v=>{window.lastCopy=v}}});""")
        page = context.new_page()
        page.set_default_timeout(4000)
        page.on("pageerror", lambda err: errors.append(str(err)))
        page.on(
            "request", lambda req: external.append(req.url) if not req.url.startswith("file:") else None
        )
        page.goto(PAGE.resolve().as_uri())
        assert page.evaluate("JSON.parse(document.getElementById('data').textContent)") == values

        def tab(name):
            button = page.locator(f'button[data-tab="{name}"]')
            button.click()
            page.wait_for_function(
                """name=>document.querySelector('[data-tab='+name+']').getAttribute('aria-pressed')==='true'""",
                arg=name,
            )

        def choose(key, value):
            button = page.locator(f'button[data-key="{key}"][data-value="{value}"]')
            button.click()
            assert button.get_attribute("aria-pressed") == "true"

        def select(key, value):
            s = page.locator("#" + key)
            s.select_option(str(value))
            assert s.input_value() == str(value)

        def verify(*expected):
            actual = page.locator("#main").inner_text()
            assert all(str(t) in actual for t in expected), (expected, actual[:360])
            if (
                "scenario_reversal" in actual
                and page.locator('[data-tab="compare"][aria-pressed=true]').count()
            ):
                packet = json.loads(page.locator("#main pre").inner_text())
                assert packet["status"] == "abstain" and packet["metrics"] is None
                actual = actual.replace('"metrics": null', "", 1)
            assert not any(t in actual for t in ("NaN", "undefined", "Infinity", "null"))
            issues = page.evaluate("""() => {
              const notes=[],total=document.documentElement.clientWidth;
              if(document.documentElement.scrollWidth>total+1)notes.push('page overflow');
              document.querySelectorAll('button,select,section,a,output,textarea,.panel,.head,.axis,.kpi').forEach(e=>{
                const b=e.getBoundingClientRect();
                if (b.width && (b.left<-.5||b.right>total+1||e.scrollWidth>e.clientWidth+2))
                  notes.push([e.outerHTML.slice(0,120),b.left,b.right,e.scrollWidth,e.clientWidth]);
              });
              document.querySelectorAll("svg[role=img] text").forEach(t=>{
                const b=t.getBBox(),v=t.ownerSVGElement.viewBox.baseVal;
                if(b.x<-.5||b.y< -2||b.x+b.width>v.width+1||b.y+b.height>v.height+3)notes.push('SVG '+t.textContent);
              });
              return notes;
            }""")
            assert not issues, issues[:4]
            for raw in page.locator("a").evaluate_all(
                "(elements)=>elements.map(a=>a.getAttribute('href'))"
            ):
                url = urlsplit(raw)
                assert not url.scheme and not url.netloc
                if url.path:
                    dest = (OUT / unquote(url.path)).resolve()
                    assert dest.is_relative_to(ROOT) and (
                        dest.is_file() or (draft and dest.suffix == ".md")
                    ), raw
                    links.add(raw)
            assert not errors and not external, (errors, external)

        def request():
            s = page.locator("#query").input_value()
            assert "\n" not in s
            return json.loads(s)

        def copied():
            text = page.locator("#query").input_value()
            page.locator("#copy").click()
            assert page.evaluate("window.lastCopy") == text

        def candidate(i, j):
            v = values["grid"][i * len(values["lengths"]) + j]
            t = request()["task"]
            assert v["s"] == t["sections"][2]["gap_mm"] == values["gaps"][i]
            assert v["l"] == t["sections"][2]["length_mm"] == values["lengths"][j]
            assert 2 * t["sections"][1]["lengths_mm"][1] + v["l"] == 54
            assert t["sections"][1] == t["sections"][3]
            assert t["reference_ohm"] == 50 and t["sweep"]["points"] == 161
            assert page.locator(".cell.current").get_attribute("data-pos") == f"{i},{j}"
            for k, dec in (("cm", 5), ("lm", 4), ("next", 3), ("fext", 3)):
                assert (
                    page.locator("#val-" + k).inner_text()
                    == f"{v[k] * (100 if k in ('next', 'fext') else 1):.{dec}f}"
                )

        for width in WIDTHS:
            page.set_viewport_size({"width": width, "height": 1000})
            tab("layout")
            choose("preset", "0.27")
            choose("view", "plan")
            select("metric", "next")
            assert page.locator(".cell").count() == len(values["grid"]) == 195
            candidate(3, 4)
            verify("8.225", "2.793", "0.09047", "195")
            if screenshots and width in (1380, 390):
                page.screenshot(
                    path=OUT / ("preview.png" if width == 1380 else "mobile.png"), full_page=True
                )
            choose("preset", "0.67")
            candidate(9, 4)
            verify("2.564", "1.524", "0.01944")
            page.locator("#geometry").click()
            assert not {"sweep", "reference_ohm"} & request()["task"].keys()
            copied()
            page.locator("#geometry").click()
            copied()
            choose("view", "cross")
            choose("preset", "0.15")
            verify("0.40", "FR-4", "In1.Cu")
            page.locator("#gap").press("End")
            page.locator("#length").press("End")
            candidate(12, 14)
            verify("0.95 mm", "48 mm")
            for k in ("cm", "lm", "fext", "next"):
                select("metric", k)
                page.locator('[data-pos="0,0"]').click()
                candidate(0, 0)
                page.keyboard.press("ArrowRight")
                page.keyboard.press("ArrowUp")
                candidate(1, 1)
                page.keyboard.press("ArrowDown")
                page.keyboard.press("ArrowLeft")
                candidate(0, 0)
            choose("view", "plan")
            verify("0.15 mm", "4 mm")
            tab("phase")
            choose("phase", "separated")
            choose("channel", "next")
            verify("-0.599%", "+1.741%", "1.1420%")
            for key, c in values["curves"].items():
                select("phase", key)
                slider = page.locator("#frequency")
                for action, idx in (("Home", 0), ("ArrowRight", 1), ("End", -1)):
                    slider.press(action)
                    for k in ("next", "fext"):
                        assert (
                            page.locator("#pick" + k.title()).inner_text() == f"{c[k][idx] * 100:.4f}%"
                        )
                    assert page.locator("#freq").inner_text() == f"{c['ghz'][idx]:.5f} GHz"
                r = values["runs"][key]
                for channel in ("fext", "next"):
                    choose("channel", channel)
                    peak = r["metrics"][channel]
                    verify(f"{peak['peak_abs'] * 100:.3f}%", f"{peak['frequency_hz'] / 1e9:.5f} GHz")
                    assert page.locator("#bars .term").count() == len(r["intervals"])
                for i, part in enumerate(r["intervals"]):
                    select("term", i)
                    verify(f"{part['gap_mm']:.3f} mm", *(s["uuid"] for s in part["sources"]))
            tab("compare")
            for name in ("spacing", "reversal"):
                choose("comparison", name)
                value = values["ranking"][name]
                verify(
                    value["status"],
                    *(f"{v['candidate']['readout']['value'] * 100:.3f}%" for v in value["scenarios"]),
                )
                copied()
                if name == "reversal":
                    verify("scenario_reversal", "3841", "44 mm", "46 mm", "-2.0835", "2.6957")
                    assert "length-46.json" in page.locator("#query").input_value()
                else:
                    verify("lower", "0.67 mm")
                    assert "partial-4-wide.json" in page.locator("#query").input_value()
            tab("loads")
            for name in ("band", "spacing"):
                choose("loadset", name)
                study = values["loads"]["studies"][name]
                verify(
                    study["decision"],
                    "ngspice",
                    "负载假设",
                    "load_reversal" if name == "band" else "lower",
                )
                slider = page.locator("#capdial")
                for cmd, i in (("Home", 0), ("ArrowRight", 1), ("End", -1)):
                    slider.press(cmd)
                    assert page.locator("#loadpf").inner_text() == f"{study['caps'][i]:.3f} pF"
                    for item, trace in zip(("loadfirst", "loadsecond"), study["traces"], strict=True):
                        assert (
                            page.locator("#" + item).inner_text()
                            == f"{trace['peak_v_per_v'][i] * 100:.4f}%"
                        )
                page.locator('button[data-key="pickload"][data-value="60"]').click()
                verify("2.000 pF", *(f"{t['checks'][60] * 100:.4f}%" for t in study["traces"]))
                verify("逐行请求", "本地往返", f"{values['loads']['resident']['median_ms']:.2f} ms")
                if values["multiport"]:
                    multi = values["multiport"]
                    verify(f"{multi['same_passive']['fine']['upper_factor']:.4f}")
                    assessed = multi["passive_sensitivity"]["metrics"]
                    verify(
                        f"{assessed['smaller_over_larger_max']:.4f}"
                        if assessed
                        else "无法确认全部负载同向"
                    )
                    if name == "spacing":
                        records = multi["terminations"]["rows"]
                        verify("固定 36 组", "原版 · 0.27 mm", "1121 个频点", "查看高阻漏峰")
                        assert len(records) == 36
                        page.locator('[data-key="endpreset"][data-value="high"]').click()
                        verify("66.17%", "0.84246 V/V", "快速模型仍弃权")
                        assert page.locator("#end-near").input_value() == "10000"
                        assert page.locator("#end-pf").input_value() == "5"
                        assert page.locator("#termination .sparse-dot").count() == 10
                        page.locator('[data-key="endpreset"][data-value="reset"]').click()
                        assert page.locator("#end-near").input_value() == "50"
                        assert page.locator("#end-pf").input_value() == "2"
                        for record in records if width == 1380 else records[::7]:
                            for param in ("rs", "far", "near", "pf"):
                                value = str(record[param])
                                if page.locator("#end-" + param).input_value() != value:
                                    select("end-" + param, value)
                            outputs = page.locator("#termination output").all_inner_texts()
                            expected = []
                            for side in ("baseline", "candidate"):
                                for k in ("fast", "fine", "dense"):
                                    number = record[side][k]
                                    expected.append("弃权" if number is None else f"{number:.5f} V/V")
                            assert outputs == expected, (outputs, expected)
                            assert page.locator("#termination .peakchart svg").count() == 2
                            for side in ("baseline", "candidate"):
                                peak = record[side]
                                missed = max(0, 1 - peak["fine"] / peak["dense"])
                                assert (
                                    f"{missed * 100:.2f}%" in page.locator("#termination").inner_text()
                                )
                            if width != 1380 or not record["original"]:
                                verify("频率加密", "141 点结果")
                        verify(
                            "三维改版差值", f"{multi['rc_sensitivity']['upper_v_per_v'][60] * 100:.3f}"
                        )
                        intervals = multi["rc_intervals"]
                        verify(
                            "连续电容复核",
                            f"{intervals['resolved_lower']} / {intervals['intervals']} 个区间降低",
                        )
                        verify(
                            "同频点三维",
                            *[
                                f"{multi['sampled_rc'][k][kind][60] * 100:.4f}%"
                                for kind in ("model", "fine")
                                for k in study["keys"]
                            ],
                        )
                    else:
                        assert "同频点三维" not in page.locator("#loaddiff").inner_text()
                        assert not page.locator("#termination").count()
                assert name + ".load" in page.locator("#query").input_value()
                copied()
                if screenshots and name == "band" and width == 1380:
                    page.screenshot(path=OUT / "loads.png", full_page=True)
            if values["multiport"]:
                page.locator('button[data-key="resonance"]').click()
                page.wait_for_function("""() => location.hash === '#resonance' &&
                    document.querySelector('#end-near')?.value==='10000' &&
                    document.querySelector('#end-pf')?.value==='5' &&
                    document.querySelector('#end-rs')?.value==='50' &&
                    document.querySelector('#end-far')?.value==='50' &&
                    document.querySelector('#capdial')?.value==='180'""")
                verify("高阻漏峰示例", "66.17%", "0.84246 V/V")
                assert page.locator("#end-pf").input_value() == "5"
                assert page.locator("#capdial").input_value() == "180"
                if width == 1380:
                    page.reload()
                    page.wait_for_function("""() => document.querySelector('#end-pf')?.value==='5'""")
                    verify("66.17%", "0.84246 V/V")
                choose("loadset", "band")
                assert not page.locator("#termination").count()
                assert page.url.endswith("#loads")
            tab("checks")
            verify("0.0438%", "0.0084%", "9.78e-5", "ngspice")
            for name in ("gap_1um", "gap_120um", "widen_80um", "all"):
                select("study", name)
                first = values["survey"][name]["counts"]
                retry = values["survey"][name]["retry"]
                verify(
                    f"同向 {first['agreed']} / {first['total']}",
                    f"仅加密原先弃权的 {retry['total']} 项",
                    "无法分辨",
                    "实板准确率",
                )
                readings = page.locator("#survey output").all_inner_texts()
                assert readings[-2:] == [f"{retry['agreed']} 项", f"{retry['solver_abstained']} 项"]
                for k, row in zip(
                    ("next", "fext", "rc_far2", "passive_far2"), readings[:-2], strict=True
                ):
                    v = values["survey"][name]["metrics"][k]
                    assert (
                        f"{v['agreed']} / {v['total']}" in row and f"弃权 {v['solver_abstained']}" in row
                    )
            for k in ("partial-4-wide", "partial-4"):
                choose("check", k)
                m = values["coated"][k + "-film"]["metrics"]
                verify(f"{m['integrated_cm_pf']:.5f}", f"{m['next']['peak_abs'] * 100:.4f}%")
                if not draft or values["multiport"]:
                    payload = values["multiport"]
                    event = payload["cases"][k]
                    for channel in ("fext", "next"):
                        choose("waveport", channel)
                        item = event["levels"][-1]
                        peak = item["ports"][channel]
                        check = payload["observation"][channel]
                        verdict = (
                            check["metrics"]["comparison"] if check["status"] == "ok" else "abstain"
                        )
                        verify(
                            "openEMS",
                            verdict,
                            "四端口文件核对",
                            f"{check['diagnostics']['observed_delta'] * 100:.4f}",
                            f"{peak['peak_abs'] * 100:.4f}%",
                            f"{peak['peak_relative_difference'] * 100:.2f}%",
                        )
                        slider = page.locator("#wavefreq")
                        for action, loc in (("Home", 0), ("ArrowRight", 1), ("End", -1)):
                            slider.press(action)
                            assert (
                                page.locator("#wavehz").inner_text()
                                == f"{payload['frequency'][loc] * 1e-9:.4f} GHz"
                            )
                            for name, source in (("valfast", event["model"]), ("valwave", item)):
                                assert (
                                    page.locator("#" + name).inner_text()
                                    == f"{source[channel][loc] * 100:.4f}%"
                                )
                        page.locator("#wave summary").click()
                        verify("互易偏差", "最大奇异值", "没有强制互易")
                        assert (
                            page.locator("#wave a[href$='.s4p']").get_attribute("href")
                            == f"reference/{k}-fdtd.s4p"
                        )
                        page.locator("#wave summary").click()
                elif values["wave"]:
                    v = values["wave"]["cases"][k][-1]
                    verify("openEMS", f"{v['next'] * 100:.3f}%", f"{v['fext_model'] * 100:.3f}%")
            for i, v in enumerate(values["public"]):
                select("window", i)
                verify(
                    v["board"],
                    f"{v['fast']['cm_pf_per_m']:.5f}",
                    f"{v['triangles']['mask_cm_pf_per_m']:.5f}",
                )
            tab("api")
            for key, group in values["proposals"]["sets"].items():
                select("proposalset", key)
                for idx, proposal in enumerate(group["rows"]):
                    choose("proposalrow", str(idx))
                    assert (
                        json.loads(page.locator("#proposalquery").input_value()) == proposal["request"]
                    )
                    assert page.locator("#proposal pre").inner_text() == group["command"]
                    measured = proposal["metrics"]
                    verify("固定基准", measured["direction"] if measured else proposal["reasons"][0])
                    if key == "boards-passive" and measured:
                        verify(f"{measured['smaller_over_larger_max']:.5f}")
                    if key == "sections" and not measured:
                        verify("0.50 pF", "5.00 pF", "4.8344")
                    if proposal["request"]["id"] == "slot":
                        verify("reference_gap", "125.000", "76.000")
                page.locator("#copyproposal").click()
                assert page.evaluate("window.lastCopy") == page.locator("#proposalquery").input_value()
            for k, v in {**values["runs"], **values["coated"]}.items():
                select("api", k)
                assert request() == values["requests"][k]
                assert page.locator("a[href$='.s4p']").count() == int(k in values["curves"])
                if v["status"] == "ok":
                    m = v["metrics"]
                    verify(
                        "已求解", f"{m['integrated_lm_nh']:.4f} nH", f"{m['integrated_cm_pf']:.5f} pF"
                    )
                else:
                    verify("停止评分", *v["quality"]["reasons"])
                    if v["quality"]["coordinates_mm"]:
                        verify(v["context"]["affected_reference"], "125.000", "76.000")
                if width == 1380:
                    copied()
            verify(*(f"{v['p95_ms']:.2f}" for v in values["timing"].values()))
            print(f"{width}px controls OK", flush=True)
        browser.close()
    if errors or external:
        raise RuntimeError((errors, external))
    return {"widths": len(WIDTHS), "links": len(links), "external_requests": 0, "page_errors": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chrome", type=Path)
    parser.add_argument("--screenshots", action="store_true")
    parser.add_argument(
        "--draft",
        action="store_true",
        help="Permit missing full-wave reports or usage pages during development",
    )
    options = parser.parse_args()
    print(check(options.chrome, options.screenshots, draft=options.draft))
