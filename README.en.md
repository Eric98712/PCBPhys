# PCBPhys · 回流探针

**Fast, local SI/PI feedback for PCB layout tools and AI agents.** [中文](README.md) · [Releases](https://github.com/Eric98712/PCBPhys/releases) · [GPL-3.0-only](LICENSE)

Does another 0.4 mm of clearance reduce crosstalk? Does that recommendation survive uncertainty in the receiver capacitance?

PCBPhys reads supported KiCad layouts, EasyEDA Pro folder projects or explicit geometry and evaluates passive electrical and steady-state thermal models. A Python API and newline-delimited JSON interface report physical quantities, changes from a fixed design, and reasons for withholding a decision. Reports can locate a missing reference plane, an impedance violation or the observation port where a limit was exceeded. The solver leaves PCB files unchanged.

## PCBPhys 0.7.0

![Four-layer coupon with S parameters, DC drop, PRBS7 eye and PDN impedances](docs/mixed.png)

Unzip the [complete release](https://github.com/Eric98712/PCBPhys/releases/download/v0.7.0/PCBPhys-0.7.0.zip) and open `artifacts/physics/mixed.html` locally. The [four analyses](docs/board.md) share one board and report separate limits and coordinates. The sample has 36.943 mV of drop at 2 A, an eye height of 0.88005 V at 5 Gb/s and a peak transfer impedance of 281.41 mΩ at the sense port. Seven markers locate the relevant geometry and observations. The [offline viewer](artifacts/review/index.html) compares five synthetic EasyEDA Pro boards and nine component assumptions.

The [new analyses and validation notes](docs/v0.7.md) cover candidate net discovery, S2P and S4P export, [polygonal PDN and resonance sensitivity](docs/planes.md), [thermal resistance and electrothermal iteration](docs/thermal.md), [ground bounce and radiation estimates](docs/transients.md), [component models](docs/devices.md) and [measurement holdouts](docs/calibration.md).

Use 64-bit Python 3.11+ in the source directory. External tools and a compiler are optional for these commands.

```sh
python -m pip install .
python -m pcbphys.board examples/board/mixed.json -o run/mixed.json --html run/mixed.html --touchstone run/mixed.s2p
python -m pcbphys.physics --root examples examples/physics.jsonl
```

Omit the final input path in the last command to process one JSON request per line on stdin. Check each [response](artifacts/physics/responses.jsonl). `status=ok` means the computation finished. Read `verdict` and `markers` for budget failures, inspect individual analyses for `partial` results and preserve the reason for each `abstain`.

### Eye and PDN examples

```sh
python -m pcbphys.jlceda solve examples/jlceda/step.jlc -o run/step.json --html run/step.html
python -m pcbphys.jlceda solve examples/jlceda/plane.jlc -o run/plane.json --html run/plane.html
python -m pcbphys.review --root examples --input examples/jlceda/review.jsonl --stats
```

At 5 Gb/s the uniform and stepped traces give eye heights of 0.95954 V and 0.88005 V. The stepped trace has a 78.33 Ω section. The shared supply example reaches 281.41 mΩ at the sense port near 13.071 MHz against a 25 mΩ target. A port marker locates an observation. Identifying the responsible component requires further evidence. The last command reads [seven requests](examples/jlceda/review.jsonl) and returns [three passes, three failures and one abstention](artifacts/review/review.jsonl). The missing reference plane produces exit code 3.

## KiCad coupling comparison

![Near-end crosstalk on a four-layer coupon with two different gaps. Solid curves are from PCBPhys and circles are fine-grid openEMS samples.](docs/spacing.svg)

The two surface traces overlap for 12 mm. Increasing the edge gap from 0.27 to 0.67 mm reduces peak NEXT from **8.225% to 2.564%** in the fast model and **8.545% to 2.636%** in the fine-grid openEMS model. The comparison uses 50 Ω ports and 141 common samples from 0.25 to 2 GHz. Markers show every tenth openEMS sample. Both are simulations. [Boards](examples/coupling/boards/) · [Four-port data](artifacts/coupling/reference/) · [Figure source](tools/readme_figure.py)

## Run your first comparison

Use a clean 64-bit Python 3.11+ environment. Installation needs access to the dependencies or a local cache. The example runs offline without KiCad or an external field solver.

```sh
git clone https://github.com/Eric98712/PCBPhys.git
cd PCBPhys
python -m pip install .
python examples/compare_routes.py
```

The [example](examples/compare_routes.py) reads two KiCad revisions, then solves three explicit routing proposals. It computes the following results locally.

```text
wide  ok  NEXT 8.225% -> 2.564% (lower)
slot  abstain  reference_gap on In1.Cu at (125, 76) mm
tighter  ok  receiver peak higher
segmented  abstain  load_reversal
wider  ok  receiver peak lower
```

**Why abstain?** The slot interrupts the reference plane at the reported coordinate. For the segmented case, splitting 12 mm of overlap into two 6 mm sections increases peak receiver voltage from 8.17% to 13.00% with 0.5 pF. With 5 pF, the same edit reduces the peak from 2.10% to 1.52%. Both layouts see the same 1 MΩ parallel RC load in each comparison. Voltage is relative to the open-circuit source over 1.85–2.15 GHz. [Input assumptions](examples/coupling/loads/band.load) · [Results and witnesses](artifacts/coupling/candidates/sections.jsonl)

For the interactive viewer, unzip the [full release](https://github.com/Eric98712/PCBPhys/releases/download/v0.7.0/PCBPhys-0.7.0.zip) and open `artifacts/coupling/index.html` in a browser. The local viewer and detailed modeling notes are in Chinese.

## Use it from Python

From the repository root, keep the baseline, material assumptions and load fixed. Only the candidate geometry changes.

```python
import json
from pathlib import Path
from pcbphys.feedback.stream import CandidateStudy

base = Path("examples/coupling")
study = CandidateStudy(
    json.loads((base / "contiguous.json").read_bytes()),
    load=json.loads((base / "loads/band.load").read_bytes()),
)
for line in (base / "candidates/sections.jsonl").read_bytes().splitlines():
    reply = study.evaluate(line)
    if reply["status"] == "ok":
        print(reply["id"], reply["result"]["metrics"]["direction"])
    elif reply["status"] == "abstain":
        print(reply["id"], reply["result"]["reasons"])
    else:
        print(reply["id"], reply["error"])
```

The equivalent command below expects three input lines. For a long-lived process, omit `--input`, write one UTF-8 JSON line to stdin and flush, then read a complete response line from stdout. The example exits with code 3 because one design cannot be ranked. Code 0 means all proposals were ranked. Code 2 indicates invalid input or an empty batch.

```sh
python -m pcbphys.feedback.stream examples/coupling/contiguous.json --load examples/coupling/loads/band.load --input examples/coupling/candidates/sections.jsonl --stats
```

[Request schema](docs/feedback.stream.request.schema.json) · [Response schema](docs/feedback.stream.result.schema.json) · [Board proposals](examples/coupling/candidates/boards.jsonl) · [Candidate API](docs/candidates.md)

| Question | Interface |
| --- | --- |
| PRBS7 eye height, width and impedance limits | [`pcbphys.eye`](docs/eye.md) |
| Multiport PDN impedance against a target curve | [`pcbphys.pdn`](docs/pdn.md), [C++17 backend](docs/native.md) |
| Read-only EasyEDA Pro extraction or mixed eye and PDN jobs | [`pcbphys.jlceda`](docs/jlceda.md), [`pcbphys.review`](docs/review.md) |
| DC drop, shared returns, Kelvin sensing or bounded currents | [`solve`](docs/contract.md), [`ranges`](docs/ranges.md) |
| Impedance, TDR, coupled traces or sampling windows | [`si`](docs/si.md), [`coupling`](docs/coupling.md) |
| Reference gaps, layer changes or return vias | [`loop`](docs/loop.md), [`transition`](docs/multilayer.md) |
| Unknown parallel RC or passive one-port receivers | [`pcbphys.loads`](docs/loads.md) |
| Mixed tasks or external four-port evidence | [`pcbphys.stream`](docs/stream.md), [`pcbphys.s4p`](docs/s4p.md) |

## Performance and scope

The [unified C++17 library](docs/native-core.md) accelerates sparse DC, electrostatic cross sections, RLGC, symmetric and unequal line cascades, step responses, TDR, crosstalk, loaded sampling windows and uncertain terminations. It also provides PRBS7, PDN, sparse thermal, transient and harmonic field calculations. Python still handles task validation, CAD semantics, initial planar triangulation, quality gates and reporting. Omit `--core` to run the reference path.

With a C++17 compiler installed, run the following from the source root. The first command allows a verified Eigen 3.4.0 download. Use `--eigen DIR` for local headers and substitute the printed library path on Linux or macOS.

~~~sh
python tools/build_core.py --fetch-eigen
python -m pcbphys.stream --core build/core/pcbphys_core.dll --root examples --input examples/sampling-windows.jsonl --stats
~~~

- The paired in-process measurements cover [signal paths and edits](artifacts/core/signal.json), [fields](artifacts/core/field.json), [loads](artifacts/core/loads.json) and [DC](artifacts/core/dc.json). Separate round trips include JSON transport for [layout edits](artifacts/coupling/candidates-timing.json), [receiver changes](artifacts/coupling/loads-timing.json) and [EasyEDA Pro review](docs/review.md).
- The [C++17 SI library](docs/native-si.md) evaluates two- and four-port S matrices, cascades and full PRBS7 periods. The [adaptive PDN sweep](docs/native.md) reduced the median warm evaluation from 8.00 to 2.31 ms for five ports and 587 frequencies. Rebuilding geometry on every call took 10.83 ms with NumPy and 4.75 ms with C++.
- The standalone [C++17 API](native/pdn/adaptive.hpp) computes impedance peaks, sampled excess bands and observation coordinates without Python. [100 synthetic tasks](artifacts/pdn/adaptive.json) matched the NumPy verdicts, with 106,258 pointwise checks and 125 marker comparisons. The [standalone example](artifacts/pdn/standalone.json) also compares nine capacitor and mounting inductance scenarios. These checks have no hardware calibration.
- Examples cover two-, four- and six-layer boards. PCB import needs a saved stackup and copper fills. The regular DC solver assumes uniform temperature. Electrothermal tasks require explicit cooling conditions. The coupled-line solver uses quasi-TEM transmission lines with locally straight, parallel conductors and continuous ideal references. Channel eyes support lossless and broadband loss models. The matched NRZ eye excludes random jitter, active I/O, BER and protocol qualification. The rectangular and polygonal PDN solvers require two intact, coincident planes and explicit terminations. The EasyEDA Pro reader supports controlled coupons with saved solid copper.
- The three [ngspice eye comparisons](docs/eye.md) share extracted line parameters. The largest waveform deviation at the finest sampling level was 19.05 µV. The [independent PDN finite-volume calculation](docs/pdn-reference.md) differed by at most 0.0635% across 490 complex impedance values, rounded. Both checks compare simulations.
- Of [192 fixed comparisons](artifacts/coupling/reference/survey-results.json), the default model ranked 146, agreeing in direction with a separate numerical implementation under the same quasi-TEM assumptions. Refinement resolved 3 more. The others remained unranked.
- On a [published set of winding measurements](docs/calibration.md), the mean absolute percentage error on the held-out seven-turn group went from 4.08% to 1.84%. The fit is specific to the given experiment. The custom coupons have no corresponding hardware measurements.
- Independent checks include ngspice and 24 openEMS port excitations. The 3D cases include finite launches without de-embedding and stopped at about 3.75 ns before reaching the −100 dB residual energy criterion. Frequency sampling can miss narrow peaks. [Public measurements](validation/README.md) concern other structures. No matching hardware measurements are available for this pair. These comparisons do not establish hardware accuracy or design sign-off.

[Reproduction guide](docs/release.md) · [Software checks](artifacts/quality.json) · [Evidence audit](artifacts/checks.json) · [Contributing](CONTRIBUTING.md) · [Issues](https://github.com/Eric98712/PCBPhys/issues)

Copyright © 2026 PCBPhys contributors. Distributed under [GNU GPL version 3 only](LICENSE), without warranty. [Third-party material](THIRD_PARTY.md) retains its original terms.
