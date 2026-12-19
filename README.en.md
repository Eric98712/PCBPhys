# PCBPhys · 回流探针

**Fast, local SI/PI feedback for PCB layout tools and AI agents.** [中文](README.md) · [Releases](https://github.com/Eric98712/PCBPhys/releases) · [GPL-3.0-only](LICENSE)

Does another 0.4 mm of clearance reduce crosstalk? Does that recommendation survive uncertainty in the receiver capacitance?

PCBPhys reads supported KiCad layouts, EasyEDA Pro folder projects or explicit geometry and evaluates passive electrical models. A Python API and newline-delimited JSON interface report physical quantities, changes from a fixed design, and reasons for withholding a decision. Reports can locate a missing reference plane, an impedance violation or the observation port where a limit was exceeded. The solver leaves PCB files unchanged.

## Development snapshot

The [offline review](artifacts/review/index.html) covers five synthetic EasyEDA Pro boards. Open the downloaded file locally to switch between single-ended and differential eyes, compare self and transfer impedance or vary nine component assumptions. [Eye preview](artifacts/review/step.png) · [PDN preview](artifacts/review/plane.png) · [Results](artifacts/review/results.json). These features postdate the published v0.6.0 archive.

Use 64-bit Python 3.11+ in the source directory. External tools and a compiler are optional for these commands.

```sh
python -m pip install .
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

For the interactive viewer, unzip the [full release](https://github.com/Eric98712/PCBPhys/releases/download/v0.6.0/PCBPhys-0.6.0.zip) and open `artifacts/coupling/index.html` in a browser. The local viewer and detailed modeling notes are in Chinese.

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

Local median round trips were 8.20 ms for moving an overlap, 63.13 ms for changing the gap and 73.67 ms for changing the gap with a shared RC range. Each group used 32 distinct proposals at 61 frequencies. With two fixed boards, 100 receiver changes at 161 frequencies took 1.77 ms each at the median. The timings exclude process startup and baseline construction. Testing both bare copper and assumed solder mask at higher resolution with the RC range took 957.26 ms at the median. [Geometry benchmark](artifacts/coupling/candidates-timing.json) · [Load benchmark](artifacts/coupling/loads-timing.json). Windows 11, i5-12490F, Python 3.13.9, single-threaded linear algebra.

- The [C++17 SI library](docs/native-si.md) evaluates two- and four-port S matrices, cascades and full PRBS7 periods from prepared sections. The four [benchmarks](artifacts/eye/native.json) showed a 2.25–3.37× speedup with prepared sections. On a four-layer EasyEDA Pro coupon, median [round-trip latency](docs/review.md) fell from 9.53 to 5.89 ms across 61 bit rates. Python still extracts the geometry and solves the 2D fields on a cache miss.
- The optional [C++17 adaptive sweep](docs/native.md) reduced the median warm PDN evaluation from 7.01 to 2.21 ms for five ports and 587 frequencies. Rebuilding geometry on every call took 9.72 ms with NumPy and 4.27 ms with C++. Across six tasks the median speedup with cached geometry ranged from 2.04× to 7.20×. A separate EasyEDA Pro [round trip](docs/review.md), including board reads and JSON transport, fell from 10.83 to 5.60 ms.
- The standalone [C++17 API](native/pdn/adaptive.hpp) computes impedance peaks, sampled excess bands and observation coordinates without Python. [100 synthetic tasks](artifacts/pdn/adaptive.json) matched the NumPy verdicts, with 106,258 pointwise checks and 125 marker comparisons. The [standalone example](artifacts/pdn/standalone.json) also compares nine capacitor and mounting inductance scenarios. These checks have no hardware calibration.
- Examples cover two-, four- and six-layer boards. PCB import needs a saved stackup and copper fills. DC conduction is isothermal. The coupled-line solver uses quasi-TEM transmission lines with locally straight, parallel conductors and continuous ideal references. Channel eyes support lossless and broadband loss models. The matched NRZ eye excludes random jitter, active I/O, BER and protocol qualification. PDN analysis requires two adjacent, intact, coincident rectangular planes and explicit terminations. The EasyEDA Pro reader supports controlled coupons with saved solid copper.
- The three [ngspice eye comparisons](docs/eye.md) share extracted line parameters. The largest waveform deviation at the finest sampling level was 19.05 µV. The [independent PDN finite-volume calculation](docs/pdn-reference.md) differed by at most 0.0635% across 490 complex impedance values, rounded. Both checks compare simulations.
- Of [192 fixed comparisons](artifacts/coupling/reference/survey-results.json), the default model ranked 146, agreeing in direction with a separate numerical implementation under the same quasi-TEM assumptions. Refinement resolved 3 more. The others remained unranked.
- Independent checks include ngspice and 24 openEMS port excitations. The 3D cases include finite launches without de-embedding and stopped at about 3.75 ns before reaching the −100 dB residual energy criterion. Frequency sampling can miss narrow peaks. [Public measurements](validation/README.md) concern other structures. No matching hardware measurements are available for this pair. These comparisons do not establish hardware accuracy or design sign-off.

[Reproduction guide](docs/release.md) · [Software checks](artifacts/quality.json) · [Evidence audit](artifacts/checks.json) · [Contributing](CONTRIBUTING.md) · [Issues](https://github.com/Eric98712/PCBPhys/issues)

Copyright © 2026 PCBPhys contributors. Distributed under [GNU GPL version 3 only](LICENSE), without warranty. [Third-party material](THIRD_PARTY.md) retains its original terms.
