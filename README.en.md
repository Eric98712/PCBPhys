# PCBPhys · 回流探针

**Fast PCB physics evaluation for AI design loops and open-source EDA**

[中文](README.md) · [Download v0.7.0](https://github.com/Eric98712/PCBPhys/releases/download/v0.7.0/PCBPhys-0.7.0.zip) · [Quick start](#quick-start) · [Agent API](#connect-an-agent) · [Guide](GUIDE.md) · [Validation notes](docs/v0.7.md) · [GPL-3.0-only](LICENSE)

Does splitting 12 mm of parallel routing into two shorter sections reduce interference? With a 0.5 pF receiver, the change **raises the peak by 59%** in the example below. With 5 pF, the same edit **lowers it by 28%**.

PCBPhys builds passive networks from copper, traces and vias on supported EasyEDA Pro and KiCad boards or from explicit geometry. It evaluates signal and power integrity, return paths and steady-state heating. Send candidate layouts through Python or newline-delimited JSON to get physical quantities, coordinates and a comparison against the original. **If the model assumptions fail or a plausible load reverses the ranking, the solver returns `abstain` with evidence.** It leaves the board untouched.

![SPI_CLK reaches 78.33 Ω on the narrow section. The eye height is 0.880 V, the 2 A drop is 36.9 mV and the peak transfer impedance at SENSE is 281.4 mΩ.](docs/board-feedback.svg)

On this synthetic four-layer board, the C++17 backend took **84.70 ms** on our test machine to read the board and run all four analyses (median of five warm runs). All four completed (`status=ok`) and exceeded their limits (`verdict=fail`), producing seven markers.

[Report preview](docs/mixed.png) · [Source data](artifacts/physics/mixed.json) · Open `artifacts/physics/mixed.html` in the extracted release. The drawing overlays layers and exaggerates trace widths.

| Design step | Question | Typical use |
| --- | --- | --- |
| EDA DRC | Do gaps, nets and drills meet the rules? | Catch layout errors |
| **PCBPhys** | Which edits help under the same load and limits? | Rank edits and flag missing data |
| 3D EM and lab tests | How do finite planes, launches and real parts alter the result? | Check critical features and model limits |

## When a single score would be misleading

**A · The better layout depends on the receiver.** Keep the trace lengths at 50 and 80 mm and the edge gap at 0.27 mm. Split a 12 mm coupled section into two 6 mm sections with 16 mm of ideal isolation in between. Each row uses **the same load for both layouts**. The percentages are peak victim voltage relative to the open-circuit source over 61 frequencies from 1.85 to 2.15 GHz.

| Load | 1 × 12 mm | 2 × 6 mm | Effect |
| --- | ---: | ---: | --- |
| 1 MΩ ∥ 0.5 pF | 8.17% | 13.00% | Higher |
| 1 MΩ ∥ 2 pF | 8.25% | 6.02% | Lower |
| 1 MΩ ∥ 5 pF | 2.10% | 1.52% | Lower |

Receiver capacitance changes the phase of the reflections. Contributions from the two sections can reinforce or cancel each other. Given only a 0.5–5 pF range, PCBPhys reports `load_reversal` and returns two opposing examples without an overall ranking. [Terminations](docs/loads.md) · [Sweep data](artifacts/coupling/loads.json)

![A shows the two transfer curves crossing. In B the 0.30 mm gap exceeds 1 mV near 2.79 pF despite passing at all three marked test values.](docs/receiver-sweeps.svg)

**B · Three passing spot checks can miss a violation.** In a separate analog sampling study, the 0.30 mm gap stays below 1 mV at 2, 5 and 10 pF. Searching the full 2–10 pF range reveals **1.056 mV** near 2.79 pF in the 3.15–3.25 ns sampling window. Widening the gap to 0.80 mm brings the worst case down to **0.394 mV**. [Range search and circuit checks](artifacts/stream/caprange-check.json)

The wider gap wins on worst-case error. At exactly 5 pF the narrower gap performs better.

**What if no vendor model is available?** Extract the board response and leave the receiver variable. With a known RC range, compare both layouts under the same load. With only passivity known, check the allowed reflection region at the specified frequencies. A measured S1P can support a single-resonance fit. The catalog includes one documented DC shunt and five illustrative models. Unknown package parasitics remain unknown.

## Quick start

Use a fresh 64-bit Python 3.11+ environment with access to dependencies or a local cache. These examples run offline after installation, without an EDA application, external field solver or C++ compiler.

```sh
git clone https://github.com/Eric98712/PCBPhys.git
cd PCBPhys
python -m pip install .
python -m pcbphys.board examples/board/mixed.json -o run/mixed.json --html run/mixed.html --touchstone run/mixed.s2p
python examples/compare_routes.py
```

Open `run/mixed.html` to inspect the [four-layer coupon](examples/board/mixed.json). The [comparison script](examples/compare_routes.py) evaluates five candidates on your machine.

```text
wide  ok  NEXT 8.225% -> 2.564% (lower)
slot  abstain  reference_gap on In1.Cu at (125, 76) mm
tighter  ok  receiver peak higher
segmented  abstain  load_reversal
wider  ok  receiver peak lower
```

The slot on `In1.Cu` breaks the continuous-reference assumption. The solver reports the location and withholds the channel result. A separate model can estimate the local inductance added by a rectangular slot.

## Connect an agent

### Compare one board revision at a time

Start a [persistent comparison session](docs/candidates.md) with a fixed baseline, frequency band and near-end crosstalk metric. Each candidate is compared with the original, even after a successful change.

```sh
python -m pcbphys.feedback.stream examples/coupling/partial-4.json --boards examples/coupling/boards --metric next
```

Write one UTF-8 JSON line to stdin, flush and read one line from stdout. These two requests are followed by selected fields from their actual responses, formatted for readability.

```jsonl
{"id":"wider-gap","board":"partial-4-wide.kicad_pcb"}
{"id":"slot","board":"partial-4-slot.kicad_pcb"}
```

```json
{
  "id": "wider-gap", "status": "ok",
  "result": {
    "metric": "next", "units": "1", "metrics": {"direction": "lower"},
    "scenarios": [{
      "baseline": {"readout": {"value": 0.08225380524110242}},
      "candidate": {"readout": {"value": 0.025635759042524606}}
    }]
  }
}
```

```json
{
  "id": "slot", "status": "abstain",
  "result": {
    "metrics": null, "reasons": ["candidate_abstained"],
    "scenarios": [{"candidate": {
      "reasons": ["reference_gap"], "affected_reference": "In1.Cu",
      "coordinates_mm": [125.0, 76.0]
    }}]
  }
}
```

Read `result.metrics.direction` only for `ok`. Here `next` is an amplitude ratio, so 0.02564 means about 2.56%. Preserve the reason, location or conflicting loads for an abstention. In board reports, distinguish a trace violation from an observation port. A marker at a receiver alone cannot identify the cause.

<details>
<summary>Python API, batch input and exit codes</summary>

```python
import json
from pathlib import Path
from pcbphys.feedback.stream import CandidateStudy

base = Path("examples/coupling")
study = CandidateStudy(
    json.loads((base / "partial-4.json").read_bytes()),
    base_dir=base,
    boards=base / "boards",
    metric="next",
)
for line in (base / "candidates/boards.jsonl").read_bytes().splitlines():
    row = study.evaluate(line)
    result = row["result"]
    if row["status"] == "ok":
        print(row["id"], result["metrics"]["direction"])
    elif row["status"] == "abstain":
        print(row["id"], result["reasons"])
    else:
        print(row.get("id"), row["error"])
```

[Request schema](docs/feedback.stream.request.schema.json) · [Response schema](docs/feedback.stream.result.schema.json) · [Responses with opposing load scenarios](artifacts/coupling/candidates/sections.jsonl)

Use `--input` to read a file and `--stats` to send statistics to stderr. Both batches below include an abstention and exit with code 3.

```sh
python -m pcbphys.feedback.stream examples/coupling/contiguous.json --load examples/coupling/loads/band.load --input examples/coupling/candidates/sections.jsonl --stats
python -m pcbphys.review --root examples --input examples/jlceda/review.jsonl --stats
```

| Exit code | `feedback.stream` and `review` |
| --- | --- |
| 0 | All rows completed. A budget may still be exceeded. |
| 3 | Valid input with one or more abstentions |
| 2 | Invalid input or an empty batch |

</details>

### Mix different physics tasks in one process

```sh
python -m pcbphys.physics --root examples examples/physics.jsonl
```

[Eight requests](examples/physics.jsonl) exercise seven task types. Omit the final file argument to read stdin. This interface reports errors per row. Inspect [each reply](artifacts/physics/responses.jsonl) even if the process exits successfully. `status=ok` means the computation finished. For tasks with limits, read `result.verdict` for a budget decision. For `partial` reports, inspect `result.analyses` individually and preserve missing values.

## What you can evaluate

### Five EasyEDA Pro test boards

Open `artifacts/review/index.html` in the full release to switch boards, locate trace and pad IDs and compare nine component assumptions.

| Board | Limit or setup | Result |
| --- | --- | --- |
| Four-layer uniform trace | 5 Gb/s, eye height ≥ 0.94 V | 0.960 V, pass |
| Four-layer width step | Same eye target, 50 ± 7 Ω | [78.33 Ω and 0.880 V](artifacts/review/step.png). Marks the 20.32 mm narrow section and the receiver. |
| Shared supply | Transfer impedance from digital load to sense port ≤ 25 mΩ | [281.4 mΩ near 13.07 MHz at SENSE](artifacts/review/plane.png) |
| Six-layer buried pair | 2.5 Gb/s on L3, referenced to L2 and L4 | 0.975 V, pass |
| Four-layer reference slot | Continuous reference copper required | Gap on L2 at (34.29, 24.13) mm. Eye calculation withheld. |

[Batch responses](artifacts/review/review.jsonl) · [S2P](artifacts/physics/mixed.s2p) · [S4P](artifacts/physics/kicad.s4p)

### KiCad traces compared with openEMS

![Near-end crosstalk on a four-layer coupon. Lines show PCBPhys and circles show fine-grid openEMS samples.](docs/spacing.svg)

With 12 mm of overlap and 50 Ω terminations, increasing the gap from 0.27 to 0.67 mm reduces peak NEXT from **8.225% to 2.564%** in PCBPhys and **8.545% to 2.636%** in fine-grid openEMS. Both are simulations normalized to the incident wave. The comparison covers 141 shared frequencies from 0.25 to 2 GHz. Circles mark every tenth sample. [Boards](examples/coupling/boards/) · [Four-port data](artifacts/coupling/reference/)

### How heat redistributes current

![Two parallel copper strips carry 8 A. Applying another 100 mW to strip A increases current in B by about 64 mA. Peak temperature reaches 58.21 °C.](docs/copper-heating.svg)

Apply another 100 mW to strip A in the [parallel copper example](examples/thermal/electrothermal.thermal). Each iteration updates resistance with temperature, solves for branch currents and feeds Joule heating back into the thermal model. With total current held at 8 A, strip B goes from **3.922 A to 3.986 A**. Electrical losses in the strips and connecting resistors increase by about 8.8 mW.

<details>
<summary>Recompute the temperature field and explore three additional design decisions</summary>

```sh
python -m pcbphys.thermal examples/thermal/electrothermal.thermal --field -o run/thermal.json
```

- **Sense polarity.** Injecting 1 A at port B of a [shared copper sheet](docs/analog.md) gives −31.68 µV nearby and +7.98 µV farther away. Keeping the sign matters for differential measurements.
- **Sampling time.** In a [different sampling study](docs/sampling.md), increasing capacitance from 2 to 10 pF reduces the full waveform peak from 68.58 to 31.55 mV. The worst error in the 1.95–2.05 ns window rises from 0.020 to 1.594 mV.
- **Adding a return via.** Replacing one return via with a symmetric pair reduces local inductance by 0.241 or 0.192 nH under two boundary assumptions. Both meet a 0.05 nH improvement target. Raising the target to [0.22 nH](artifacts/loop/via-uncertain.json) leads to an abstention.

</details>

## Models and interfaces

```mermaid
flowchart LR
    A["EasyEDA Pro · KiCad · JSON"] --> B["Extract geometry and ports<br/>Check assumptions"]
    B --> C["Python or C++17<br/>Reuse fields, meshes and channels"]
    C --> D["Check numerical sensitivity<br/>Compare scenarios and limits"]
    B -->|Unsupported| E["Reason and location"]
    D -->|Unresolved| E
    D --> F["Metrics and markers<br/>JSON · HTML · S2P / S4P"]
```

| Task | API | Outputs |
| --- | --- | --- |
| Net selection | [`board`](docs/board.md) · [`jlceda`](docs/jlceda.md) | Net ranking, board digest, source IDs and markers |
| TDR and eyes | [`si`](docs/si.md) · [`eye`](docs/eye.md) | Impedance, RLGC, S parameters, step response, TDR, PRBS7 eye height and width |
| Coupling and ADC inputs | [`coupling`](docs/coupling.md) · [`caprange`](docs/caprange.md) | Mutual C and L, NEXT/FEXT, worst sample error and its load |
| DC and Kelvin sensing | [`solve`](docs/contract.md) · [`ranges`](docs/ranges.md) | Voltage drop, loss, current density, signed errors and worst cases over load ranges |
| Returns and vias | [`loop`](docs/loop.md) · [`transition`](docs/multilayer.md) | Slot and via inductance, return current split, planes and stubs |
| PDN | [`pdn`](docs/pdn.md) · [`planes`](docs/planes.md) | Self and transfer impedance, excess bands and peak shifts with R/L/C |
| Heat and DC feedback | [`thermal`](docs/thermal.md) | Layer maps, thermal resistance matrix, hot spots and current split |
| Ground bounce and EMI | [`bounce` / `emi`](docs/transients.md) | Peak bounce for given R/L paths and drives, far fields from small loops and short common-mode wires |
| Load models | [`loads`](docs/loads.md) · [`devices`](docs/devices.md) | Shared RC or passive one-port loads, model cards with sources and single-resonance S1P fits |
| Data checks | [`s4p`](docs/s4p.md) · [`calibration`](docs/calibration.md) | Four-port checks, group holdouts, per-sample errors and limits on reuse |

## How fast is each iteration?

**Change the operating point.** The DC solver reduces a layered copper and via-wall model to port impedance $Z$ and sensing matrix $H$. With geometry, materials, loads and probes fixed, a new current vector $I$ gives port drops $ZI$, sense offsets $HI$ and loss $I^{\mathsf{T}} Z I$. Extracting the shared-return example took about 1.22 s. Reusing its matrices for [100,000 current combinations](artifacts/throughput.json) took **33.2 ms**. Numerical checks accepted 82,528 rows and withheld the rest. All rows used the same board.

**Change the geometry.** A 2D field solve supplies cross-section parameters for a cascade of transmission lines. Editing one length in a 64-section balanced cascade reuses 63 sections and recomputes six merges. Changing a width needs a new field solution. A different board triggers connectivity and reference checks. The [C++17 library](docs/native-core.md) runs the numerical kernels. Python handles CAD interpretation, dispatch, calibration and reporting.

| Task | Python | C++17 | Scope |
| --- | ---: | ---: | --- |
| [Move sample window](artifacts/core/signal.json) | 1.085 ms | **0.834 ms** | Reuse channel, 31 trials |
| Edit one section width | 20.24 ms | **14.82 ms** | Reuse other sections, 31 trials |
| [PDN, 5 ports, 587 points](artifacts/pdn/backend.json) | 8.00 / 10.83 ms | **2.31 / 4.75 ms** | Reuse / rebuild, 61 runs each |
| [EasyEDA Pro, four checks](artifacts/physics/reference.json) | 111.37 ms | **84.70 ms** | Read and solve, 5 runs |
| KiCad, S4P and DC | 333.35 ms | **109.86 ms** | Read and solve, 5 runs |
| Six-layer DC and heat | 15.95 s | **4.81 s** | Mesh and solve, one run |

Windows x86-64, single-threaded linear algebra. Repeated timings in the table are warm medians for the specified coupons and exclude startup and file output. [JSON round trips](docs/review.md) are measured separately.

<details>
<summary>Build the optional C++17 backend or call it directly</summary>

```sh
python tools/build_core.py --fetch-eigen
python -m pcbphys.physics --core build/core/pcbphys_core.dll --root examples examples/physics.jsonl
```

The first command allows a verified Eigen 3.4.0 download. Use `--eigen DIR` for local headers. On Linux or macOS, use the library path printed by the build. Omit `--core` for the Python reference implementation. C++17 and C99 interfaces are also available. [Standalone example](native/core/examples/line.cpp)

</details>

## What has been verified?

| Check | Reference | Finding |
| --- | --- | --- |
| Numerical | [192 layout comparisons](docs/coupling-validation.md) under shared quasi-TEM assumptions | The default model ranked 146, all in agreement. Refining the mesh resolved 3 more of the 46 abstentions with matching directions. |
| 3D EM | [24 openEMS port excitations](artifacts/coupling/reference/multiport.json) | Two gaps and three mesh levels. Both the fine-grid and fast models show lower NEXT at the wider gap. |
| Circuit | ngspice eyes and sampling windows | Shared line parameters. At most 19.05 µV pointwise difference across three eyes at the finest sampling. All 24 window budget decisions agree. |
| Grid | [Finite-volume rectangular PDN](docs/pdn-reference.md) | About 0.0635% maximum relative difference over 490 complex impedances |
| Backend | [C++ versus NumPy](artifacts/pdn/adaptive.json) | 100 synthetic tasks, 106,258 matching pointwise decisions and 125 matching markers |
| Bench data | Printed coils by turn count | MAPE on three held-out seven-turn coils fell from 4.08% to 1.84%. Error rose on the three-turn training group. |
| Bench data | [Public mTRL kit](validation/README.md), held-out 50 mm line | Mean absolute S₂₁ error of 0.023 dB in magnitude and 1.60° in wrapped phase at 0.1–6 GHz |

### Scope and limits

- **Hardware.** Bench data cover specific structures and observables. Our own coupons have no corresponding bench measurements. Results cannot establish hardware sign-off or accuracy across board families.
- **CAD.** Examples span two, four and six layers. Candidate net identification is heuristic. Confirm ports, stackup, copper thickness and excitation. EasyEDA Pro support covers controlled geometries. Complex packages and arbitrary whole-board pours remain outside its scope.
- **Channels.** Eyes assume straight, piecewise quasi-TEM lines, continuous references and matched ports. Full layer-changing channels, active I/O, random jitter and protocol qualification are excluded.
- **Power and emissions.** Projected ports in board reports require an adjacent rectangular EasyEDA Pro plane pair. Standalone polygon tasks accept two coincident planes without holes. Sensitivity indicates local change. Radiation results only screen risk.
- **Sampling.** Discrete frequency sweeps can miss narrow peaks. The coupled-line openEMS cases retained the launches and stopped at about 3.75 ns with the −100 dB residual energy criterion still unmet.

[Reproduction guide](docs/release.md) · [Software checks](artifacts/quality.json) · [Evidence audit](artifacts/checks.json) · [Contributing](CONTRIBUTING.md) · [Issues](https://github.com/Eric98712/PCBPhys/issues)

Copyright © 2026 PCBPhys contributors. Original code, examples and documentation are distributed under GNU GPL v3.0 only, without warranty. [Third-party material](THIRD_PARTY.md) retains its original terms.
