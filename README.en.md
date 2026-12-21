# PCBPhys · 回流探针

[中文](README.md) · [Download v0.7.0](https://github.com/Eric98712/PCBPhys/releases/download/v0.7.0/PCBPhys-0.7.0.zip) · [Quick start](#quick-start) · [Guide](GUIDE.md) · [Streaming API](docs/stream.md) · [Validation](docs/v0.7.md) · [GPL-3.0-only](LICENSE)

**Fast PCB physics evaluation for AI-assisted hardware design and open-source EDA.**

Two routes can pass DRC and still differ in crosstalk and voltage drop. An AI router needs to compare those effects without running a full 3D simulation after every edit.

**PCBPhys** builds passive networks from copper, traces and vias in EasyEDA Pro (`.eprj3` / `.epcb2`), KiCad (`.kicad_pcb`) or explicit geometry. Its **Python API and persistent JSONL interfaces** support signal integrity (SI), power integrity (PI), return paths and steady-state heating.

PCBPhys marks violations in a separate report and leaves the layout untouched. If a reference plane has a gap or a load change reverses a ranking, it returns **`abstain`** with coordinates or conflicting load cases.

## Batch SI, PI, DC and thermal analysis

For this [four-layer example](examples/board/mixed.json), PCBPhys reads one board and computes the clock line’s S parameters and eye diagram, the DC drop on the 3.3 V rail and the transfer impedance from the load to the sense port. The v0.7.0 C++17 backend took **84.70 ms** including board input, the median of five runs on our test machine.

![The SPI clock trace, receiver eye, rail drop and transfer impedance on a four-layer PCB](docs/board-feedback.svg)

The report flags a **20.32 mm** section of SPI_CLK where the impedance reaches **78.33 Ω**. At 5 Gb/s, the receiver eye height is **0.880 V**, below the 0.94 V target. The calculation completed (`status=ok`) and the board missed its limits (`verdict=fail`).

> [Report preview](docs/mixed.png) · [Raw JSON](artifacts/physics/mixed.json) · [S parameters](artifacts/physics/mixed.s2p) · Open `artifacts/physics/mixed.html` in the extracted release to inspect the curves and seven markers.

[examples/physics.jsonl](examples/physics.jsonl) runs that board and seven other examples in one process. Each line is an independent task. The thermal example uses two parallel copper strips.

```jsonl
{"id":"mixed","task":"board/mixed.json"}
{"id":"polygon","task":"planes/polygon.json"}
{"id":"sensitivity","task":"planes/sensitivity.json"}
{"id":"heating","task":"thermal/electrothermal.thermal"}
{"id":"return","task":"bounce/shared.json"}
{"id":"radiation","task":"emi/return.json"}
{"id":"capacitor","task":"devices/decap.json"}
{"id":"windings","task":"calibration/windings.json"}
```

See the [quick start](#quick-start) to run the batch or inspect [all eight responses](artifacts/physics/responses.jsonl).

## Connect a routing agent

PCBPhys has three persistent interfaces. Write one UTF-8 JSON line to stdin, flush and read one line from stdout.

| Interface | Task and input |
| --- | --- |
| `physics` | Run mixed analyses. Supply a file path or object in `task`. |
| `stream` | Check traces, vias, returns and sampling windows. Use `path` for a file or `task` for an object. |
| [`feedback.stream`](docs/candidates.md) | Compare a board or trace edit against a fixed baseline, ports and frequency band. |

### A trace crosses a slot in the ground plane

Start `python -m pcbphys.stream --root examples`. Send this [single-trace task](examples/si/split.json) with an additional local return-path check at 100 MHz.

```json
{"id":"gap-1","path":"si/split.json","local_check_hz":100000000}
```

The trace crosses a gap in `B.Cu` at **(125, 76) mm**. The channel model requires a continuous reference, so PCBPhys withholds the S parameters. A separate local model estimates the added inductance. Here are the relevant response fields.

```json
{
  "id": "gap-1",
  "status": "abstain",
  "metrics": null,
  "quality": {"reasons": ["reference_gap"], "coordinates_mm": [125, 76]},
  "local_diagnostic": {
    "status": "ok",
    "supplementary_only": true,
    "metrics": {"quantity": "slot_excess_nh", "value_nh": 1.9177489775554941}
  }
}
```

The slot adds about **1.918 nH** in the local model. The flag `supplementary_only=true` keeps this estimate separate from the channel result. At 2 GHz the slot is too large relative to the wavelength for the local approximation, so that check also abstains.

<details>
<summary>Compare routes and check an ADC sampling window</summary>

Start a comparison using near-end crosstalk (NEXT). Each new board is compared with the original specified at startup.

```sh
python -m pcbphys.feedback.stream examples/coupling/partial-4.json --boards examples/coupling/boards --metric next
```

Send the KiCad board with a wider gap.

```jsonl
{"id":"wider-gap","board":"partial-4-wide.kicad_pcb"}
```

Peak NEXT drops from 8.225% to 2.564%. In the [response](docs/feedback.stream.result.schema.json), `status` is `ok` and `result.metrics.direction` is `lower`. If the baseline fails the model checks, PCBPhys skips the candidate and returns `result.candidate_evaluated=false`.

To check the far end during a [sampling window](docs/sampling.md) from 1.95 to 2.05 ns, send this line to `pcbphys.stream`.

```jsonl
{"id":"sense","path":"si/sampling.json","sampling_windows":[{"id":"clock","port":"far","start_ps":1950,"stop_ps":2050,"limit_v":0.001}]}
```

The worst interference in the window is about 0.236 mV, below the 1 mV limit. The field `worst_case_budget` can be `within`, `exceeded`, `uncertain` when numerical variation could change the decision, or `not_requested` when there is no limit.

</details>

### Read the results

- **Check each row.** Read `result.metrics.direction` only for an `ok` comparison. For a `partial` board report, inspect `result.analyses` individually. Preserve the reason for `abstain` and leave missing metrics unset.
- **Check the marker type.** A marker can pinpoint a trace section outside its impedance limits. A receiver marker identifies where the interference was observed. The source may be elsewhere.
- **Check exit codes by interface.** For `stream`, `feedback.stream` and `review`, code `0` means all rows completed, `3` means at least one abstention with no input errors and `2` means invalid or empty input. A `physics` batch can exit with `0` even when an individual row is invalid.

<details>
<summary>Batch mode, JSON Schema and thread settings</summary>

```sh
python -m pcbphys.stream --root examples --input examples/evaluations.jsonl --stats
python -m pcbphys.stream --schema request
python -m pcbphys.stream --schema result
```

The [nine requests](examples/evaluations.jsonl) yield seven results and two abstentions. Expect exit code `3`. The [responses](artifacts/stream/examples.jsonl) go to stdout and `--stats` sends totals to stderr. See the [request schema](docs/stream.request.schema.json) and [response schema](docs/stream.result.schema.json).

The `pcbphys.stream` fields `provenance` and `evaluation_sha256` help identify inputs, software versions and results. When running several processes, consider `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1` and `OMP_NUM_THREADS=1` to limit the number of threads per process.

</details>

### Compare layouts with an uncertain receiver load

If a vendor cannot provide a full parasitic model, solve the passive board network and specify a range of receiver capacitances. Compare both layouts at the same load, then check whether the preferred layout changes across the range.

![The two layouts exchange rank as the receiver capacitance changes. In a separate sampling study three passing test points miss a peak near 2.79 pF.](docs/receiver-sweeps.svg)

- **Left, coupled traces.** Keep trace lengths and gap fixed. Split a 12 mm parallel run into two 6 mm sections separated by 16 mm of ideal isolation. At 0.5 pF the far-end interference rises from 8.17% to 13.00% of the open-circuit source voltage. At 5 pF it drops from 2.10% to 1.52%. Given only the range 0.5–5 pF, PCBPhys reports `load_reversal` with [two opposing cases](artifacts/coupling/candidates/sections.jsonl).
- **Right, analog sampling.** With a 0.30 mm gap, the error stays below 1 mV at 2, 5 and 10 pF during the 3.15–3.25 ns window. A [continuous search from 2 to 10 pF](artifacts/stream/caprange-check.json) finds **1.056 mV** near 2.79 pF. Widening the gap to 0.80 mm reduces the worst case to **0.394 mV**.

### Performance in v0.7.0

In the [streaming benchmark](https://github.com/Eric98712/PCBPhys/blob/v0.7.0/artifacts/stream/timing.json), 32 different geometries averaged **36.18 ms** per request with full-response caching disabled. Moving the sample window on a fixed trace averaged **2.21 ms** over 128 requests. Each figure is the median batch time over seven runs divided by the row count, including JSON processing and excluding process startup.

The DC solver can reuse the port impedance matrix `Z` and sensing matrix `H`. Extracting the shared-return example took about 1.22 s. With only the currents changing, [100,000 load cases](https://github.com/Eric98712/PCBPhys/blob/v0.7.0/artifacts/throughput.json) took **33.2 ms** in total. Of those, 82,528 passed numerical checks.

| Test | Python | C++17 (`--core`) |
| --- | ---: | ---: |
| EasyEDA Pro, four analyses including board input | 111.37 ms | **84.70 ms** |
| KiCad pair, four-port S parameters and DC drop | 333.35 ms | **109.86 ms** |
| Six-layer power structure, steady-state DC and heat | 15.95 s | **4.81 s** |

[These benchmarks](https://github.com/Eric98712/PCBPhys/blob/v0.7.0/artifacts/physics/reference.json) used Windows x86-64 and single-threaded linear algebra. The first two rows are medians of five warm runs. The thermal example ran once. Timings exclude startup and report output.

## Supported analyses

| Analysis and docs | Results |
| --- | --- |
| **SI**<br>[si](docs/si.md) · [eye](docs/eye.md) · [s4p](docs/s4p.md) | Impedance, RLGC, S parameters, step response, TDR, PRBS7 eye height and width |
| **PI**<br>[pdn](docs/pdn.md) · [planes](docs/planes.md) | Self and transfer impedance, bands above target, peak sensitivity to R/L/C, ground bounce |
| **Returns and vias**<br>[loop](docs/loop.md) · [transition](docs/multilayer.md) | Added slot inductance, external via barrel inductance, return current split, reference continuity and stubs |
| **Partial inductance**<br>[Model](docs/magnetic.md) · [Four-layer pair](examples/board/magnetic.json) | Signed self and mutual terms for selected pad-to-pad DC current fields. Compare combinations of board paths with external closure excluded. |
| **Coupling**<br>[coupling](docs/coupling.md) · [caprange](docs/caprange.md) | Mutual C and L, NEXT/FEXT, worst in-window error and corresponding load |
| **DC and heat**<br>[DC](docs/physics.md) · [sensing](docs/analog.md) · [thermal](docs/thermal.md) | Voltage drop, copper loss, current density, Kelvin sense error, layer temperatures and thermal resistance matrix |
| **Loads**<br>[loads](docs/loads.md) · [devices](docs/devices.md) · [calibration](docs/calibration.md) | Passive load comparisons, single-resonance fits to measured S1P, calibration and group holdouts |
| **Boards**<br>[board](docs/board.md) · [EasyEDA](docs/jlceda.md) · [KiCad](docs/kicad.md) | Net selection, trace and pad locations, HTML and Touchstone export |
| **EMI**<br>[emi](docs/transients.md) | Far-field estimates for small loops and short common-mode conductors |

### How heating changes current sharing

[Two parallel copper strips](examples/thermal/electrothermal.thermal) carry a total of 8 A. Applying an extra 100 mW of heat to strip A raises its resistance and shifts some current into B. At steady state the peak temperature reaches **58.21 °C** and the current in B rises from **3.922 A to 3.986 A**.

![Temperature distribution, branch currents and Joule losses in two parallel copper strips](docs/copper-heating.svg)

## Quick start

Use a 64-bit Python 3.11 or newer environment. Once dependencies are installed, these examples run offline without an EDA application, external field solver or C++ compiler.

```sh
git clone https://github.com/Eric98712/PCBPhys.git
cd PCBPhys
python -m pip install .
```

### 1. Run a batch and compare routes

```sh
python -m pcbphys.physics --root examples examples/physics.jsonl
python examples/compare_routes.py
```

The first command runs the eight tasks shown above. Omit `examples/physics.jsonl` to read stdin instead. The second command [compares five routing changes](examples/compare_routes.py) and prints the following lines.

```text
wide  ok  NEXT 8.225% -> 2.564% (lower)
slot  abstain  reference_gap on In1.Cu at (125, 76) mm
tighter  ok  receiver peak higher
segmented  abstain  load_reversal
wider  ok  receiver peak lower
```

### 2. Generate a board report

```sh
python -m pcbphys.board examples/board/mixed.json -o run/mixed.json --html run/mixed.html --touchstone run/mixed.s2p
python -m pcbphys.board examples/board/kicad.json -o run/kicad.json --html run/kicad.html --touchstone run/kicad.s4p
```

The current source tree includes a [populated four-layer example](examples/board/assembly/placed.json). Select terminals by reference and pin, such as `J1.1`. The reader resolves plated holes, plane cutouts and traces directly from the project. A local SI request can select an isolated straight section of a longer routed net. Its result applies only to that section. See the [board guide](docs/board.md) for pad IDs, automatic selection and DC refinement.

For KiCad projects with repeated pad numbers, slots or arcs, inspect the [physical pad IDs and obstacles](docs/engineering.md) first. Add `--auto-mesh 1600000` to try alternate DC and magnetic meshes within a node limit and record each attempt.

```sh
python -m pcbphys.board examples/board/assembly/placed.json -o run/placed.json --html run/placed.html
```

Open `run/mixed.html` for the four-layer example or `run/kicad.html` for the KiCad pair. The `.s2p` and `.s4p` files contain two-port and four-port S parameters respectively.

**What happens at a bend, branch or via?** In the current source tree, [`route`](docs/route.md) follows a single-ended net across layers. It maps missing reference copper and marks every section that meets the local SI checks. The [four-layer example](examples/board/assembly/tree.json) has 70.10 mm of traces. Six sections covering 52.79 mm yield local impedance and delay. Expand the report to see why the other intervals were excluded.

```sh
python -m pcbphys.board examples/board/assembly/tree.json -o run/tree.json --html run/tree.html
python -m pcbphys.board examples/board/assembly/via-route.json -o run/via-route.json --circuit --touchstone run/via-route.s2p
```

The [six-layer example](examples/board/assembly/via-route.json) supplies ports and a lumped via model. Its two-port response depends on those assumptions. Local results remain available without the model. The existing `si` checks for the full net still apply.

<details>
<summary>EasyEDA Pro projects and the thermal example</summary>

```sh
python -m pcbphys.jlceda solve examples/jlceda/step.jlc -o run/step.json --html run/step.html
python -m pcbphys.review --root examples --input examples/jlceda/review.jsonl --stats
python -m pcbphys.thermal examples/thermal/electrothermal.thermal --field -o run/thermal.json
```

The `step.jlc` task specifies the EasyEDA Pro project, board, net and eye requirements. The [review batch](docs/review.md) includes a reference slot and exits with code `3`. Open `artifacts/review/index.html` in the extracted release to compare uniform and stepped lines, a shared supply, a six-layer differential pair and the slot. The final command exports the temperature field.

</details>

## Validation and limits

![Near-end crosstalk for two gaps on a four-layer KiCad board. Lines show PCBPhys and circles show fine-grid openEMS results.](docs/spacing.svg)

The [KiCad traces](examples/coupling/boards/) run in parallel for 12 mm with matched 50 Ω terminations. Widening the gap from 0.27 to 0.67 mm reduces peak NEXT from **8.225% to 2.564%** in PCBPhys and **8.545% to 2.636%** in fine-grid [openEMS](artifacts/coupling/reference/multiport.json). Both simulations normalize to the incident wave.

| Check | Result |
| --- | --- |
| [192 layout comparisons](docs/coupling-validation.md) | Under shared quasi-TEM assumptions, the default model ranked 146 cases. All agreed with an independent implementation. It abstained on the other 46. |
| [Rectangular power planes](docs/pdn-reference.md) | Maximum relative difference of about 0.0635% across 490 complex impedances compared with a finite-volume solution. |
| ngspice eyes and sampling | With shared line parameters and the finest time step, the maximum pointwise difference across three eyes was 19.05 µV. All 24 window decisions agreed. |
| [C++17 and NumPy](artifacts/pdn/adaptive.json) | All 106,258 pointwise decisions and 125 markers matched across 100 synthetic tasks. |
| [Third-party measurements](validation/README.md) | On a held-out 50 mm line, mean absolute S₂₁ errors were 0.023 dB in magnitude and 1.60° in wrapped phase over 0.1–6 GHz. For three held-out seven-turn coils, calibration reduced the mean absolute percentage error from 4.08% to 1.84%. |

**PCBPhys is intended for design screening and layout comparisons.** Public measurements cover specific structures and observables. The project’s own boards have no corresponding bench measurements. These results cannot establish accuracy across board families or support hardware sign-off.

- **Boards and channels.** Examples cover two, four and six layers. The eye model assumes straight quasi-TEM sections, a continuous reference and matched ports. It excludes complete layer transitions, active transceivers, random jitter and protocol qualification.
- **Power and emissions.** Projected board ports require adjacent rectangular EasyEDA Pro planes. [Standalone polygon tasks](docs/planes.md) support holes, antipads and enclosed slots shared by both planes. The outer edges and openings must match. Whole-board full-wave analysis of complex packages and arbitrary pours is outside the scope. EMI results are for screening only.
- **Frequency and time resolution.** Discrete sweeps can miss narrow peaks. The openEMS cases above stopped at about 3.75 ns before reaching the −100 dB residual energy target.

## Architecture and documentation

Python reads designs, validates requests, runs analyses and generates reports. The Python reference implementation is the default. Supported commands can load the [C++17 solver library](docs/native-core.md) with `--core`.

- [Guide](GUIDE.md) · [Module documentation and JSON schemas](docs/)
- [Examples](examples/) · [Offline reports](artifacts/) · [Validation methods](docs/validation.md) · [Reproduction steps](docs/release.md)
- [Software checks](artifacts/quality.json) · [Evidence audit](artifacts/checks.json) · [Contributing](CONTRIBUTING.md) · [Issues](https://github.com/Eric98712/PCBPhys/issues)

Copyright © 2026 PCBPhys contributors. Original code, examples and documentation are distributed under GNU GPL v3.0 only, without warranty. [Third-party material](THIRD_PARTY.md) retains its original terms.
