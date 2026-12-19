# Data sources and licenses · 数据来源与许可

The PCBPhys contributors release their original software, examples and documentation under [GPL-3.0-only](LICENSE). Copyright © 2026 PCBPhys contributors. Third-party materials retain their own terms. The project does not claim ownership of the underlying measurements. Attribution here does not imply endorsement.

本项目原创代码、示例和文档按 [GNU GPL 第 3 版](LICENSE)发布。下列第三方材料保留原有权利和许可。文献中的数字用于对照，不代表作者认可本项目。硬件数据、数值模拟和模型预测在报告中分开标记。

## Bundled measurements

- **Ziad Hatab, SMA-PCB-mTRL-kit**. The [VNA data](validation/measurements/mtrl/) are preserved from [commit 031c6947](https://github.com/ZiadHatab/SMA-PCB-mTRL-kit/tree/031c6947e991b8d8807231ca0fbf627c27d32279), Copyright (c) 2023 Ziad. See the [original MIT license](validation/measurements/mtrl/LICENSE) and [per-file checksums](validation/measurements/mtrl/provenance.json). The calibration, plots and comparisons in PCBPhys are separate analyses.
- **Minh Huy Nguyen and Handy Fortin Blanchette**, [Optimizing AC Resistance of Solid PCB Winding](https://doi.org/10.3390/electronics9050875), *Electronics* 9(5), 875 (2020). [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [CSV](benchmarks/data/windings.csv) transcribes geometry and selected values from the study, including Tables 5–6, into named columns with explicit units. [Recomputed values](docs/windings.md) are identified separately.
- **Mainak Jas et al.**, [Biplanar Nulling Coil System for OPM-MEG Using Printed Circuit Boards](https://doi.org/10.3390/s25092759), *Sensors* 25(9), 2759 (2025). [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Selected published dimensions and resistance readings are reorganized with additional calculations in the [coil analysis](docs/assembly-evidence.md). The [upstream hardware](https://github.com/opm-martinos/opm_coils/tree/3a7d5fead86a9eb3120f1b81cd4e45369cc902d0/hardware) has a [separate CERN-OHL-S-2.0 license](https://github.com/opm-martinos/opm_coils/blob/3a7d5fead86a9eb3120f1b81cd4e45369cc902d0/hardware/LICENSE). Those hardware design files are not distributed here.

[Grouped measurement checks](docs/calibration.md) reuse the winding measurements and SMA-PCB-mTRL-kit data above. The group definitions, predictions and residuals are PCBPhys analyses. The four-wire import workflow accepts user measurements under a separate protocol. Files supplied by users remain local unless users choose to share them.

## Device assumptions

The [device catalog](src/pcbphys/devices/catalog.py) quotes the ULRG3-2512-0M50-FLFSLT nominal DC resistance and tolerance from the [published shunt reference](validation/README.md). It supplies no vendor simulation files. The other five cards and the [example one-port data](examples/devices/reference.s1p) are synthetic. Package names and identifiers are used for identification only. Verify the terms for any additional local model before redistribution.

## Optional native dependencies

- [Eigen 3.4.0](https://gitlab.com/libeigen/eigen/-/tree/3.4.0) provides sparse factorizations and small dense matrix operations. The unified build defines `EIGEN_MPL2_ONLY` and uses Eigen's [MPL 2.0](https://www.mozilla.org/MPL/2.0/) headers. The source distribution and wheel do not bundle these headers. The opt-in `--fetch-eigen` build step checks the upstream archive hash and retains its license notices in the local build tree.
- The 2D field solver uses LP64 BLAS/LAPACK routines supplied by the host. Python sessions obtain function pointers from the installed SciPy package and check the signatures. Standalone callers provide a compatible function table and are responsible for the chosen implementation and its redistribution terms.

## Other numerical references

- [Shunt voltage samples](validation/measurements/kelvin.csv) are numerical readings from Table 1 of Analog Devices, [Optimize High-Current Sensing Accuracy by Improving Pad Layout of Low-Value Shunt Resistors](https://www.analog.com/media/en/analog-dialogue/volume-46/number-2/articles/optimize-high-current-sensing-accuracy.pdf). [Thermal samples](validation/measurements/thermal.csv) use the four cases reported by Adam and Brooks in [TRM Case Study 2](https://www.adam-research.de/pdfs/TRM_CaseStudy2.pdf), Tables 1–2. PCBPhys uses selected numerical facts in its own unit conversions and comparisons. See [the analysis](validation/README.md). Copyright in the original texts, illustrations and layouts remains with their respective owners. No paper PDFs are included.
- [KiCad demo-board studies](docs/native-windows.md) record numerical results and local straight-line parameters extracted for comparison. Their original projects are not included. The examples under [examples](examples/) are test structures provided by PCBPhys.
- Python packages, KiCad, Gmsh, ngspice, openEMS and other external tools retain their respective licenses. Install them separately as needed. The wheel contains PCBPhys code and its license. The full archive also contains the examples, documentation and numerical records.
