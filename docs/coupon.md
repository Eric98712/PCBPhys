# 四线直流试片 D0

[KiCad 板文件](../examples/coupon/four_wire.kicad_pcb) · [求解任务](../examples/coupon/four_wire.json) · [原始 DRC 报告](../examples/coupon/four_wire.drc-report) · [七项复核测试](../tests/test_coupon.py) · [盲测操作](blind.md)

**这是一张未投产的试片草图。** 三条互相绝缘的导电路径共用一块 60 × 44 mm 双层板。电流源接两侧大焊盘，电压表接靠内的小焊盘。正面即可完成所有接线。B 的电流经两个过孔走背面中段。下图是 KiCad 渲染，尚无实物读数。

![正面十二个触点与各自的极性标注](../examples/coupon/top.png)

[背面两孔之间的铜条](../examples/coupon/back.png)

## 接线和几何

KiCad 坐标以 mm 表示。正面朝上，x 向右、y 向下。板框左上角在 (100, 60)，右下角在 (160, 104)。若夹具从板框左上角定位，将各 x 减 100，各 y 减 60。

| 通道 | F+ 注流 | S+ 采样 | S− 采样 | F− 回流 |
| --- | --- | --- | --- | --- |
| CAL | TP1 (104, 70) | TP2 (114, 66) | TP3 (146, 66) | TP4 (156, 70) |
| A | TP5 (104, 84) | TP6 (114, 80) | TP7 (146, 80) | TP8 (156, 84) |
| B | TP9 (104, 98) | TP10 (114, 94) | TP11 (146, 94) | TP12 (156, 98) |

每个测试点只有一个 1 号焊盘。载流焊盘为 3 × 3 mm，采样焊盘为 1.5 × 1.5 mm。焊盘开阻焊窗，不开钢网。两根 0.4 mm 宽的采样支线从主线中心向上延伸 4 mm。任务把整个 F 焊盘处理为理想等势接触，把 S 焊盘处理为不取电流的面积平均观测。实际探针面积和载流夹持方式需随实验记录。

- **CAL 用于检查方阻。** 主线宽 2 mm，取样支线中心距 32 mm，名义为 16 方。忽略支线的均匀条解析值为 7.88114 mΩ。单个长度只能估算有效方阻，不能同时辨识电阻率、成品铜厚与端部误差。需要拟合斜率和截距时，应再准备不同长度的校准件。
- **A 用于检查缩颈和扩散电阻。** 主线宽 2 mm，x 从 125 到 135 的线段标称宽 0.5 mm。相邻宽走线带半圆端帽，实际等宽窄段短于 10 mm。按相交铜形的并集求解，不能直接把整段 10 mm 都按 0.5 mm 代入方阻公式。
- **B 用于检查层间连接。** (125, 98) 的 V1 从正面到背面，(135, 98) 的 V2 从背面返回正面。两面走线宽度均为 2 mm，过孔焊环外径 1.6 mm，孔内径按 0.5 mm 解释。报告对两个孔都按 F.Cu 到 B.Cu 定义正方向。正向电流时孔电流等幅反号。B 与 CAL 的差还包含落盘扩散和背面铜条差异，不能简单除以二当作单孔壁电阻。

## 设计态试算

两层铜厚均假设为 35 µm，铜层中心距 1.565 mm，单边孔铜 25 µm，铜温统一为 20 °C，电阻率为 1.724 × 10⁻⁸ Ω·m。温度和厚度是任务输入。没有使用实测数据进行拟合。下面的电流只用于仿真示例，不构成实际载流许可。

| 通道 | 两载流端之间 Z，mΩ | 四线读数 H，mΩ | +100 mA 时取样，µV | 最后两档 H 之差，µΩ |
| --- | ---: | ---: | ---: | ---: |
| CAL | 12.06063 | 7.87752 | 787.75 | 0.81 |
| A | 18.38812 | 14.20501 | 1420.50 | 15.41 |
| B | 13.35935 | 9.17622 | 917.62 | 7.91 |

最大边长按 0.5、0.25、0.125 mm 逐级缩小。表中最后一列反映网格敏感性，不能当作实物误差上界。另以 0.25、0.125、0.0625 mm 复算得到 7.87782、14.21036、9.17855 mΩ。读数精度取决于真实铜厚、孔铜、温度、端接和仪表条件。三通道在本等温直流模型中的交叉项为零。若实测出现相互影响，应检查共用仪器回路、夹具漏电和自热。

### 如何区分孔壁假设和工艺变化

上表为默认轴向孔壁。[薄壳任务](../examples/coupon/four_wire_shell.json)保留孔周电流。按[薄壳报告](../artifacts/four_wire_shell.json)，CAL 与 A 不变，B 为 **9.24467 mΩ**，比[轴向报告](../artifacts/four_wire.json)高 68.46 µΩ。在 100 mA 时对应约 6.85 µV 的差别。这个差别可能被镀铜厚度、局部几何和接触复现性盖过。若要用实物区分模型，应在看读数前同时封存两组预测和仪表不确定度预算。

[示例工艺扫描](../artifacts/coupon_sweep.json)将两层铜厚同步设为 30 或 40 µm、单边孔铜设为 20 或 30 µm、铜温设为 20 或 50 °C。八种组合下，轴向模型 A/CAL 约 1.80323，B/CAL 约 1.11530 至 1.23931。比例消除了部分共同材料变化，B 仍对孔铜相对面铜厚度敏感。这里没有规定板厂公差或概率分布。运行 `python -m benchmarks.coupon_sweep` 可复现。

## 复算与封存

从项目根目录运行。测量前先确认实际工艺和试件编号，预先登记容差、工况与不确定度预算。下面的编号仅用于演示。每次冻结使用全新目录。

```powershell
$env:PYTHONPATH = "src"
$python = ".\.venv\Scripts\python.exe"
& $python -m pcbphys solve examples/coupon/four_wire.json -o artifacts/coupon-d0.json
if ($LASTEXITCODE -ne 0) { throw "检查求解报告或输入问题，暂不冻结" }
& $python -m pcbphys.blind freeze artifacts/coupon-d0.json trial-A --port A --observation A --board-family D0 --batch-id demo --specimen-id demo01 --variant A --task-id neck --role dry_run
& $python -m pytest -q tests/test_coupon.py
```

对每个通道独立封存，端口与观测都选相同的 `CAL`、`A` 或 `B`。冻结使用对应的单位电流列，其他端口电流为零。仿真中的 `all_forward` 和 `all_reverse` 用于检查叠加和极性。台架建议先按通道逐个接线，其余端子悬空，避免多台仪器通过保护地或负端串接试片。

1. 把 CAL 单独记为校准件。若用它修正方阻，保留名义工艺的原始报告，再用修正参数另存校准后报告，在读取 A 和 B 前分别冻结。几何、孔壁与接触参数的任何事后修改都进入诊断记录。
2. 确认夹具、仪器量程与反向激励条件。用小电流先检查零点、噪声、热漂移和换向后的稳定时间。固定电压表引线，记录实际有符号电流和电压，按正向、反向、恢复正向的顺序采集。用 (V₊−V₋)/(I₊−I₋) 抵消稳定的热电偏置。
3. 只将空白测量表、[测量人员接线页](../examples/coupon/wiring.md)和同目录的 `top.png` 连同预定实验条件交给测量人。此页包含预测值，不应混入盲测资料。开盲时保留每次重新接触、重复读数和温度记录，见[四线盲测工具](blind.md)。同一块板的三条路径不能当作三个独立制造批次。

## 文件和设计规则边界

板文件采用 KiCad 8 格式。保留同目录的 [fp-lib-table](../examples/coupon/fp-lib-table) 和 `CouponPads.pretty`，以便核对本地焊盘定义。原生 KiCad 10.0.8 在这张独立 PCB 上执行了以下检查，退出码为 0，报告中违规项和未连接项均为 0。启用的检查范围以[原始报告](../examples/coupon/four_wire.drc-report)为准，默认忽略项列在 `ignored_checks`。本次未运行原理图一致性比对，也没有板厂规则、加工公差或实际测温结果。

```powershell
$kicad = "D:\eda\bin\kicad-cli.exe"
& $kicad pcb drc --format json --severity-all --exit-code-violations -o artifacts/coupon-check.drc-report examples/coupon/four_wire.kicad_pcb
& $python examples/coupon/generate.py artifacts/coupon-regenerated
```

[生成器](../examples/coupon/generate.py)只重建板文件与本地焊盘定义，不改求解任务。改版后应重新核对焊盘、端口、孔径口径、探针落点、阻焊开窗、铜层中心距和实际夹具净空，重新运行原生检查和数值校验。
