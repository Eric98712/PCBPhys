# 直接从 PCB 提取板上部分电感和互感

两条相邻走线各通过 1 A 时，电流方向会改变磁场叠加的结果。在[四层双线试片](../examples/board/magnetic.json)上，两条线各自约为 **59.36 nH**，同向定义的互感约为 **36.38 nH**。若一条送出、一条返回，两段铜合计 **45.94 nH**。改成同向各 1 A，合计 **191.48 nH**。后一个组合对应 2 A 总电流，数值都以指定的组合电流 1 A 归一化。

这些结果只覆盖选中的板铜。元件引脚、封装、焊点、外部电源线、测试夹具和未指定的闭合路径都可能改变实测回路电感。此处用低频直流分布计算磁能，不能据此直接预测开关尖峰、ADC 误码、EMI 或某个频率下的串扰电压。

## 运行和复算

在源码根目录安装 `python -m pip install .`，把输出放到独立目录。工具仅读取 PCB，不修改走线或覆铜。文件夹工程用 `.eprj3` 和工程内的 `pcb` 名选板，也接受单独的 `.epcb2` 或 `.kicad_pcb`。

```sh
python -m pcbphys.board examples/board/magnetic.json -o run/pair.json --html run/pair.html
python -m pcbphys.board examples/board/magnetic-via.json -o run/via.json --html run/via.html
python -m pcbphys.board examples/board/magnetic-six.json -o run/six.json --html run/six.html
```

可追加 `--core build/core/pcbphys_core.dll`。此选项加速直流有限元求解和三角形裁剪。磁场核与矩阵计算使用 NumPy、SciPy 和 FFT。无需另装场求解器。

| 公开板 | 驱动 | 参考结果 |
| --- | --- | --- |
| [两层嘉立创](../examples/board/magnetic-via.json) | 顶层到背面，理想接触，25 μm 孔铜 | 36.394 nH，其中孔筒约 0.356 nH |
| [四层 KiCad](../examples/board/magnetic.json) | 两条 50 mm × 0.4 mm 顶层线，中心距 1 mm，均匀注流 | 自项 59.355 nH，互项 +36.384 nH |
| [六层 KiCad](../examples/board/magnetic-six.json) | PA.1 到 PB.1，20 μm 孔铜 | 32.469 nH，其中孔筒约 0.657 nH |

试片的数字用于回归测试。孔筒项包含所选轴向电流之间的相互作用。它与 [route 的局部均匀孔段外电感](route.md) 使用的电流边界和积分区域不同，两者不可直接相加。

六层试片现在只为受激网络生成直流网格。按原来的两级设置，最终网格从 137199 个节点降到 9319 个，部分电感从 32.46862 nH 变为 32.46696 nH。两种方式均提高到三级并将节点上限设为 800000 后，分别得到 32.46900 nH 和 32.46855 nH。原来的独立 KiCad 读取器只保留同一受激网络后，在两级和三级上都与新入口一致。当前示例把节省的网格预算用于四级校验，得到 32.46901 nH。这个对照检查了网格分配的影响，未验证实物或未激励平面上的感应电流。

## 一份任务需要哪些信息

从 [board 入口](board.md) 复制一个示例。把 `analyses` 中的一个条目设成 `"kind": "magnetic"`。下面以两个同向定义的端口为例。

```json
{
  "kind": "magnetic",
  "contacts": [
    {"id": "a0", "pad_id": "P0A.1", "mode": "uniform"},
    {"id": "a1", "pad_id": "P0B.1", "mode": "uniform"},
    {"id": "b0", "pad_id": "P1A.1", "mode": "uniform"},
    {"id": "b1", "pad_id": "P1B.1", "mode": "uniform"}
  ],
  "ports": [
    {"id": "send", "positive": "a0", "negative": "a1"},
    {"id": "return", "positive": "b0", "negative": "b1"}
  ],
  "modes": {
    "a": {"send": 1},
    "b": {"return": 1},
    "paired": {"send": 1, "return": -1}
  },
  "plating_um": 25,
  "max_partial_nh": {"paired": 50},
  "mutual_limits": [{"modes": ["a", "b"], "max_abs_nh": 40}]
}
```

1. **指定接触面。** `uniform` 在选定焊盘按面积均匀注流。默认的 `ideal` 将接触区设为等势，内部片电流不计。整块焊盘都设成等势时可能低估焊盘内贡献。嘉立创还可以指定焊盘面和接触半径。保留真实层叠、孔铜厚度和孔径依据。嘉立创镀孔要求 `"hole_diameter": "finished_inside"`，KiCad 任务需填写 `plating_um`。
2. **给出端口方向。** 每个端口从正端注入、从负端流出。两端必须能在板上导通。电源、开关节点和地若分属三张网，可各选一个端口，按实际方向组合。无需拆线，工具不会隔着未建模的器件短接两张网。
3. **给出组合。** `modes` 中的系数单位为每安培组合电流对应的端口安培数。省略时每个端口单独激励。最多 12 个端口、24 个组合。多个引脚之间电流比例未知时，可以把多个假设分别计算。不要用板铜结果倒推封装分流。
4. **按需给预算。** `max_partial_nh` 比较指定组合的对角项，`mutual_limits` 比较互感绝对值。预算均由使用者提供。无预算时返回 `not_evaluated`。超限标记指向参与计算的端点，含层、网络和坐标，无法据此定位唯一物理根因。
5. **看数值检查。** `settings` 继承 [直流求解器](physics.md) 的网格设置。`cell_mm` 单独控制磁场细网格。省略时从 0.05 mm 起，结合铜厚、面积和内存预算选取初始值。当投影损失过大或网格变化已占用超过 80% 的允许变化量时，预算允许则自动尝试减半一次。显式指定的尺寸不会被更改。

## 面向 AI 的结果

```sh
python -m pcbphys.physics --root examples
```

每行发一条请求，例如 `{"id":"pair","task":"board/magnetic.json"}`。见 `result.analyses.pair.magnetic`。摘要的矩阵使用 `mode_order`，并带端口方向、焊盘身份、坐标、组合系数、变化量和符号分辨标记。拒算时没有可评分的磁场矩阵。若网格检查未通过，可从 `magnetic_diagnostics` 读取变化最大的端口组合和各项变化。传入 `"summary":false` 可取完整报告。

| 完整结果中 `analyses.<名称>.result` 下的键 | 含义 |
| --- | --- |
| `port_order`、`partial_nh`、`dc_resistance_ohm` | 原始端口顺序、部分电感矩阵和直流电阻矩阵 |
| `mode_order`、`modes_a_per_a`、`mode_matrix` | 按组合换算的矩阵。`self_sum_nh` 与 `mutual_sum_nh` 为每个组合的自项之和、含双倍交叉项的互项之和 |
| `contributions.layer_pairs`、`axial_nh` | 每对铜层与轴向孔筒的贡献之和等于原始端口矩阵。跨层项已含两个方向 |
| `contributions.axial_spans` | 每个通电孔段的坐标、层序、半径和有符号 A/A，方向按该段的起止层 |
| `quality`、`dc_quality` | 网格、投影、各算项的变化，及直流求解器的质量检查 |

几何、材料、温度、接触和端口保持不变时，可只换电流组合。`batch` 一行对应一个组合，只算该组合的板上贡献。`combine` 还计算组合之间的互感。`batch.accepted` 只筛查这些组合的磁场数值稳定性。需要独立的直流支路收敛结论时，把组合写入原任务再求解。

```python
from pcbphys import board
from pcbphys.contract import decode
from pathlib import Path

report = decode(Path("run/pair.json").read_bytes())
model = board.MagneticModel.from_report(report, analysis="pair")
print(model.ports)
rows = model.batch([[1, -1], [1, 1], [1, -0.5]])
for ok, value, change in zip(rows.accepted, rows.partial_nh, rows.change_nh):
    if ok:
        print(round(value, 4), "nH", "Δ", round(change, 4), "nH")
print(model.combine([[1, 0], [0, -1]])["partial_nh"])
```

改变走线、过孔、接触区、端口或层叠时须重新提取。`from_report` 校验报告摘要、板指纹、贡献之和、互易性、半正定性和组合数据。它不会重新打开原工程。

## 如何计算

先通过等温直流有限元求每个端口独立注入 1 A 时的电势。用三角形上的片电导和电势梯度得到矢量片电流。把导体电流密度按单位激励归一化为 $j_i$，坐标用 mm，$j_i$ 的单位为 $\mathrm{mm}^{-2}$。对非磁性自由空间使用 Neumann 积分，输出 nH。

$$
L_{ij}=0.1\iint \frac{j_i(\mathbf r)\cdot j_j(\mathbf r')}{|\mathbf r-\mathbf r'|}\,dV\,dV'
\qquad L_\mathrm{mode}=W L W^{T}
$$

$W$ 每行是一组带符号的端口系数。以 $W=[1,-1]$ 为例，结果为 $L_{11}+L_{22}-2L_{12}$。反向定义任一端口会使相关互项变号，保持实际电流不变时也要同步反向其系数。

- **平面铜。** 三角形与方格按实际交叠面积积分，逐三角形检查面积守恒。电流沿铜厚均匀。相邻单元和自身项使用方格位移分布的分片解析积分，再沿厚度求积。远区按位移展开到四阶。自由空间卷积用双倍零填充 FFT，无周期镜像回卷。
- **稀疏走线。** 网格很大而带电流区域稀疏时，用八点插值递归缩小远场网格，近区恢复原始单元相互作用。每次只处理有限个邻居，保留有限铜厚和原始单元尺寸。
- **孔筒。** 直流分流由实际通孔连接决定。每段用均匀轴向的中壁圆筒，轴向积分使用解析原函数，圆周用数值积分。同轴对数奇异项单独积分，远距异孔使用四阶展开。水平电流与竖直电流正交，点积为零。忽略孔口等势环内的横向电流及镀层厚度方向的变化。
- **适用范围。** 模型固定直流电流分布。未求解随频率变化的集肤、邻近效应、涡流、位移电流、磁性材料或波传播。铜皮开槽、异形铺铜和已连接过孔通过直流分流影响积分。邻层浮空铜不自动充当高频回流。

## 何时拒算

首先要求直流网格、电流守恒、端口电阻和孔电流等检查通过。再分别改变直流网格、磁场网格、孔筒积分阶数（16 与 32）和稀疏近区恢复半径（14 与 18 个格距）。对每个端口和请求的组合，先变换各项差矩阵，再加总变化绝对值。默认允许变化量为 $0.005\ \mathrm{nH}+0.02|L_{ij}|$。另外检查片电流平方积分的投影损失不超过 25%，防止把方向相反的窄线合并后得到虚假的低感值。

`sign_resolved=false` 表示互感量级接近数值分辨能力。预算距离小于变化量或绝对门槛时会保留不确定结论。上述门槛只用于数值筛查，不保证实物误差上限。

| 原因 | 优先检查 |
| --- | --- |
| `dc_basis_unresolved` | 查看 `dc_quality` 和位置标记，针对电流分布加密直流网格 |
| `magnetic_current_underresolved` | 减小 `cell_mm`，确认细线、窄桥和相反方向电流没有被同格平均 |
| `magnetic_refinement_failed` | 查看 `quality.worst` 中变化量最大的项，区分直流、平面网格、插值和孔筒 |
| `magnetic_budget_exceeded` | 降低同时激励的端口数或调整格距。只对数值检查仍通过的结果评分 |

当前限制为 32 个激励涉及的铜层、2048 个通电孔段，每次密集 FFT 最多处理 400 万个网格位置与层、端口的乘积。另有投影、稀疏邻居和直流网格的独立限制。大型铺铜首次求解可能明显慢于细走线。

## 证据

[独立数值对照](../benchmarks/magnetic_reference.py) 对长 20 mm、宽 0.4 mm、厚 35 μm 的导体先解析积分纵向坐标，再直接对截面求积。独立的圆筒基准对一个完整孔做角向积分，对照拆成两段后计算互感的结果。还比较稀疏与密集路径、两种投影实现，以及 [两层、四层和六层的公开结果](../artifacts/physics/reference.json) 中的 `magnetic` 字段。

```sh
python -m pytest -q tests/test_magnetic_kernel.py tests/test_board_magnetic.py
```

这些测试检验实现和模型内的一致性。板级测量还需要固定回流、校准夹具并把仿真端口移动到相同的参考面。
