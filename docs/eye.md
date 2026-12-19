# 标准化无源通道眼图

固定激励、端接和采样方式，用同一组条件比较不同走线。程序只读取 PCB，输出独立的 JSON 和离线 HTML。眼图覆盖单端线路和镜像对称差分对，可选择无损模型或既有的[频变损耗模型](si-physics.md)。

**眼高、眼宽属于接收端观测量。** 线段阻抗和参考面缺口各自有独立的定位依据。报告把三者分开显示，不能据此断言某个线段导致闭眼。

## 复现示例

在仓库根目录运行，示例使用 UTF-8 JSON，扩展名为 `.eye`。以下命令适用于已安装本项目的 Python 3.11 及以上环境。首次安装执行 `python -m pip install .`。

~~~sh
python -m pcbphys.eye solve examples/eye/control.eye -o run/eye/control.json --html run/eye/control.html
python -m pcbphys.eye solve examples/eye/step.eye -o run/eye/step.json --html run/eye/step.html
python -m pcbphys.eye solve examples/eye/buried-6.eye -o run/eye/buried-6.json --html run/eye/buried-6.html
python -m pcbphys.eye solve examples/eye/closed.eye -o run/eye/closed.json --html run/eye/closed.html
python -m pcbphys.eye solve examples/eye/split.eye -o run/eye/split.json --html run/eye/split.html
~~~

最后一条命令预期退出码为 **3**。跨槽结构不符合连续参考面假设。其他四条预期退出码均为 **0**，包括有物理指标超限的通道。退出码 **2** 表示任务、文件或输出路径错误。程序只接受独立的 `.json` 和 `.html` 输出文件，并检查输入重名和文件链接。未给出 `-o` 时，JSON 写至标准输出。只需指标时可使用 `--summary`，该选项与 `--html` 互斥。

| 任务 | 码率 / 边沿 | 眼高 | 零阈值眼宽 | 预期结果 |
|---|---|---:|---:|---|
| [两层等宽线](../examples/eye/control.eye) | 5 Gb/s · 70 ps | 0.998230 V | 0.999783 UI | 满足示例限值 |
| [两层收窄段](../examples/eye/step.eye) | 5 Gb/s · 70 ps | 0.923791 V | 0.990721 UI | 眼高低于 0.95 V，第 2 段偏离 50 Ω 超过 10 Ω |
| [四层表面线对](../examples/eye/surface-4.eye) | 2.5 Gb/s · 280 ps | 0.861568 V | 0.998380 UI | 约 90.97 Ω，满足示例差分限值 |
| [六层内层线对](../examples/eye/buried-6.eye) | 2.5 Gb/s · 280 ps | 0.856583 V | 0.996474 UI | 约 86.91 Ω，偏离 100 Ω 超过 10 Ω |
| [100 mm 有损线](../examples/eye/lossy.eye) | 5 Gb/s · 180 ps | 0.596415 V | 0.969350 UI | 低于 0.65 V，仅有长度坐标 |
| [同一有损线提高码率](../examples/eye/closed.eye) | 10 Gb/s · 180 ps | 0 V | 0 UI | 有符号间隔约 −11.41 mV，4 个中心采样点触及或跨过判决阈值 |
| [两层跨槽](../examples/eye/split.eye) | 5 Gb/s · 70 ps | 拒算 | 拒算 | B.Cu，(125, 76) mm |
| [六层内层跨槽](../examples/eye/buried-6-gap.eye) | 2.5 Gb/s · 280 ps | 拒算 | 拒算 | In1.Cu，(125, 76) mm |

表中均采用 1 Vpp 匹配入射摆幅。限值为演示任务自行指定，仅适用于相同激励、采样、端接和材料条件下的比较。四层和六层示例使用既有板上的 AGG 和 VIC 两根等宽线，改用理想反相激励考察其差分通道响应，未修改原板网络。

## 读懂位置标记与结论

以收窄段为例，远端眼高不足时，`markers[].kind=receiver_observation` 标出 F.Cu 上 SIG 的 (150, 76) mm。第二个标记 `section_impedance` 覆盖 (115, 76) 至 (135, 76) mm，来自该段标称阻抗约 67.581 Ω 的独立检查。单独声明眼高限值不会产生线段超标标记。几何越界时，`model_exclusion` 只指出模型不适用的位置。

- `status=ok` 允许读取指标。`verdict` 可为 `pass`、`fail`、`inconclusive`、`not_evaluated`。依次表示全部满足、至少一项明确超限、未能健壮判断、任务未设限值。比对使用未舍入数据。
- `status=abstain` 时，`metrics` 和 `eye` 均为空。读取 `quality.reasons` 检查跨槽、参考铜净空、求解范围、频带或收敛问题。**不要把拒算当成零眼高。**
- `checks` 逐项记录测值、限值、带符号余量与复算变化量。余量为正表示有利。若变化量覆盖通过和超限两侧，单项结论为待复核。变化量来自有限次复算，不能解释成工差包络或严格误差上界。
- `sections` 按激励端到远端的顺序给出标称阻抗、单程时延和沿线偏移。JSON 中 `index` 和 `section` 从 0 开始，HTML 中段号从 1 开始。只有明确超限的观测或线段带有红色标记。
- `locations` 记录图层、网络、图元 ID 和毫米坐标。显式线段无原板定位信息时，`locations=[]`，只给沿线偏移，不猜测板上坐标。位置图仅显示走线中心线，未绘制板外形和铜宽。KiCad 的 Y 轴向下，嘉立创原生坐标默认向上。

## 接口

~~~python
from pathlib import Path
from pcbphys.eye import load_task, solve

path = Path("examples/eye/step.eye")
result = solve(load_task(path), base_dir=path.parent, include_waveform=False)
if result["status"] == "ok":
    print(result["verdict"], result["metrics"]["height_v"], result["metrics"]["width_ui"])
    print(result["markers"])
else:
    print(result["quality"]["reasons"])
~~~

`solve_file(path)` 自动按任务所在目录解析板路径。`render_html(report)` 检查结果摘要，返回无需联网、无需脚本的独立 HTML。常驻进程会缓存二维截面解和求解器源码摘要。修改源码后需要重启进程。输入板字节的 SHA-256 与任务及程序摘要分别记录，便于复核。

KiCad 默认从 X 坐标较小的一端激励，垂直线从 Y 较小的一端激励。显式线段按输入顺序激励。程序无法从无源铜几何推断实际收发方向。需要调换发射端和观测端时，在任务顶层设置 `"reverse": true`。这会翻转分段顺序及首尾坐标，保留线对极性。使用嘉立创适配器时，由适配器按自身任务的 `analysis.reverse` 选择方向。

~~~sh
python -m pcbphys.eye schema task -o run/eye/task.schema.json
python -m pcbphys.eye schema route -o run/eye/route.schema.json
python -m pcbphys.eye schema result -o run/eye/result.schema.json
~~~

任务格式为 `pcbphys.eye/1`。`channel` 是完整的 [SI 任务](si.md)，沿用几何、叠层、频变损耗、匹配电阻和数值设置。必须指定 `edge.rise_ps` 和 `edge.incident_v`，不接受单阶跃的 `edge.window_ps` 和受扰端专用的 `victim`。保留的 `channel.sweep` 便于同一模型执行常规 SI 扫频。眼图直接计算 PRBS 周期谐波，不对展示用的扫频结果插值。

`bitrate_bps` 为 NRZ 比特率。`samples_per_ui` 默认为 256，可选 64 至 4096 之间的 2 的幂。求解器会提高密度以满足每个 10–90% 边沿至少 32 个采样点。超过 4096 点/UI 时拒算。可选 `limits` 至少包含以下一项。

| 字段 | 判定方式 |
|---|---|
| `min_height_v` | 中心眼高下限，单位 V |
| `min_width_ui` | 零阈值共同开口下限，单位 UI，范围为 (0, 1] |
| `max_impedance_error_ohm` | 每段标称阻抗相对参考值的绝对偏差上限，单位 Ω。差分取两倍奇模阻抗与两倍单端参考电阻比较 |

显式线段可以由工程读取器调用 `solve(task, route=source)` 传入位置。该接口检查每段长度、连续性、方向、双线端面和间距。图元 ID 可以跨相邻切片重复。原板来源、铜皮有效性和净空检查由上游读取器负责，单独提供位置数据不能证明参考面连续。KiCad 任务从原文件提取坐标，拒绝外部位置覆盖。

## 波形和数值口径

一个单位间隔 UI 等于比特率的倒数。PRBS7 的初始七位均为 1，按 `b[n+7] = b[n+6] XOR b[n]` 生成完整 127 位序列。每个比特在本 UI 内保持矩形，再用高斯脉冲卷积。频域系数用精确矩形保持因子和位序列的离散傅里叶系数相乘，保留直流项。127 位中有 64 个 1，匹配无损线的周期平均值为入射全摆幅除以 254。

设比特率为 $R_b$，上升时间为 $t_r$，第 $k$ 条谱线频率为 $f_k=kR_b/127$，高斯标准差为 $\sigma=t_r/(2\Phi^{-1}(0.9))$。保留到 $2.2/t_r$ 的谐波，逐频求解无源级联模型，以 $1.8/t_r$ 复核带宽敏感性。对称线对取奇模传输，单线取正向二端口传输。按各段标称单程时延之和 $\tau$ 对齐接收时钟，等效于频域乘 $\exp(j 2\pi f_k \tau)$。在完整位周期上反变换，因此首尾衔接包含前一周期的回波。未按最大开口重新择时，也未去除材料色散和反射造成的时延变化。

- 单端激励以 0 V 为中心，电平为 $\pm V_{pp}/2$。差分激励两根线等幅反相，每根电平为 $\pm V_{pp}/4$，接收量为两线之差。匹配源的开路摆幅是入射摆幅的两倍。
- 眼高取中心处所有逻辑 1 的最低值减去逻辑 0 的最高值。`signed_height_v` 保留符号，`height_v` 下限为零。`sample_margin_v` 单独给出最不利比特到 0 V 的有符号距离。
- 眼宽取每个 UI 内包含中心且所有比特均正确判决的共同连续时间区间。逐条轨迹在首次触及 0 V 处线性插值。任一中心位触及或跨过阈值时眼宽为零。`left_ui`、`right_ui` 以标称中心为零点，闭眼时为空。中心判决失败的计数不能换算为实际误码率。
- `eye.waveform_v` 含一个完整周期，无重复终点。索引 0 对应第 0 位起始边界。眼图把 127 个比特的中心分别对齐，在各自前后 1 UI 上展示波形。
- 质量检查覆盖截面网格、计算域、最高谐波的准 TEM 条件、无源性、互易性、无损能量守恒、直流均值、带宽和两种抽样相位。重复计算保持相同时钟。截面参数、散射系数和归一化波形变化量分别使用 `channel.settings` 中的 `modal_rtol`、`scattering_atol`、`step_atol`，眼宽变化量以 UI 为单位与 `step_atol` 比较。

本工具只覆盖连续理想参考面上的准 TEM 通道与理想突变连接。弯折、过孔、连接器、焊盘和台阶边缘局部三维场需要独立建模。没有主动收发器、噪声、随机抖动、均衡或时钟恢复，未实施任何具体协议的一致性测试。

## 独立计算复核

在 `solve` 命令中加 `--native build/si/pcbphys_si.dll` 可改用[原生 C++17 信号通道](native-si.md)。激励、级联、逆变换和眼图测量由 C++ 完成，数值门限和标记规则与默认路径共用。`python -m pcbphys.eye sections examples/eye/step.eye` 可将三套已求解的截面参数输出给独立程序。见[十二组输入的对照记录](../artifacts/eye/native.json)和[自动测试](../tests/test_eye_native.py)。

[物理测试](../tests/test_eye_physics.py)用逐位高斯脉冲积分核对纯延迟和衰减，再用均匀失配线的多次反射级数核对时域波形。另将差分结果与四端口反相激励的端电压之差比较。[接口测试](../tests/test_eye_contract.py)覆盖拒算、三类标记、原板保护、坐标映射和 HTML 复现。

[ngspice 复核脚本](../benchmarks/external/eye_spice.py)独立生成位序列和分段线性戴维南激励。ngspice 46 使用无损 T 线元件做瞬态积分，匹配电阻和每段标称阻抗、时延与 PCBPhys 相同。预热 24 UI 后取连续两个完整周期，先核对首尾周期的一致性，再把第二个周期与 PCBPhys 的 32,512 个时刻逐点比较。每 UI 的激励采样密度从 64 加密至 128、256 点。

| 通道 | 64 点最大波形差 | 128 点最大波形差 | 256 点最大波形差 | 256 点眼高差 | 256 点眼宽差 |
|---|---:|---:|---:|---:|---:|
| 等宽 | 395.46 µV | 98.99 µV | 2.42 µV | 0.017 µV | 1.34 × 10⁻⁹ UI |
| 收窄 | 381.26 µV | 96.34 µV | 19.05 µV | 0.204 µV | 4.16 × 10⁻⁷ UI |
| 六层内层等效奇模 | 114.55 µV | 28.71 µV | 6.89 µV | 0.010 µV | 5.29 × 10⁻⁸ UI |

[复核记录](../artifacts/eye/reference.json)保存求解器和电路脚本摘要、网表摘要、仿真版本、两周期差异及各级误差。本次共享库报告未找到 `spinit` 启动文件，所用内置电阻、理想源和 T 线元件均正常完成仿真。这个交叉检查验证了给定传输线参数下的时域计算。两套程序共用相同的截面提取结果，六层线对使用奇模等效电路。有损模型、真实板材、器件和实板误差仍需独立验证。

只读复核已存档的摘要与任务数值需要安装开发依赖。独立重跑电路还需要本地 ngspice 共享库。

~~~sh
python -m pip install ".[dev]"
python -m pytest -q tests/test_eye_physics.py tests/test_eye_contract.py tests/test_eye_ngspice.py
python -m benchmarks.external.eye_spice --library /path/to/libngspice.so
~~~

Windows 请将最后一条命令的库路径换成本机 `ngspice.dll`。默认将结果写到标准输出。仅在需要更新已存档复核记录时追加 `--save`。
