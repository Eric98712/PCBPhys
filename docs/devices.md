# 器件等效模型和参数来源

[模型卡](../src/pcbphys/devices/catalog.py) · [去耦示例](../examples/devices/decap.json) · [分流器示例](../examples/devices/shunt.json) · [单端口拟合样本](../examples/devices/reference.s1p)

~~~sh
python -m pcbphys.devices --catalog -o run/catalog.json
python -m pcbphys.devices examples/devices/decap.json -o run/decap.json
python -m pcbphys.devices examples/devices/shunt.json -o run/shunt.json
~~~

每张卡记录两端引脚、封装、版本、参考面、参数上下限、频率、温度、直流偏置范围、来源和排除项。示例的工况范围用于测试接口。范围内按固定线性参数计算，不自动推断偏置曲线、交流损耗或温漂。超出有效域返回 `abstain` 且不生成阻抗。缺参数、重复计算安装寄生或支路拓扑不符时拒绝输入。

| ID | 用途 | 数据依据 |
| --- | --- | --- |
| ULRG3-2512-0M50-FLFSLT | 直流分流器 | [Analog Devices 文献](../validation/README.md)中的 0.5 mΩ 和 ±1%。20 °C、零偏置为示例参考点，未提供 TCR、焊点与高频寄生 |
| example.mlcc.100n | 串联 RLC | 假设器件引脚参数，另外输入安装 R、L |
| example.bulk.10u | 串联 RLC | 假设板上安装后的有效值 |
| example.vrm.off | 串联 RL | 假设电源关断后的端口等效 |
| example.sense.input | 并联 RC | 假设的线性接收端，排除开关采样和回踢 |
| example.termination.50 | 并联 RC | 假设的 50 Ω 端接和焊盘电容 |

`corners=true` 给出标称值及参数上下端点的组合，重复的标称组合会被省略。端点扫描没有穷尽区间内部的最坏谐振，也不代表参数之间相互独立的概率分布。每个组合输出复阻抗曲线，实部和虚部以 Ω 表示。串联谐振频率只在请求的频带中报告。

## 把器件接到求解器

~~~python
from pathlib import Path
from pcbphys import devices, pdn
from pcbphys.contract import decode

task = decode(Path("examples/pdn/shared.pdn").read_bytes())
settings = decode(Path("examples/devices/decap.json").read_bytes())
candidate = devices.apply(
    task, "C2", settings["model"], temperature_c=20, bias_v=1.8,
    mounting=settings["mounting"]
)
result = pdn.solve(candidate)
print(result["status"], result["verdict"])
~~~

`apply` 只返回已校验的任务副本。DC 选原有电阻 ID，PDN 和多边形平面对选原有支路 ID，SI 选已有受扰线的 `near` 或 `far`。不改变设计文件和网络拓扑。用 `variant` 选择阻抗报告中的参数组合标签。端接后的实际扫频必须在模型范围内。时域受扰线还需覆盖 DC 到 $2.2/t_r$。零值安装寄生也需要显式给出依据。已经包含焊盘、过孔的卡不能重复加装。

可把任务的 `model` 字段从 ID 改成完整 `pcbphys.device/1` 对象。新建卡时请使用新 ID。厂商数据和本地测量需要 `data_sha256`。来源字段和指纹说明调用者声明使用哪一份数据，无法自动判断数据真伪或再分发许可。

## 用自有单端口数据拟合

~~~sh
python -m pcbphys.devices.fit examples/devices/reference.s1p --identifier sample.fit --revision 1 --origin illustrative --source synthetic --package sample --reference-plane mounted_port --temperature-c 20 --bias-v 0 -o run/fit.json
~~~

读取 Touchstone 1.x S1P，支持实数参考阻抗、RI、MA、DB。样本必须已去嵌至声明的参考面。用 $Z=Z_0(1+S_{11})/(1-S_{11})$ 转换阻抗，对 $R+j(\omega L-1/(\omega C))$ 做相对复阻抗残差最小二乘。按频率顺序每三点留出第二点，首尾频点参加拟合。要求训练点覆盖电抗过零两侧、被动、数值条件良好，并且所有频点的相对误差不超过 `--max-relative-error`，默认 5%。未通过则不产生新模型。返回的 `model` 可直接嵌入任务。

自建样本使用 25 mΩ、1.5 nH、1 µF 的解析值，11 点拟合，5 点留出。拟合只验证单次扫频中的插值，不能推出公差、批次差异和其他工况。实测扫频中存在多谐振、严重噪声或低阻抗导致反射接近 −1 时，应先确认测量动态范围、误差和夹具。
