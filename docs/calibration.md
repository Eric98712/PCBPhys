# 从已知实板误差到留出验证

[公开线圈任务](../examples/calibration/windings.json) · [实测与复算数据](../artifacts/physics/reference.json) · [公开试验复算程序](../benchmarks/calibration_reference.py) · [原始 VNA 数据与许可](../validation/measurements/mtrl/)

## 两组实板数据分别能说明什么

| 数据与拆分 | 对照量 | 校准前 | 校准后 |
| --- | --- | ---: | ---: |
| 印制线圈，用完整的 3 匝组和 10 匝组拟合，留出 7 匝组共 3 件 | 电阻平均绝对误差 | 4.777 mΩ | 2.088 mΩ |
| 同上 | 电阻平均绝对百分比误差 | 4.08% | 1.84% |
| mTRL 套件，用相对长 0、2.5、10、15 mm 的线与短路、开关项标定，留出 50 mm 线 | 0.1–6 GHz 的 S21 幅度平均绝对误差 | 0.501 dB | 0.023 dB |
| 同上 | S21 包裹相位平均绝对误差 | 19.98° | 1.60° |

[线圈文献](windings.md)提供 5–7 kHz VNA 读数均值。这里用已通过数值检查的 DC 有限元预测做低频近似。训练集每个几何组等权，得到乘数 **1.023425**。将该乘数用于 3 匝组，误差会从约 2.95% 升至 3.80%。分别略去一个训练组的系数为 1.0492、0.9977，方向都不一致。数据不足以支持全局铜电阻率修改。线圈的 7 匝样本以前已公开，当前拆分是回顾性留出，无法追溯为事先封存的盲测。

[VNA 试验](../validation/README.md)使用 Ziad Hatab 公开的同一套件原始扫频，沿用 TUG 多线 TRL 和参考线阻抗。对同一条已标定的留出线，分别用名义无损微带和四条标准线提取的复传播常数预测 S21。0.1–6 GHz 有 119 个相关频点，6.05–14 GHz 有 160 个。后段幅度和相位平均绝对误差从 1.900 dB、94.98° 变为 0.056 dB、3.96°。这里只验证同一套件同频率的传播预测。没有推算绝对 50 Ω，也没有把频点当成独立板样。

上述均为他人公开实测。本项目自制的示例未生产与测量。温升、地弹、EMI 和任意其他板型不能继承这两组精度。

## 协议和命令

~~~sh
python -m pcbphys.calibration examples/calibration/windings.json -o run/windings-holdout.json
python -m pcbphys.calibration --schema request -o run/calibration-request.json
python -m benchmarks.calibration_reference -o run/published-holdouts.json
~~~

前两条只需运行依赖。最后一条从源码复算，需安装 `.[vna]`，会读原始文件并检查摘要。自有数据沿用相同的任务结构。

1. 填好 `pcbphys.calibration.plan/1` 的协议和样本。每件记录唯一 ID、组、角色、几何与预测摘要、数值预测及带单位的特征。试验开始前按整组拆分，至少两个拟合组和一个留出组。避免同一几何或同一批的重复读数跨组。
2. 运行 `python -m pcbphys.calibration --freeze plan.json -o run/frozen.json`，得到统一序列化后的计划与摘要。保存原件和独立时间记录。摘要用于发现变更，不能证明封存时间。程序拒绝覆盖已有封存文件。
3. 测量后新增顶层 `format=pcbphys.calibration/1`、`name` 和 `measurements`，保留 `plan` 与 `plan_sha256`。每件的 `raw_sha256` 标识原始记录，所有重复读数放在同一个 `readings` 中。已知的绝对测量不确定度可写入 `uncertainty`，缺失时保持空值。测量协议应固定仪器、校准、夹具、温度、激励与参考面。
4. 运行 `python -m pcbphys.calibration run/measured.json -o run/comparison.json`。支持 mΩ 电阻、µΩ 有符号转移电阻、ps 时延、K 温升及 K/W 热阻。每个任务只比较一种量。

`relative_scale` 先对同一试件的测量取平均，再对同一组的测量/预测比取平均，最后对组等权平均。零值或极小的预测不能作分母，极性冲突不做强制翻转。`additive_offset` 用同样的分组方式求测量减预测的平均量。两个模型都只使用拟合组，持出数据变化不会影响拟合摘要。误差按预测减实测报告，统计量按试件计。实测为零时不计算相对误差。

输出含逐件残差、拟合与验证 MAE、RMSE、偏差、最大绝对误差及分组删一敏感度。至少三个训练组时报告组均值的双侧 Student t 95% 区间，要求各组独立且组均值近似正态。它只描述拟合参数，不能代替预测区间、仪器不确定度或跨板可靠度。程序不会自动修正求解器。只有验证 MAE 降低、协议完全一致且每个特征位于拟合样本各轴范围内时，才允许显式调用 `calibration.adjust`。各轴范围仅是最低限度检查，不能保证未见过的特征组合有效。

## 接入现有四线试验

[四线采集](blind.md)中每件用 `python -m pcbphys.blind freeze` 固定端口、观测、试件和角色。拟合样本的 `--role` 设为 `fit`，验证样本设为 `blind`。按实际电流反向记录填写 CSV。

~~~python
from pcbphys.calibration import solve
from pcbphys.calibration.four_wire import assemble

def compare_coupons(trials, protocol, allowed_drift_c):
    task = assemble(
        trials, name="四线转移电阻", protocol=protocol,
        method="additive_offset", max_temp_change_c=allowed_drift_c,
    )
    return solve(task)
~~~

`trials` 中每个元组依次为该件的 `prediction.json` 路径、`measurements.csv` 路径和特征字典。适配器读取已封存的角色，以 `variant` 分组，拒绝端点、求解版本、仪器、校准编号、电气协议不一致及温漂超限的记录。每个读数按 $(V_+-V_-)/(I_+-I_-)$ 计算。重复接触不会增加试件数。已报告不确定度的最大值只作为元数据保存。
