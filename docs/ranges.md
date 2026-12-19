# 在有符号电流范围内评估取样电压

[共享回流输入](../examples/ranges/shared_return.range) · [Kelvin 输入](../examples/ranges/kelvin.range) · [输入规范](dc.range.schema.json) · [实现](../src/pcbphys/ranges.py) · [测试](../tests/test_ranges.py)

**给定一块固定的板和一组独立的电流上下限，求每个指定线性读数的极值，同时检查整个电流范围内两档网格的变化。** 电流可以为负、跨过零或固定。每个端口都要给出上下限。各区间的笛卡尔积叫作电流箱。若真实工况还要求总电流固定、支路联动或相位相关，电流箱可能包含无法同时达到的组合。这里处理的是稳态等温直流。

## 运行

从项目根目录在已安装 PCBPhys 的环境中运行。也可将 `pcbphys` 替换为 `python -m pcbphys`。

```powershell
pcbphys solve examples/shared_return.json -o artifacts/shared_return.json
pcbphys ranges artifacts/shared_return.json examples/ranges/shared_return.range -o artifacts/ranges/shared_return.json
pcbphys solve examples/kelvin.json -o artifacts/kelvin.json
pcbphys ranges artifacts/kelvin.json examples/ranges/kelvin.range -o artifacts/ranges/kelvin.json
pcbphys schema --range -o docs/dc.range.schema.json
```

输入文件采用 JSON。以下取自共享回流示例。各端口电流以 A 表示，可选的绝对电压预算 `limit_v` 以 V 表示。相同观测名可分别选择电压读数与 Kelvin 误差，同一类型和观测名的组合只能出现一次。

```json
{
  "format": "pcbphys.dc.range/1",
  "currents_a": {"power": [0.5, 2], "analog": [-0.02, 0.02]},
  "targets": [
    {"kind": "observation", "id": "remote", "limit_v": 0.002},
    {"kind": "observation", "id": "local", "limit_v": 0.0001}
  ]
}
```

`observation` 取观测矩阵 H 的一行，保留正负顺序。`kelvin_error` 取 $V_{sense}-I_{resistor}R_{ref}$ 的线性系数，使用实际流过参考器件的电流。即使电流换向或分流，该误差仍可线性组合。除以电流得到的相对误差、功率、温升和整个板的状态不属于此处的取值范围。

| 示范任务 | 细网格最大绝对值 | 示例预算 | 两档预算结论 |
|---|---:|---:|---|
| 共享回流 remote | 2.52895 mV | 2 mV | 均超过 |
| 共享回流 local | 66.6113 µV | 100 µV | 均满足 |
| Kelvin near 误差 | 39.4057 µV | 50 µV | 均满足 |
| Kelvin far 误差 | 394.0571 µV | 50 µV | 均超过 |

这些数字来自项目示例。预算只用于演示。两份示例都满足所选读数的网格变化门槛，因此命令可以正常返回 0，即使其中一些读数超过了电压预算。

## 为什么还要检查区间内部

设 $h$ 为细网格下一个观测或误差的系数行，$d$ 为细网格行减去上一档的行，$I$ 为各端口的电流向量。对于 $hI$，按每个系数的符号选取该电流的上下限即可求得全箱最小值和最大值。对 $dI$ 也可这样求最大绝对变化。

数值门槛同时使用绝对容差 $a$（Ω）和相对容差 $r$。需要对所有电流验证

$$
|dI| \le a\lVert I\rVert_1+r|hI|.
$$

当各支路的贡献相互抵消，右侧允许的变化会减小，光检查角点可能遗漏最严重的情况。用下面的 Python 例子可复现这一现象。

```python
from pcbphys.evaluate import solve_file
from pcbphys.ranges import evaluate_ranges

report = solve_file("examples/shared_return.json").report
result = evaluate_ranges(report, {
    "format": "pcbphys.dc.range/1",
    "currents_a": {"power": [2, 2], "analog": [-2, 0]},
    "targets": [{"kind": "observation", "id": "remote"}],
})
print(result["status"], result["targets"][0]["mesh_witness_a"])
```

在这个固定 2 A 的例子里，模拟支路取 −2 A 或 0 A 时，remote 读数的网格变化都在门槛内。模拟支路约为 −1.825829 A 时，两端口对细网格读数的贡献几乎完全抵消。此处网格变化超过门槛约 0.28351 µV，整项结果返回 `abstain`。

对 $s=+1,-1$ 分别最大化 $s dI-a\lVert I\rVert_1-r|hI|$。利用 $-r|hI|=\min_{|\lambda|\le r}(-\lambda hI)$，在有界闭凸的电流箱和对偶区间上，目标对电流为凹函数，对 $\lambda$ 为仿射函数，可以交换最大化和最小化的顺序。得到一维凸分段线性的对偶问题

$$
\min_{|\lambda|\le r}\sum_i \max_{x\in[l_i,u_i]}\big[(s d_i-\lambda h_i)x-a|x|\big].
$$

内层只需考虑端点以及区间内的零点。按正负半轴拆分后，每个区间至多贡献两个斜率断点 $(s d_i\pm a)/h_i$。若 $h_i=0$，该项不产生断点。排序后扫描斜率可在每行 $O(n\log n)$ 次算术与比较内找到最小值，无需枚举 $2^n$ 个角点。程序在最优断点的并列解中恢复电流向量，并核对原问题值与对偶值相同。

判定使用输入二进制浮点数对应的精确有理数。这样可避免比较近零差值时再引入额外的舍入阈值。求解报告本身存在浮点和离散误差，输出 JSON 也会把结果及见证电流舍入到浮点数。程序用 90 个随机小规模问题与 SciPy 的独立线性规划求解进行核对，并测试精确等号、相隔一个浮点单位、固定电流和过零等情况。

## 读取结果

| 字段 | 含义 |
|---|---|
| `status`、`reasons` | 所有指定目标全箱数值变化均通过时为 `ok`。任一项有正超额则为 `abstain`，命令退出 3。无效输入、已被主求解器弃权或摘要不符的报告不能复用，命令退出 2 |
| `result_sha256`、`range_sha256` | 来源报告的摘要，以及规范化后的电流箱和目标摘要 |
| `min_v`、`max_v` | 细网格的有符号极值。实现极值的电流见 `min_currents_a`、`max_currents_a` |
| `worst_abs_v`、`coarse_worst_abs_v` | 细网格与上一档各自的最大绝对电压。粗网格系数按已保存的 $h-d$ 恢复 |
| `max_mesh_change_v` | 整个电流箱上 $\max |dI|$ |
| `max_mesh_excess_v`、`mesh_witness_a` | 整个电流箱上 $\max(|dI|-a\lVert I\rVert_1-r|hI|)$ 和达到这一最大超额的一组电流。最大超额可以为负，或在零电流时恰好为零 |
| `mesh_passed` | 该项最大超额不大于零 |
| `budget` | 未给预算为 `null`。两档最坏绝对值均不超过预算为 `within`，均超过为 `exceeded`，否则为 `disagreement` |

网格弃权时仍保留两档模型的读数用于排查，不能将其作为可信的工程判断。即使通过，网格变化也没有给出连续解或实物误差上界。材料、温度、几何或端接改变时须重新求解。

已有 `enclose` 报告的布局可以用同一个范围输入执行 [`limits`](enclosure.md)。该命令返回最坏绝对电压的上下限，以及超过、满足或尚无法判断预算的结果。对比 C0 的[两档离散结果](../artifacts/ranges/return_coupon.json)与[互补能量区间](../artifacts/bounds/return_limits.json)。围绕极小量的网格变化检验与线性观测幅值极值是两个独立问题。
