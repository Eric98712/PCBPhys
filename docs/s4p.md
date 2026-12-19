# 用外部四端口数据核对改线方向

[清单示例](../artifacts/coupling/reference/spacing.capture) · [输入规范](s4p.request.schema.json) · [输出规范](s4p.result.schema.json) · [近端结果](../artifacts/coupling/reference/spacing-next.json) · [远端结果](../artifacts/coupling/reference/spacing-fext.json) · [三维模型与局限](coupling-validation.md)

用两版走线各自的预测报告和外部 `.s4p` 文件，检查指定频带内**匹配端口的串扰峰值变化方向**。可用外部场解或自行取得的矢量网络分析仪数据。保留峰值、复数响应差、幅值差以及两版差值。允许明确的反例。

随包示例是 **openEMS 数值仿真**。没有对这两块板进行 VNA 测量，也没有用三维结果调整快速模型。有限宽度的垂直端口保留在三维模型中。两组参考位置相对应，激励结构的局部场不同。

## 运行示例

从解压目录执行，常规安装即可。可用 [0.27 mm 参考文件](../artifacts/coupling/reference/partial-4-fdtd.s4p) 和 [0.67 mm 参考文件](../artifacts/coupling/reference/partial-4-wide-fdtd.s4p) 在其他射频工具中复查原始复数矩阵。

~~~powershell
$dir = "artifacts/coupling"
python -m pcbphys.s4p "$dir/partial-4.json" "$dir/partial-4-wide.json" "$dir/reference/spacing.capture" --metric next
python -m pcbphys.s4p "$dir/partial-4.json" "$dir/partial-4-wide.json" "$dir/reference/spacing.capture" --metric fext
~~~

`--metric next` 读取 $|S_{21}|$，`--metric fext` 读取 $|S_{41}|$。其余端口全部匹配。要了解负载失配的影响请另看[未知接收端研究](loads.md)。本入口不对测量结果插值、去嵌、改参考阻抗、平移相位、强制互易或修正无源性。

## 怎样阅读结果

| `status` | 是否能判断方向 | 处理方式 |
|---|---|---|
| `ok` | 可判断 | 看 `metrics.comparison`。`consistent` 表示两个差值同号，`contradicted` 表示相反。两者退出码均为 0 |
| `abstain` | 证据不足 | `metrics=null`，退出码 3。看 `reasons` 和 `diagnostics`。不能自动判定预测成立或失败 |
| `invalid` | 输入无法比较 | 退出码 2。检查标准错误流、频率网格、文件对应关系和参考阻抗 |

`diagnostics.predicted_delta` 和 `observed_delta` 都是候选版峰值减基准版峰值。负号表示下降。峰值用波幅比表示，0.01 的变化为 1 个百分点。两版的峰值可以位于不同频率。逐频点幅值差的正负计数另列为 `nominal_*`，仅描述观测，不能将相邻频点当作独立试验。两版在各自峰值处方向一致也不保证整个频带逐点一致。

每版的 `max_complex_difference_abs` 保留相位差的影响。`max_magnitude_difference_abs` 只比较幅值，`matrix_max_complex_difference_abs` 覆盖 16 个矩阵元素。两次测量有相同的参考面误差时，幅值看似吻合也可能有明显的复数偏差。查看原始数据后再判断原因。

## 换成自己的走线

1. 用[双线求解器](coupling.md)分别保存两份完整的 `pcbphys.coupling.result/1` 报告。要求相同频率网格、参考阻抗、材料、总线长、物理端口和数值条件，两份都须出值。保留报告内的 `result_sha256`。该字段标识规范化的报告内容。
2. 准备两份单端 Touchstone 1.x 四端口文件。把清单和这两个文件放在自己的数据目录中。文件可以位于清单目录下的子目录。使用相对路径，不能引用上级目录。保存最终文件后取各自原始字节的 SHA-256。例如在 PowerShell 中运行 `(Get-FileHash -LiteralPath .\sample.s4p -Algorithm SHA256).Hash.ToLowerInvariant()`。改换行符也会改变这个值。
3. 复制[示例清单](../artifacts/coupling/reference/spacing.capture)到该目录，按实际情况修改。两侧的 `prediction_sha256` 用步骤 1 中的报告标识，`sha256` 用步骤 2 的原文件摘要。每侧的 `port_order` 依次填写文件第 1、2、3、4 口所对应的物理标签。若仪器先接驱动线两端、再接受扰线两端，可填 `["near1","far1","near2","far2"]`。程序随后同时重排行和列。仍须由实验人员确认实际接线和参考面。
4. `provenance` 填 `measured` 或 `numerical`，另写明 `source`、`calibration`、`reference_planes` 和 `uncertainty_source`。两块试样应有可比较的夹具、校准、去嵌方法和终端状态。应先独立完成夹具去嵌，或明确说明保留了哪些夹具。清单和输出包含来源说明，分享前检查敏感信息。
5. 明确 `min_hz`、`max_hz`、`reference_ohm`、互易性残差容许值 `max_reciprocity_abs` 和无源性超额容许值 `max_passivity_excess`。根据实际误差分析填写每侧的 `absolute_error`。它表示所查频点的绝对波幅比误差，未知时填 `null`，此时保留诊断但不判定方向。不要用零表示误差未知。
6. 运行前文命令，将两个报告和清单路径换成自己的文件。可增加 `-o run/check.json` 保存到新文件。程序拒绝覆盖已有结果。两个规范可分别用 `--schema request` 和 `--schema result` 导出。

输入文件要求明确的选项行，例如 `# GHz S MA R 50`。频率单位支持 Hz、kHz、MHz、GHz，复数编码支持 RI、MA 和 DB，角度单位为度。每频点依次为四行，每行四对数值，首行带频率。依次为 $S_{11},S_{12},S_{13},S_{14}$ 到 $S_{41},S_{42},S_{43},S_{44}$，先接收口后激励口。允许以 `!` 引出的注释和 UTF-8 文本。最多 32 MiB、65,536 个频点。不支持混合模、复参考阻抗、逐端口阻抗和 Touchstone 2.0。所选两端频率须都存在，带内各点一一对应，仅允许单位换算产生的微小差异，相对容差 $10^{-12}$，绝对容差 $10^{-9}$ Hz。

## 确定方向的条件

对所选波幅比，令 $P_A$、$P_B$ 分别是两版各自的带内采样峰值。若每个采样点的幅值误差不超过 $e_i$，峰值误差也不超过 $e_i$。所以 $P_B-P_A$ 的区间向两侧各扩大 $e_A+e_B$，再加 $10^{-12}$ 的比较余量。跨零或接触零时放弃判断。快速模型一侧使用原报告中两版各自的数值敏感度，未将材料与建模偏差放入该量。

对外部数据逐频点计算最大互易性残差 $\max|S_{ij}-S_{ji}|$ 和最大奇异值超出 1 的部分。任一超出声明的门槛，放弃判断。两份数据数值不可区分，或一份与其预测矩阵不可区分时，也无法构成有辨识力的独立复核。

示例中 `absolute_error` 的选择只用于观察数值扰动。每版分别取近端、远端由中网格换至细网格后的最大复数变化中较大者，再加上细网格截去时窗末尾 20% 后的最大矩阵变化。没有用预测与三维结果之间的差值来设置该量。互易性、无源性检查分别使用 0.002 和 0.01。它们是这次计算的诊断门槛，不能当作实测不确定度或普适容差。

即使清单声明为 `measured`，软件也无法认证仪器、接线、校准与数据来源，始终保留 `provenance_verified=false`、`hardware_validation="not_established"`。要形成实物证据，还应保存原始仪器文件、校准记录、试样实测截面、重复插拔或跨试样结果，以及看结果前确定的判据。
