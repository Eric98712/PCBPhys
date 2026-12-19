# 从名义铜到装配件，六对 PCB 线圈的直流电阻对照

**同一组名义铜参数低估了六对实物线圈的端到端电阻，偏差为 10.64% 至 35.99%。** 下表用作者发表的导线总长做算术复算。六对装配件未运行 PCBPhys 整体求解，末节另列一块半板的有限元诊断。表中差值不能用作求解器的误差界。

## 实测与计算的边界

原始资料为 Mainak Jas 等的 [Biplanar Nulling Coil System for OPM-MEG Using Printed Circuit Boards](https://doi.org/10.3390/s25092759)，*Sensors* **25** (2025), 2759。[出版社 PDF](https://mdpi-res.com/d_attachment/sensors/sensors-25-02759/article_deploy/sensors-25-02759.pdf) 的页码和表号如下。

- 第 9 页 §2.1.3–2.2。两层 PCB，铜厚 2 oz，按作者换算为 70 µm，走线宽度 5 mm，镀通孔直径 2 mm。每块大板分两半制造，装配时手工焊接。背层承载连接和回程走线。
- 第 10 页 §2.3。作者用 Fluke 115 万用表测量**每一对线圈的总电阻**。文中未披露四线接法、实际测试电流、引线补偿、测量时铜温或成品截面。该页的 0–60 mA 描述磁场测试，不能当成万用表的测阻激励。
- 第 12 页表 1。下表采用作者的 `opmcoils` 列。其理论长度包括连接段和回程段。另一列 `bfieldtools` 只统计分离的回路，两种口径不能混用。

令铜在 20 °C 的电阻率为 $\rho=1.724\times10^{-8}\ \Omega\,\mathrm{m}$，采用 PCBPhys 的名义值。用 $R_{\rm Cu}=\rho L/(wt)$ 计算，其中 $w=0.005\ \mathrm{m}$，$t=70\times10^{-6}\ \mathrm{m}$，$L$ 取表中米数。每米相当于 0.04925714 Ω。最后一列按 $100(R_{\rm Cu}/R_{\rm meas}-1)$ 计算，负值表示低估。计算保留额外数字以便核对，不代表仪表分辨率。

| 线圈对 | 作者总长 m | 作者理论 Ω | 作者实测 Ω | 名义铜复算 Ω | 相对实测偏差 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bx | 236.5 | 11.6 | 18.2 | 11.6493 | −35.99% |
| By | 232.2 | 11.4 | 12.8 | 11.4375 | −10.64% |
| Bz | 170.6 | 8.4 | 12.5 | 8.4033 | −32.77% |
| Gxz | 164.9 | 8.1 | 11.8 | 8.1225 | −31.17% |
| Gyz | 163.2 | 8.0 | 11.8 | 8.0388 | −31.87% |
| Gzz | 114.6 | 5.6 | 7.7 | 5.6449 | −26.69% |

## 这组结果如何约束评测器

Bx 与 By 的名义铜电阻相差约 0.21 Ω，实物读数相差 5.4 Ω。Gxz 与 Gyz 的理论电阻可分出先后，表中实测值均为 11.8 Ω。在未给出测量不确定度时，这两个读数不足以确认优劣，也不能证明两个实物严格等效。

第 13 页作者提出焊点可能解释差异。原始资料没有给出逐个焊点压降，无法把全部偏差归到焊点。成品铜厚、线宽、实际接线、连接器和电表引线也没有独立分离。用总电阻反推一个等效铜厚再重算相同六例，只能用于校准，不能当成独立验证。

对本项目，合适的验证顺序是先测单块板上规定两点之间的四线电阻，再测跨焊接接缝的压降，最后按真实接线复原整对线圈。分别保留名义工艺预测、实测截面回填和装配模型三组结果。缺少装配数据时，只陈述规定铜路径上的结果，整对电阻的判定应保留。

## 设计文件与复核入口

论文第 17 页的数据声明链接到[作者项目页](https://opm-martinos.github.io/nulling_coils/)。本次核对了 [硬件目录的固定版本](https://github.com/opm-martinos/opm_coils/tree/3a7d5fead86a9eb3120f1b81cd4e45369cc902d0/hardware)，其中包含 KiCad 源文件、Gerber 和钻孔等制造资料。可先检查 Bx 的[第一半板](https://github.com/opm-martinos/opm_coils/blob/3a7d5fead86a9eb3120f1b81cd4e45369cc902d0/hardware/Bx_coil/first/coil_template_first.kicad_pcb)和[第二半板](https://github.com/opm-martinos/opm_coils/blob/3a7d5fead86a9eb3120f1b81cd4e45369cc902d0/hardware/Bx_coil/second/coil_template_second.kicad_pcb)。一份半板文件的端电阻不能直接与表中的整对读数比较。

### Bx 第一半板实跑，原件拒绝，四次诊断均弃权

**同一坐标有两个过孔记录。** 第一半板含 3,183 个宽 5 mm 的直线段，中心线长度之和为 58.2833 m。按文件顺序编号的 V11 与 V15 位于同一位置 (420.798021, 737.522510) mm。两个过孔的网名、尺寸、起止层都相同，只有标识不同。作者归档的 [KiCad 7 镀孔文件](https://github.com/opm-martinos/opm_coils/blob/3a7d5fead86a9eb3120f1b81cd4e45369cc902d0/hardware/Bx_coil/first/coil_template_first-PTH.drl) 和本次 KiCad 10.0.8 导出的 Excellon 都有 16 条直径 2 mm 的指令，只有 15 个唯一孔位。`X420.798Y-737.523` 出现两次。钻孔文件和 PCB 坐标的 y 方向相反。

单独打开 PCB 文件做 KiCad 全级别 DRC，得到 0 个错误、0 个未连接项、4 个警告。警告包含重合孔、背面一段走线的悬空端，以及因未加载作者封装库引起的两项提示。PCBPhys 原样求解返回 `invalid`，原因是孔壁重叠。若直接将两根孔壁并联，会凭空增加铜截面积。

**临时副本只删除 V15 这一条记录。** 假设每个唯一孔位形成一个孔筒，保留悬空端。指定 J2.1 正面流入 1 A、J1.1 背面流出 1 A，整块焊盘均为理想等势端子。这里的电流用来归一化电阻。按论文指定每层 70 µm 铜，取层中心距 1.53 mm，假定单边孔铜厚度 25 µm、成品孔内径 2 mm、铜温 20 °C。作者仓库 [Gerber 作业文件](https://github.com/opm-martinos/opm_coils/blob/3a7d5fead86a9eb3120f1b81cd4e45369cc902d0/hardware/Bx_coil/first/coil_template_first-job.gbrjob) 的材料表却列出每层 35 µm。现有资料不足以消除这项冲突，也无法确认实际加工如何处理同位重复钻孔。

| 初始 → 细网最大边长 mm | 细网节点数 | 两端诊断值 Ω | 端阻变化 | 背层损耗变化 | 两档最大 KCL 残差 A |
| --- | ---: | ---: | ---: | ---: | ---: |
| 10 → 5 | 182,415 | 2.840311 | 0.234% | 1.968% | 2.91 × 10⁻⁷ |
| 7 → 3.5 | 250,873 | 2.841949 | 0.166% | 1.438% | 1.26 × 10⁻⁷ |
| 6 → 3 | 277,275 | 2.842323 | 0.148% | 1.325% | 9.55 × 10⁻⁸ |
| 5 → 2.5 | 318,930 | 2.842874 | 0.123% | 1.105% | 2.06 × 10⁻⁷ |

每行由单独初始网格和一次嵌套细化组成。变化量用该行细网值作分母。四次端阻变化均小于 0.24%，但背面铜损变化始终超过默认判据。在 1 A 下，该项要求差值不大于细网损耗的 1% 加 0.1 µW。另有三次的节点电流残差超过 10⁻⁷ A。因此四次均为 `abstain`，可用于排名的结果为 **0/4**。这些数值只用于排查网格、材料和端接。没有匹配的半板实测，不能从表中计算硬件误差，更不能与整对线圈的 18.2 Ω 直接相减。

KiCad 图形合并后的极短边会产生病态单元。这次运行对每层铜岛采用 10⁻¹⁰ mm 的相邻顶点清理阈值，正面和背面分别去掉 151、64 个近重合顶点。被移除顶点距新边界最远约 6.0 × 10⁻¹³ mm。两面各自仍有 8 个铜岛、15 个孔，最小岛间间距分别维持 1.616813 mm 和 3.351121 mm。浮点几何运算给出的对称差面积为零，但 GEOS 的严格拓扑相等谓词为假。这些检查用来量化几何处理的影响。

### 离线复核

从上述固定版本下载 `coil_template_first.kicad_pcb`、`coil_template_first-PTH.drl` 和 `coil_template_first-job.gbrjob` 的原始字节至同一目录，保留文件名和换行。以下命令在项目根目录运行，参数指向下载目录和已安装的 KiCad CLI。

```powershell
$env:PYTHONPATH = 'src'
$env:OPENBLAS_NUM_THREADS = '1'
.\.venv\Scripts\python.exe -m benchmarks.coil_replay .\bx-files --cli 'D:\eda\bin\kicad-cli.exe' -o .\artifacts\bx-local.json
```

[复算脚本](../benchmarks/coil_replay.py)先核验三份输入的 SHA-256，只在临时目录运行 KiCad 和产生去重副本。[留档结果](../artifacts/coil_replay.json)包含三份来源摘要、DRC 告警、几何对照、四组独立计算的版本信息及拒判原因。脚本执行成功表示复核完成，查看 `as_supplied.status` 与每组 `diagnostic_runs[].status` 才能判断求解状态。

仓库的 [hardware/LICENSE](https://github.com/opm-martinos/opm_coils/blob/3a7d5fead86a9eb3120f1b81cd4e45369cc902d0/hardware/LICENSE) 对硬件单列 CERN Open Hardware Licence Version 2 – Strongly Reciprocal。本文仅给出公开链接和带出处的表格复算，未随本项目再分发板文件。
