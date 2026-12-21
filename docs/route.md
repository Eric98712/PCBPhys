# 直接从 PCB 检查跨层走线

一条网有分叉、转角和多个过孔时，先看哪些连接可以从原板确认，再看哪些区段满足阻抗模型。`pcbphys.board` 的 `route` 任务接受嘉立创专业版文件夹工程 `.eprj3`、单板 `.epcb2` 和 KiCad `.kicad_pcb`。无需拆线，也不会改写原板。

## 先看两个能复算的例子

在当前源码根目录安装 `python -m pip install .`。可在求解命令末尾追加 `--core build/core/pcbphys_core.dll` 选择已构建的 [C++17 数值库](native-core.md)。其他平台使用对应的动态库路径。

```sh
python -m pcbphys.board examples/board/assembly/tree.json -o run/tree.json --html run/tree.html
python -m pcbphys.board examples/board/assembly/via-route.json -o run/six.json --html run/six.html
```

| 例子 | 从原板读出 | 计算结果 |
| --- | --- | --- |
| [四层分支](../examples/board/assembly/tree.json) | 4 个焊盘，1 个 T 形分支、1 个中途抽头、1 个直角、1 个信号孔 | 70.104 mm 中有 6 段共 52.791 mm 满足局部模型。截面阻抗约 52.14 Ω |
| [六层换层](../examples/board/assembly/via-route.json) | 顶底层各 15 mm 信号线，1 个信号孔，最近的直接回流孔距其 3 mm | 两段局部阻抗约 41.75 Ω。选定 In2.Cu 到 In3.Cu 的均匀孔筒段外电感约 0.344 nH |

打开 HTML，点击网络名。图中绿色部分对应表中有效区段。展开下方条目可以查看实际端点、障碍图元、探测层、孔心距离和中心线投影缺口。坐标及长度统一为 mm，层名和 Y 轴方向沿用源板。线宽和孔径仅作示意。

## 给自己的板建任务

先按[单板入口](board.md)确认工程名、网络名、参考网及层叠单位。以下任务以 [Tree.epcb2](../examples/board/assembly/Tree.epcb2) 所在目录为基准，只查物理上能独立求解的部分，不需要器件参数。

```json
{
  "format": "pcbphys.board/1",
  "name": "检查时钟线与地平面",
  "project": "Tree.epcb2",
  "thickness_unit": "0.1mm",
  "source": "合成四层板，采用保存的介质厚度与介电常数，单端无损近似",
  "analyses": {
    "path": {
      "kind": "route",
      "net": "DEMO_CLK",
      "reference_net": "GND",
      "clearance_mm": 1.0,
      "min_window_mm": 1.0,
      "reference_ohm": 50,
      "sweep": {"start_hz": 0, "stop_hz": 1000000000, "points": 201},
      "settings": {"extent_h": 96},
      "loss": {"model": "lossless"}
    }
  }
}
```

项目路径相对任务文件解析。嘉立创文件夹工程需在多板时另填 `pcb` 标题，厚度单位为 `0.1mm` 或 `mil`。KiCad 不填这两项，需要可读取的内部层叠与保存的填充铜。`reference_ohm` 用于定义端口功率波。示例里的 50 Ω 不能替代实际驱动器或接收器阻抗。

已有整网 `si` 任务可直接加 `--route-review`。原请求及预算保持不变，新增的 `<原 ID>.route` 跟踪单线或按给定顺序审查两线差分对，不继承激励方向、预算或时域边沿。眼图、已裁端或指定局部窗口的任务会跳过。仍受每板最多 32 项限制，重名或没有适用任务会报错。

```sh
python -m pcbphys.board examples/board/mixed.json --route-review -o run/combined.json --html run/combined.html
```

以上命令预期退出 3。`channel` 保留原有结果，`channel.route` 独立给出局部覆盖情况。`board.with_routes(task)` 提供同一操作，不修改输入。

### 单端通道跨串联端接电阻

对于 `U1.1 → CLK_MCU → R1(22R) → CLK → U2.1`，在单端任务中设置 `"net": "CLK_MCU"`，并加入以下字段。端口顺序决定 S 参数方向。

```json
{
  "net": "CLK_MCU",
  "circuit": {
    "model": "ideal_junction_tree",
    "ports": ["U1.1", "U2.1"],
    "source": "按原板标称阻值计算，焊盘及拐角理想化"
  }
}
```

只有两个端口分属不同网络且其中一个在指定网上时，才自动查找连接这两网的唯一电阻。该器件须由器件清单识别为 `series_termination_candidate`，两端各有一个同层居中的表贴接入点。多脚、阻值不明、存在多个候选或无法配对时，分析项返回 `abstain` 和原板坐标。两个电阻焊盘不再填入 `loads`，两网上其余非端口焊盘仍需声明负载。

`summary.series_resistor` 和 `circuit.provenance.series_resistor` 给出位号、两侧网名、焊盘 ID 和 `series_ohm`。两段铜箔分开统计，电阻跨距不计入线长。电路将标称电阻作为串联两端口级联，忽略封装寄生。50 Ω 端口、无损走线且无其他负载时，22 Ω 电阻的直流 |S₂₁| 为 100/122 ≈ 0.820。

### 差分对与对内失配

将上例 `path` 的 `net` 替换为 `"nets": ["USB_P", "USB_N"]`，保留其余公共参数。可选的 `"pair": {"max_gap_mm": 1.0, "max_via_spacing_mm": 2.0, "max_return_mm": 5.0, "max_skew_mm": 1, "max_skew_ps": 10}` 中，前三项是默认搜索净距、配对孔中心距和直连回流孔距离上限。后两项是示例预算，省略时只报告失配。单端电路和孔筒探测参数仅适用于 `net`。

`result.summary.windows` 给出同层等宽平行段两侧坐标、净距和局部差分阻抗 `z_diff_ohm`。覆盖率为两倍有效平行长度除以两线平面总长。见 `result.excluded` 和任务 `markers` 中的未耦合、受阻位置及参考面投影缺口。换层检查要求孔对的接入层一致、间距内匹配唯一，且两孔各有直连参考孔，允许共用。

`summary.lengths` 计入接入层之间的孔筒，不计残桩。`skew_mm` 和 `skew_ps` 是两线总长和估算飞行时间的绝对差。耦合段采用奇模，剩余长度采用同层同宽理想单线，孔筒按介质层厚度估算。缺口、拐角和过孔不连续处的附加时延未知。分支等拓扑歧义会保留几何清单并停算失配。局部覆盖不全时查看 `skew_checks` 中的单项超限，整项仍为部分结果。

### 从差分焊盘导出端到端四端口

在差分 `route` 中增加 `circuit.ports` 即可启用。按 P 近端、N 近端、P 远端、N 远端填写四个物理表贴焊盘 ID。下面的字段与原有参考网、净空、端口阻抗和线损设置一起使用。省略整个 `circuit` 时保留原有局部审查。

```json
{
  "nets": ["USB_P", "USB_N"],
  "sweep": {"stop_hz": 900000000, "points": 201},
  "circuit": {
    "model": "differential_pair",
    "ports": ["J1.1", "J1.2", "J2.1", "J2.2"],
    "source": "焊盘和拐角理想化，按保存的独立反焊盘估算换层"
  }
}
```

```sh
python -m pcbphys.board pair.json --analysis path --circuit --touchstone run/pair.s4p -o run/pair.json
```

每条线只允许一条无分支的焊盘中心路径。两线必须按相同顺序和方向经过耦合窗口及换层孔对。程序沿实际路径切分区段，在通过检查的平行窗口内使用偶模和奇模。在窗口外按各自线长、线宽和层叠建立独立传输线，包含引出线、45° 拐角和绕线。四端口按 Redheffer 星乘级联，保留相位差和多次反射。拐角、焊盘和宽度台阶均理想化，忽略窗口外的互耦。局部覆盖率仍只统计耦合窗口。

换层默认启用下文的自动 π 型估算。**含换层孔对时要求扫频上限严格低于 1 GHz**，且两孔各有独立近圆反焊盘及直连回流。两侧孔径、盘径须匹配，回流距离、各层反焊盘等效直径及估算的 L、C 允许 1% 差异。采用两侧平均 L、C 和相同的频变铜阻，忽略孔间互耦。共用避空、回流缺失、不对称、参考面开槽或超频时返回 `abstain`，保留局部检查，禁止导出。

在 `result.circuit` 下，`sections` 给出级联顺序，`sweep.s_real/s_imag` 是按频点、输出端、输入端排列的单端矩阵。`sweep.mixed_mode` 给出 `sdd21`、`sdd11`、`scd21` 的实部和虚部。端口参考阻抗为 R 时，差模参考为 2R，共模参考为 R/2，功率波分别取两线之差与和再除以 √2。`metrics` 中的 `max_sdd21_loss_db` 为扫频最大差模插损，`max_sdd11_abs` 和 `max_scd21_abs` 分别为近端差模反射和远端差模转共模的幅度峰值。通过无源性、互易性及数值复核后，`board.write_route_touchstone(report, path, analysis="path", circuit=True)` 可写出单端 `.s4p`。

### 按单端受害网筛查多邻线串扰

在无损单端 `route` 中加 `"crosstalk": {"max_gap_mm": 1.0}`。从受害线各层的空间索引查找同层局部平行段，允许两端错开。沿用 `min_window_mm` 和 `max_windows`，串扰与单线窗口各自计数。可用 `crosstalk.settings` 指定 `coupling` 求解设置。

`result.summary.crosstalk.segments` 按两端较大峰值降序，`aggressor` 给出干扰网络和端点。各段起点作为局部近端，四端均匹配到 `reference_ohm`，NEXT 和 FEXT 分别取扫频采样的 |S21| 和 |S41| 峰值，相对于单位入射波。各段独立计算，忽略其他平行信号导体、段间相位和外部负载反射。`aggregate` 仅汇总已求解段，`sum_abs` 假设各峰值同相，`rss_abs` 先相加同网各段再假设各网互不相关。`worst` 逐段取两端较大值。排除段见 `excluded`。这些量用于排序，不能直接当作芯片引脚噪声电压。

## 读懂没有完整结果的单端网络

假设 `r = report["analyses"]["path"]["result"]`。如果读取该网失败，`r` 可能为空，先查看分析项的 `reasons` 和 `detail`。即使没有任何可算区段，也可能有有效的拓扑和几何信息。

| 字段 | 具体含义 |
| --- | --- |
| `r.topology` | 保存的节点、边、焊盘、过孔接入层与铜箔分量。不同层的相同 XY 只有实际镀孔才能相连。按铜宽或焊盘相接但中心线未能唯一拼接，会留下 `centreline_join_unresolved` |
| `r.summary.projected_reference_fraction` | 信号中心线在所有相邻层同时落在指定参考网已保存铺铜上的长度占比。表层只看内侧，内层取两侧交集。两侧重复缺口只扣一次 |
| `r.summary.reference_gaps` | 逐参考层列出投影缺口的原板坐标及长度。正常反焊盘、其他网络的铜、缺少保存的铺铜都可能产生缺口。它不提供回流电流、绕行电感或缺陷结论 |
| `r.summary.distant_reference` | 相邻参考投影缺口内，更远的同名铺铜能覆盖多少中心线，中间层有哪些遮挡。各侧单列，所有长度均为纯几何量。无法完成该检查的走线编号见 `distant_unavailable_runs` |
| `r.summary.coverage_fraction` | 通过几何、截面和数值检查的直线长度除以所有原始走线中心线总长，分支计入，过孔垂直长度不计。重复绘制的线按图元计，并标出重叠。覆盖率不能直接作为优化目标 |
| `r.runs[].windows` | 每段的 `id`、层、图元、坐标、阻抗、飞行时延及局部两端口扫频。`W1` 等编号按候选长度从长到短分配，失败时可能跳号。跨次比较应同时核对图元和端点 |
| `r.runs[].excluded` | 未算区间与原因。`obstacles` 索引指向同一段的 `obstacles` 数组，其中含相关层、阻挡对象和投影偏移区间 |
| `r.summary.disturbances` | 单端净空边缘的局部扰动，列出图元、坐标、实际净距和影响区间。窗口与电路仍按孤立线估算，忽略附加耦合 |
| `r.transitions` | 每个镀孔的接入层、两臂探测、直连回流孔及残桩。`nearest_reference_via` 只有孔心几何距离，`direct_returns` 还需确认同一组参考铜区域的直接连接 |
| `r.barrels` | 应请求对指定一对内层之间的孔筒求外电感。孔筒外电感不能直接代表过孔两端的全部寄生 |
| `r.circuit` | 没有指定模型时为空。只有 `status=ok` 才能使用其 `metrics` 和 `sweep`。`summary.whole_route_si_evaluated` 始终为假 |

`partial` 表示有可用的局部或条件模型结果，另有未完成的部分。`abstain` 表示没有可接受的求解值，缺失量不能填成零。`ok` 表示通过了所请求模型的检查。请求条件电路时，即使局部直线不能覆盖焊盘和转角，按已声明假设独立检查完整路径后仍可完成电路。局部数值失败、超出计算数量上限或请求的孔筒计算失败仍会影响状态。单端 `route` 不设置设计通过预算。退出码为 0、3、2 的含义见[单板报告](board.md)。

## 中间是布线层时怎么看参考铜

例如四层板的底层信号紧邻一层走线，再向上才是地平面。相邻层没有地铜时，程序保留原来的拒算原因，同时沿板厚方向查看更远的地铜。对每个缺口位置，每侧只记录第一层覆盖该点的同名铺铜。内层的上下两侧可能对应同一段走线，长度不能相加作为全网覆盖率。

| 字段 | 判断方法 |
| --- | --- |
| `projected_mm` | 相邻参考投影缺口中，中心线投影落在这层指定铺铜内的长度 |
| `unobstructed_mm` | 在上一列长度的基础上扣除中间层孔盘、焊盘、走线和铺铜的重叠区间，同网铜也计入遮挡。重叠只扣一次 |
| `corridor_mm` | 再检查板边、信号层其他图元、中间各层的所有铜、目标层铺铜边界及其他图元。检查半径为半线宽加 `clearance_mm`，此处净空取请求值与两铜面间距 `face_gap_mm` 的 5 倍中较大者 |

在 `r.runs[].distant_reference` 中，`projected`、`unobstructed` 和 `corridor` 给出各段原板端点与沿走线的偏移。中间层挡住中心线的对象及区间列在 `intervening_copper`。圆弧边界保守外扩，长度按投影计算，未应用最短区段条件。空数组表示没有可列出的隔层投影，`null` 表示几何计算未完成。

隔层投影不改变相邻层的统计、过孔判定、局部阻抗结果或电路状态。即使几何上有足够空间，仍需确定中间介质、邻近导体耦合和实际回流连接，才能使用跨越多个介质层的电磁模型。

## 模型依据

- **局部截面**。同宽、共线且中间没有端点或分支的图元可以合并。按 `clearance_mm` 筛查板边、孔、焊盘和邻近铜，指定参考铜还要覆盖线宽和该净空。净空至少为较厚一侧介质高度 h 的 5 倍。对保留下来的每段再按实际距离复查。`min_window_mm` 默认等于净空。`max_windows` 默认 64，最大 256，乘以频点数不能超过 262144。每网最多 4096 条直线。
- **单端局部扰动**。仅对净距达到 4h 且不小于指定净空 75% 的异网图元放宽。允许近似正交（偏离不超过 15°）的细线末端或孤立过孔，线宽不超过本线及 0.25 mm，孔盘直径不超过 0.8 mm。每处沿线影响不超过 8h，合计不超过该直线段的 20%。平行线、实际接触、参考铜缺口和板边检查保持原判据。
- **带状线**。内层参考区域需由同一个过孔直接连通。两侧接触的介质不同，需要用 `side_er_by_layer` 指定导体侧壁介电常数，键用 KiCad 层名或嘉立创层号的十进制字符串。无依据时留空，保留拒算原因。线损可选 [`lossless` 或 `broadband`](si.md)。
- **换层**。选用两条接在孔中心的直线，沿各臂在相邻参考层上检查走线宽度内的实铜。可指定 `probe_offset_mm`，超出可放置区间时会拒判。省略时按孔盘、线宽与臂长选择。孔的结构长度由已保存的层叠求出，四分之一波长只是场景估计。盲埋孔、背钻、含糊的多臂、异网参考转换与经电容转移的回流不由该模型推断。
- **孔筒外电感**。`barrels` 只用于单信号通孔、两层相邻内参考面有同心近圆避空且存在 1 至 12 个直连回流孔的受限试片。`drill_basis="finished"` 需提供 `plating_um`，`"tool"` 表示给出的钻径按孔筒外径处理。参见[多层板模型](multilayer.md)。
- **单端电路**。只有显式指定 `circuit.model="ideal_junction_tree"` 才会计算。给出按顺序排列的两个物理表贴焊盘 ID。其余焊盘各声明开路 `open` 或并联电阻和／或电容 `shunt`。默认仍需为每个信号孔提供串联 R、L、两端合计并联 C、有效频带及依据。也可显式开启下述自动模式。手填 π 型参数代表整组过渡相对直线模型的增量，需含回流和孔口效应。原示例假设为 2 mΩ、1.1 nH、两端各 0.25 pF。它们没有从试片提取，不能套用到其他板上。
- **电路限制**。只接受单一无环树，理想化焊盘、宽度台阶、直角及钝角节点。走线沿中心线计到节点，完整走廊单独复查。只有符合孔口条件的反焊盘可由指定模型代替。残桩、折返近邻、未解释的缺口、悬空线端、异网接触、负载不全会阻止电路输出。最高频率下孔筒长度、最近直连回流孔距离、反焊盘直径和焊盘尺寸均按最短介质波长的 1/20 筛查。每段至少 3 倍相邻介质高度。最多 128 条电路边，边数乘频点数不超过 262144。
- **数值复核**。逐支路折算复反射和输入导纳，沿两个端口间的路径级联。检查无源性、互易性、适用时的无损能量守恒、两档截面网格和计算域。另算相邻频点中点，并根据复数 S21 在局部最接近零的位置补算可能的深陷波。插损峰变化超过 0.1 dB 时拒绝输出电路扫频。有限频点检查无法证明任意窄峰都已捕获。

当前入口沿用[嘉立创](jlceda.md)和 [KiCad](kicad.md) 读板边界。无法解释的铜、复杂焊盘或缺失的层叠可能在局部评测前阻止读板。求解不包含任意多导体耦合、封装、有源 I/O、连接器、辐射或三维全波效应。条件电路不能直接当作跨层眼图或整板硬件验证。

## 不手填过孔 R/L/C 的准静态通道

[自动六层板示例](../examples/board/assembly/auto-via-route.json) 不含手填过孔参数：

```sh
python -m pcbphys.board examples/board/assembly/auto-via-route.json --analysis path --circuit --touchstone run/auto-six.s2p -o run/auto-six.json --html run/auto-six.html
```

在已有 `circuit` 中设置 `"auto_via_model": true`，即可估算 `vias` 未覆盖的信号孔。`vias` 中完整的手填模型始终优先，继续按其自己的 `valid_to_hz` 检查；不开启自动模式则保留原来的严格覆盖要求。端口、负载和理想转角假设仍需由任务声明。45° 转角按相邻直线段级联，不引入额外弯角寄生，也不拼接跨越未解释参考缺口的局部窗口。

自动模型只接受无残桩、两臂接入的短镀铜通孔。`stop_hz <= 1 GHz`，完整孔筒/回流环路尺寸不超过最短介质波长的 1/20。最近回流孔还必须位于每个跨越参考层的同一连通参考铜内，距离不超过 `auto_via_max_return_mm`（默认 5 mm，可调小）。每个中间层均需保存指定参考网实铜及独立、近圆的反焊盘。缺少这些信息、回流过远、几何异常、超频或存在残桩都会 `abstain`，标出孔 ID、坐标与原因，不输出通道 S 参数。

反焊盘形心与孔心偏差不超过 0.05 mm，相对形心的最大与最小半径之比不超过 1.25。按真实孔心检查孔盘最小净距为正，并用最远顶点复查电尺寸。`model.provenance.antipad_geometry_by_layer` 逐层记录 `center_offset_mm`、`roundness_ratio`、`min_land_clearance_mm` 和 `outer_radius_mm`。独立的 `barrels` 均匀孔筒试片仍使用原有严格判据。

模型使用以下工程近似，不能据此声称实物误差为 1%–2%：

- **R**：钻孔按成品孔解释，默认径向镀厚 `auto_via_plating_um=20` µm，可覆盖该假设。用铜环截面积、接入层铜中心间距和 20°C 铜电阻率求信号柱与最近回流柱的串联直流电阻，再用有限厚铜壁的趋肤近似逐频求 R(f)。薄壁条件要求镀厚不大于孔半径的 1/4。输出的 `series_ohm` 是扫频上限处的值；`provenance.dc_loop_ohm` 为直流值。走线选择 `lossless` 也不会删除自动过孔的铜损。
- **L**：复用 `loops.barrels.pair_exact_nh` 的双圆柱解析外部环路电感，长度取有效信号段，外半径包含镀铜。仅使用最近的完整直连回流孔；忽略其他并联回流孔、孔口平面扩散和内部电感。
- **C**：用保存反焊盘的等面积直径和孔盘直径逐介质层累加经验式 `C[pF]=(1.41/25.4) Σ εr·h_mm·Dpad/(Dantipad−Dpad)`。反焊盘不同的相邻层按两端贡献平均，表层介质使用最近的内部反焊盘。总电容均分到 π 两端。该经验式的边缘场误差未经实物标定，报告明确标为未量化不确定度，不代替三维提取。

实际采用的参数位于 `r.circuit.links` 的 `kind="via"` 条目内；自动条目的 `model.scope="automatic_quasistatic_via_pi"`，`model.provenance` 记录坐标、有效长度、回流孔、逐层反焊盘尺寸、电阻频点和假设。`r.circuit.provenance.via_models` 汇总来源。HTML 展示参数与估算边界，导出的 `.s2p` 也附带自动估算说明。输入任务与显式模型卡不被改写。

## 导出与批量调用

```sh
python -m pcbphys.board examples/board/assembly/tree.json --analysis path --window W1 --touchstone run/local.s2p -o run/tree.json
python -m pcbphys.board examples/board/assembly/tree.json --analysis path --circuit --touchstone run/conditional.s2p -o run/tree.json
```

两者各自使用独立的参考面。`--window` 仅从选定区段的起点到终点，`--circuit` 按声明的两个焊盘排序。导出前复核来源、频率、端口及数值条件。请求未通过的电路不会自动导出局部直线。将报告放在工程目录以外。Python 也可调用 `board.write_route_touchstone(report, path, analysis="path", window="W1")` 或用 `circuit=True` 代替 `window`。

对同一块板反复改变频带、端接或计算精度时，可使用 `RouteSession`。它保存最近一块板的解析数据和最多 32 组几何结果，每次重新进行数值计算并复核文件内容。板文件、工程索引或层叠单位变化时会重新读板。带有其他分析类型的任务按普通入口运行。

```python
from pathlib import Path
from pcbphys import board

base = Path("examples/board/assembly")
job = board.load_task(base / "tree.json").model_dump()
session = board.RouteSession()
for pf in (1.0, 4.7, 8.0):
    job["analyses"]["path"]["circuit"]["loads"]["R1.1"]["capacitance_pf"] = pf
    item = session.solve(job, base_dir=base)["analyses"]["path"]
    model = item["result"]["circuit"]
    print(pf, model["status"], model["metrics"], model["quality"]["reasons"])
```

`python -m pcbphys.physics --root examples` 也会在同一进程的纯 `route` 任务之间复用几何。向标准输入逐行发送以下请求。默认摘要在 `result.analyses.path.route` 中给出位置和物理量，完整结果需 `"summary":false`。C++17 库加速截面和传输线等已有数值内核，拓扑整理及分支拼接由 Python、Shapely 和 NumPy 完成。

```json
{"id":"clock","task":"board/assembly/tree.json"}
```

## 怎样核对电路实现

[测试](../tests/test_route_network.py)独立按图写出 ABCD 矩阵。[ngspice 脚本](../benchmarks/external/route_spice.py)用手工给定的接线和元件值从两个端口分别激励，比较 5 MHz 到 1 GHz 的 200 个交流频点及独立的直流闭式解。对照共用截面阻抗和单位长度时延。它验证分支、端口顺序和级联公式，不能标定介质或过孔模型，也不能给出实物误差。

```sh
python -m pytest -q tests/test_board_route.py tests/test_route_network.py tests/test_route_session.py tests/test_route_reference.py
python -m benchmarks.external.route_spice --ngspice /path/to/libngspice.so -o run/route-spice.json
```

Windows 下可将库路径换成本机的 `ngspice.dll`。保存的 [`routes` 对照结果](../artifacts/physics/reference.json)给出每个方向的最大复数误差、板文件与网表指纹及软件版本。两例的最大绝对差均小于 4 × 10⁻¹²，验收门槛为 10⁻⁸。
