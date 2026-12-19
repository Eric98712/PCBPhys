# 多层板测试集

这 15 块 KiCad 板是用于数值复算的理想试样。它们没有适配特定板厂的压合表，也没有用于直接接入仪器的射频连接器或校准件。请先看[输入条件和边界](../../docs/multilayer.md)与[离线实验台](../../artifacts/multilayer/index.html)。

| 文件前缀 | 用途 | 需要留意的地方 |
|---|---|---|
| `supply-` | 轴向孔壁或周期薄壳的分层取电 | 轴向模型沿孔周等势。内层接触是理想电极，非器件焊盘 |
| `surface-` | 顶层和底层微带线 | 四层的槽例预期停止评分 |
| `buried-` | 内层带状线、采样窗口及电容区间 | 每侧端口内缩 3 mm。`gap` 有槽，`mixed` 上下参考网不同 |
| `transition-` | 通孔两端接入的层、参考网与残桩 | 允许只保留几何和拒算原因。不能推断整条通道的通过状态 |
| `barrel-` | 六层试板的三个内部层间区间 | 末位 1、2、3 选择不同的相邻内层。近、远和双孔试样可在相同层对内比较 |

`.json` 是单条物理任务，`.range` 是扫电容的任务，`evaluations.jsonl` 是混合批次。板路径相对任务文件解析。为了使示例可复现，全部材料与端接都按显式假设固定。将它们改为实物数据会改变结果和文件指纹。

## 生成副本

在项目根目录运行。需要已安装 `sexpdata`，KiCad CLI 路径按本机调整。生成器要求目标目录不存在，保留原有文件。

~~~powershell
python examples/multilayer/boards/generate.py run/fresh-boards --kicad-cli "D:\eda\bin\kicad-cli.exe"
~~~

只生成指定板时可加 `--case buried-6`。脚本使用项目内的接触封装，借助 KiCad 重铺铜并保存，再将实际填充多边形写入示例板，最后执行 DRC。不同 KiCad 版本可能生成不同文本和填充边界。复核重新保存对物理量的影响可运行 `python -m tools.multilayer_replay --kicad-cli "D:\eda\bin\kicad-cli.exe"`，仅操作试板的临时副本并重建评测报告。

批量调用可直接运行 `python -m pcbphys.stream --root examples/multilayer --input examples/multilayer/evaluations.jsonl --stats`。四项预期弃权会使该批次退出码为 3，后续行仍会继续处理。
