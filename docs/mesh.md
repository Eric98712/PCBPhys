# 铜层三角网格

`pcbphys.mesh.mesh_layer(copper, regions, max_edge_mm)` 把单层二维铜区离散成 P1 三角形。输入坐标均为 mm。调用方按网络名提供已经合并并挖除钻孔的 `Polygon` 或 `MultiPolygon`。Named region 输入为 `{名称: (网络名, 几何)}`。区域需要位于对应铜面内，可以跨孔但不能含铜外的面积。

返回的 `LayerMesh` 含节点坐标 `xy_mm`、整数三角形节点下标 `triangles`、每个三角形的网络名 `triangle_nets`，以及接触区域到三角形下标的 `region_triangles`。三角形按逆时针方向编号。一个三角形可以同时属于多个相互重叠的接触区，面积积分时对每个区域分别计入。跨孔、凹形和相邻共边的区域均保留明确约束边。

`max_edge_mm` 是单元边长上限，`max_nodes` 默认 250000。超过节点预算、几何无效、不同网络铜区相交或同网络铜岛仅点接触时会抛出 `ValueError`。不同铜岛会独立编号，因此不共享节点，也不会被三角形连接。

以下例子检查接触区的网络归属。

```python
import shapely as sh
from pcbphys.mesh import mesh_layer

board = sh.box(0, 0, 10, 1) - sh.Point(5, 0.5).buffer(0.2)
contact = sh.box(0, 0, 1, 1)
mesh = mesh_layer(
    {"VCC": board},
    {"input": ("VCC", contact)},
    0.1,
)
assert (mesh.triangle_nets[mesh.region_triangles["input"]] == "VCC").all()
```

算法先叠置铜边界与接触区边界，再对约束线分段，随后使用 GEOS 约束 Delaunay 三角剖分。全局边二分细化使最长边不超过上限，同时让相邻三角形共享相同中点。网格在生成后核验总面积、边界周长、拓扑关系和单元形状。近浮点误差的重叠边界会尝试使用与坐标精度相称的局部网格叠置。极薄特征可能产生病态单元，此时明确失败，不会悄悄忽略几何。

上述步骤用于第一档网格。多档求解从第二档起保留原有顶点，将每个三角形的三边中点相连，一分为四，同时继承材料、网络和区域信息。孔壁薄壳沿同样的规则细化，接缝共用电位。`max_nodes` 在任务级计入所有层的面内节点及薄壳新增的内部节点。报告将两者分别列为 `mesh_nodes` 和 `wall_internal_nodes`。改变 `via_sides` 会改变原始铜轮廓，需要单独建模检查。

可离线运行网格测试。

```powershell
$env:PYTHONPATH = "src"
.\.venv\Scripts\python.exe -m pytest -q tests/test_mesh.py
```
