# AI 逐行读取眼图、PDN 与超标位置

`pcbphys.review` 是一个本地常驻评测入口。输入每行一个 UTF-8 JSON 请求，输出每行一个 JSON 结果。可混合 `.jlc` 嘉立创工程任务、`.eye` 眼图任务与 `.pdn` 平面对任务。用于反馈时省略原始波形和整组频率数组，不执行版图写入或修改操作。

```sh
python -m pcbphys.review --root examples --input examples/jlceda/review.jsonl --stats
```

[示例请求](../examples/jlceda/review.jsonl) · [逐行响应](../artifacts/review/review.jsonl) · [离线演示](../artifacts/review/index.html)

示例有 7 条请求，6 条有判定，其中 3 条超标，1 条跨槽拒算。预期退出码 3。去掉 `--input` 即可保持进程运行，调用方每写一行要刷新输入缓冲。`--stats` 只向标准错误输出总数。结束时若存在无效请求或输入为空，退出码为 2。其余任务有拒算为 3，全部完成为 0。

```json
{"id":"inspect-1","path":"jlceda/step.jlc"}
```

- `path` 相对进程启动时指定的 `--root`。嵌套工程相对任务目录解析，所有引用均需留在指定根目录内。可改用 `{"id":"…","task":{…}}` 直接发送完整任务，内联任务的工程路径相对 `--root`。
- `--native` 由进程启动方显式指定[可信的本机共享库](native.md)，仅作用于 PDN。逐行请求禁止指定动态库、外部程序和输出路径。该接口用于受信任的本机项目，不作为远程执行隔离环境。
- `status=ok` 后再读取 `verdict` 和 `metrics`。`pass` 与 `fail` 表示该组限值下的数值结论。没设眼图限值时为 `not_evaluated`，仍保留实算指标。`status=abstain` 或 `invalid` 时 `metrics=null`，查看 `reasons`。该行失败不终止后续请求。
- `markers[].kind` 区分 `section_impedance` 超限线段、`receiver_observation` 远端观测、`impedance_excess` 电源端口超标、`model_exclusion` 模型排除的位置。最后一项不能当作实测失效。转移阻抗的测量口 `at_mm` 和激励口 `drive_mm` 分开保存。没有原始坐标的显式传输线仅提供沿线距离。
- `source` 保留原始输入、逐行接口及求解器的可用摘要，`review_code_sha256` 标识评测接口的代码。`result_sha256` 可用 `pcbphys.contract.digest` 复算去掉该字段后的 JSON 对象。源文件在每个请求中重新读取，缓存仅复用与几何和参数匹配的数值结构。
- 请求与结果的 JSON Schema 可由 `python -m pcbphys.review --schema request` 与 `python -m pcbphys.review --schema result` 导出。针对组合条件和几何关系，运行时还会执行额外校验。

```python
from pcbphys.review.stream import Reviewer

engine = Reviewer("examples")
for case in ("control", "step", "plane", "slot"):
    reply = engine.review({"id": case, "path": f"jlceda/{case}.jlc"})
    if reply["status"] == "ok":
        print(case, reply["verdict"], [m["kind"] for m in reply["markers"]])
    else:
        print(case, reply["status"], reply["reasons"])
```

需要连续指标的训练系统可以读取眼高、眼宽、余量、各端口最大阻抗比和超标频段。不同激励、材料、目标曲线、频带或端接条件不能直接混合排名。已有[直流和信号综合接口](stream.md)继续独立运行。
