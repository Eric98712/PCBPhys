# 参与 PCBPhys

欢迎提交可复现的算例、模型改进、独立对照、文档修正和测试。可以用中文或英文提交 [Issue](https://github.com/Eric98712/PCBPhys/issues) 或 Pull Request。

## 报告一个物理问题

1. 准备可公开的最小几何与任务，说明叠层、铜厚、材料、参考面、端口、激励、负载、频带和单位。避免上传客户工程、设备序列号、个人信息或未授权的器件模型。
2. 附上运行命令、Python 与 PCBPhys 版本、预期结果和实际 JSON。遇到 `abstain` 时保留 `reasons`、原始数值设置和几何坐标。
3. 对照实测时说明校准方法、参考面、不确定度和样品数量。对照仿真时说明网格、边界、端接与停止条件。请把测量、数值对照和经验估计分别标注。

## 本地开发

在独立的 Python 3.11+ 环境和仓库根目录执行。

```sh
python -m pip install -e ".[dev,si-reference]"
python examples/compare_routes.py
python -m pytest -q tests/test_public_example.py tests/test_candidate_stream.py
python -m pytest -q
```

完整验收步骤见[复算说明](docs/release.md)。有些报告按原文件字节核对，提交前请检查差异，避免改动无关的参考数据或换行。临时波形、未公开样本和本机日志可放在被忽略的 `run/` 下。修改数值模型时，请解释物理假设、增加能暴露原问题的测试，并在相同边界条件下比较精度和速度。

## License

By contributing, you agree to license your original contributions under [GPL-3.0-only](LICENSE). For third-party data, provide provenance and redistribution terms. Please use a minimal, shareable example and distinguish measurements from numerical comparisons. See [data sources](THIRD_PARTY.md).
