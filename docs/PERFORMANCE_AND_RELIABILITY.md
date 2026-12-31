# 效率与恢复验证

日期：2026-11-02。范围：本地桌面 beta，不建远程库、不发布安装包。

本页记录较早一轮的测量和当时限制。随后已补上真实 130 万细胞参考分析、分析分支与
过期窗口写入保护，最新状态见 [后续验证](MILLION_CELL_VALIDATION.md)。

## 参考与落地

参考 [CELLxGENE 的接口设计](https://github.com/chanzuckerberg/cellxgene/blob/main/dev_docs/REST_API.md)
将坐标和表达分开传输，参考
[ShinyCell2 的 HDF5 存取](https://github.com/the-ouyang-lab/ShinyCell2/blob/main/R/makeShinyFiles.R)
减少不必要的数据加载；没有复制这些项目的源码，也不声称已达到它们的全部能力。

- WebGL 场景只加载一次，使用本地 Plotly 增量更新；换基因不重传坐标、不重置平移缩放。
- 基因读取在后台执行，只保留当前读取和最新待处理请求，避免连续搜索堆积任务。
- 项目内压缩基因缓存上限 64 MiB，重启后可复用；源文件身份变化后不会复用旧向量。
  缓存损坏、不可写、空间不足时回退到源文件，不把缓存当作原始数据。
- GUI、AI 计划和命令行共用结果提交。只读分析复用已有矩阵检查点，不重复写整份 H5AD。
- 新矩阵先写临时文件，再更名；项目清单提交后才清理旧矩阵。重复运行同一步骤也使用
  不同物理文件，避免提前覆盖最后一份可恢复数据。
- 保存输出引用和摘要，进入结果页时按需加载；移动项目后调整项目内部输出路径。
- 停止请求在进度检查点或提交前取消当前步骤并恢复已保存状态。已进入保存阶段时完成保存；关闭窗口等待工作线程结束。
  AI 计划停止不会显示为整套流程完成。未增加侧边栏模块或操作按钮。

## 数据与测量

公开 PBMC 项目检查了检查点保存、只读结果提交与重开。合成百万点测试只检查浏览器，
不能代表真实矩阵分析。参见[公开大矩阵的参考分析](MILLION_CELL_VALIDATION.md)。

## 回归保护

自动测试涵盖同一步骤重跑、矩阵写入中断、清单保存失败、原始输入不可被清理、
首次只读结果仍保存数据、缺失检查点显式报错、项目移动后的输出引用、缓存容量/损坏/
不可写/源文件替换、连续搜索、原地坐标修改、停止保存及安全退出。
正式目录最终运行：152 项测试全部通过（25.42 秒），静态检查通过。32 条上游警告包括
小型模拟数据拟合、缺少线粒体符号和第三方弃用提示；没有将警告计作独立生物学验证。

复现（从项目根目录运行，输出目录必须尚未使用，以区分冷读和缓存）：

```bash
PYTHONPATH=src python3 scripts/benchmark_efficiency.py \
  --source /absolute/path/example.h5ad \
  --memory-data /absolute/path/s02_ambient.h5ad --output /absolute/path/fresh-backend
PYTHONPATH=src python3 scripts/validate_large_browser.py \
  --source /absolute/path/example.h5ad \
  --metadata /absolute/path/reviewed_cell_metadata.csv \
  --language zh --output /absolute/path/fresh-browser
PYTHONPATH=src python3 scripts/validate_large_browser.py \
  --synthetic-cells 1000000 --language en --output /absolute/path/fresh-million-viewer
```

## 尚未解决的差距

- 百万级真实矩阵的统计分析、稳定内存上限、GPU/跨机器性能未验证。合成图压力测试
  不能代替这些验收，百万点换基因仍需几秒。
- 图表/表格尚未完整版本化；检查点保护不能回滚计算库对内存对象的原地修改，也不等于
  已有可恢复分析分支。异常进程终止可能遗留未引用文件，暂不自动删除以免误伤用户数据。
- 此轮当时没有多进程写入锁；后续已增加短期清单锁和过期窗口保护，详见后续验证。
- 多样本设计和 SoupX 的上轮真实验证仍然有效，本轮并未增加独立生物学重复验证。
- scVI/scANVI、差异丰度、多模态/空间、AI 闭环评测、干净机器安装及签名分发仍是后续工作。
