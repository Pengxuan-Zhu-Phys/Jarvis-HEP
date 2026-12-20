# C00 扫描基线

2026-12-20 · master · `f8d76979` · macOS arm64 · Python 3.13.13 · Redis 8.8.0 · redis-py 8.0.1

运行代码改动前的实际工作区。原有 CLI、schema 和测试等未提交文件的[摘要](workspace.sha256)用于复查环境差异。未修改这些文件。原始扫描使用临时启动器，复跑入口整理为 [benchmark_manager_scan.py](../../../../scripts/benchmark_manager_scan.py)，任务卡见 [egg.yaml](egg.yaml)。

从仓库根运行，使用独立临时目录及临时 Redis。计时期间避免同时跑其他负载。

```sh
python3 -m scripts.benchmark_manager_scan --rounds 7 > /tmp/manager-scan.jsonl
python3 -m pytest -q -rx tests/test_manager_packs.py tests/test_redis_queue.py tests/test_sample_executor.py
```

## 读数

[逐轮原始数据](runs.jsonl)中，`scan` 是 CompletionSampler.run_distributed 的秒数，`wall` 是 Core.run 的秒数，含进程启动和收尾。`rate` 为实际 HDF5 行数除以 scan。每轮校验退出码、提交数、归档数、UUID 唯一性和成功状态。对 UUID、x、y、z、LogL 排序后计算 SHA256，检查相同配置结果是否一致。固定种子 11、批量 64，关闭样本目录存储，保留归档。Profile 采用八次试算上限。该计算使用 Opera，未经过外部 Calculator。

首批扫描包含冷启动。第 2–3 轮期间同时进行了少量测试和预检，保留所有轮次，不筛选最快结果。这批数值用于发现数量级退化。正式放行仍要在同一机器交替跑基线与候选，按[台账](../calculator-packs-ledger.md#性能验收)比较配对区间。

## 故障样本

[受控交错](../../../../tests/test_manager_packs.py)实际调用旧 Worker、池和清扫入口。两个对照都让 B 读到 2。普通与共享池上，旧归还或旧心跳清扫让 C 进入，B 读到 3。两种池在弹出后、登记前失败均出现空闲和占用同时为零。只对精确命中以上现象的旧版用例标记预期失败。启动失败、未到达屏障、其他输出和异常均会使测试失败。新协议必须单独通过相同故障注入，不接受预期失败。

## 端到端基线中位数

| 算例 | Worker | 每轮点数 | 点/秒 | 扫描秒 | 总秒 |
| --- | --- | --- | --- | --- | --- |
| egg | 1 | 4000 | 850.751 | 4.702 | 9.434 |
| egg | 8 | 8000 | 2573.101 | 3.109 | 9.234 |
| egg | 32 | 8000 | 3060.799 | 2.614 | 17.378 |
| profile | 4 | 800 | 918.208 | 0.871 | 5.886 |
