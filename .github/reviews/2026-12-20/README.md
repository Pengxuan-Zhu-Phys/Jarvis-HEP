# Jarvis-HEP 2.1.5 工程审查记录

> 历史记录，以下结论和复现脚本针对当时的提交。当前版本请查阅[五个 Manager 的开发台账](calculator-packs-ledger.md)、[内置采样器断点方案](checkpoint-internal.md)和[使用说明](../../../README.md#outputs)。

2026-12-20 · master · [96e2e046](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/README.md) · macOS · Python 3.13.13

**最先处理恢复失败后删除检查点、物理量错配和 CSV 状态污染。** 这三项可以独立修复，不需要先改变扫描时的 I/O 策略。问题 02 留作长期设计。针对半个月以上的扫描，拟每小时请求一次一致性快照，允许放弃最近一次成功提交之后的进度。详见 [每小时恢复方案](checkpoint.md) 和 [DNN 等外部采样器接入](checkpoint.md#外部采样器如何接入)。这项设计尚未实现。

本记录只覆盖 Jarvis-HEP 主仓库，重点追踪输入、采样、Worker 反馈、归档、恢复和诊断。依赖按已安装接口使用。未逐行审计全部源码，也未独立验证每种采样算法。下表记录审查时的状态，优先级是修复建议。源码链接固定到审查版本。

## 后续专题

2026-12-20 · 对照版本 `f8d76979` · [Manager Team 架构与 Calculator 互斥设计](calculator-packs.md) · [开发台账](calculator-packs-ledger.md) · [生产验收待办](calculator-packs-ledger.md#生产验收待办)

单槽实验复现了旧归还误释放新持有者、旧心跳清扫导致串写，以及取号中断导致容量减少。修订稿保留常驻 Worker、Sample 队列和逐次调用凭证，详见[五个 Manager 的职责](calculator-packs.md#职责与权限)与[故障恢复时序](calculator-packs.md#worker-7-崩溃时)。正常扫描无需逐点等待 Manager，管理层开销与资源协议分别验收。如需确认各项修复状态，请以开发台账为准。下文保留原始审查基线。

## 审查结论

| 优先级 | 范围 | 建议安排 |
| --- | --- | --- |
| P0 | 数据丢失风险、物理结果或记录身份错误 | 先保护已有结果，独立验证恢复协议 |
| P1 | 任务停滞、重复历史、统计失真 | 补齐故障处理和科学诊断测试 |
| P2 | 输入边界、检查模式和资源占用 | 按使用频率和扫描规模安排 |

### P0 · 数据完整性

**01　显式恢复失败可能删除原检查点。** 在 `Jarvis2Core.prepare_resume(resume=True)` 后调用 `set_sampler`。Grid 缺失 `all.pickle`、CSV 源内容变化、Random 计数不一致都触发了从头运行，`runtime.pickle` 消失，下一点索引为 0。旧结果仍可能留在输出目录。底层校验能发现错误，但 [Core 的恢复分支](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/runtime/_resume_service.py#L552-L559) 随后执行了[删除逻辑](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/runtime/_resume_service.py#L494-L519)。[已有测试](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/tests/test_sample_checkpoint.py#L339-L372) 只覆盖了底层拒绝。

验收时应从 Core 或 CLI 显式恢复，确认返回失败、原文件字节不变、没有提交新点。应在修改扫描状态之前完成校验。[三个复现用例](probes.py#L47)

**02　计算已完成，归档仍可能缺行。** 单点 Random 收到反馈并保存快照后，模拟 Archiver 尚未提交就中断。[恢复时清空队列](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/queue/redis_queue.py#L541-L559) 后，待归档记录从 1 变为 0，待重算集合为空，采样器已耗尽。这是当前计算快照与输出解耦留下的可靠性缺口。复现使用内存 Redis 和真实快照文件，没有模拟物理断电。拟以最近一次完整提交为界，保留界内结果和在途任务的重放信息，隔离界外输出。[复现用例](probes.py#L328) · [设计取舍和验收矩阵](checkpoint.md)

**03　Profile1D 最优参数与物理量来自不同试算。** 默认重跑物理流程时，[优化器](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/calculators/profile1d.py#L190-L202) 返回最佳参数和分数，[执行器](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/runtime/sample_executor.py#L509-L525) 仍保留最后一次试算的部分观测量。以 `prediction = 10t`、最小化 `(t − 0.4)²`、两次试算为例，返回 `t = 0.381966`，应得 3.819660，实际得到 6.180340。后续似然可能读到混合状态。

以同一基线进行各次试算，恢复最佳点的完整物理状态。若需要保留文件产物，应验证文件与最佳点一致。另行观察到 [max_attempt 设为 1 仍会执行两次](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/calculators/profile1d.py#L158-L164)，建议明确最小预算并测试边界。[观测量复现用例](probes.py#L85)

**04　CSV 回放可能继承旧的运行状态。** [默认列选择](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/sampling/csv_sampler.py#L152-L170) 会带入来源表的元数据。[归档器](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/io/archiver.py#L267-L277) 对系统字段使用 `setdefault`，导致本轮的 `(0, Completed)` 被写成旧表的 `(77, Failed)`。使用本项目导出的 CSV 回放即可遇到。归档时应由本轮结果决定 UUID、索引和状态，来源值按需另存。验收覆盖保留和不保留样本目录两种模式。[复现用例](probes.py#L105)

### P1 · 故障恢复和诊断

| 编号与证据 | 观察到的行为 | 修复验收 |
| --- | --- | --- |
| 05 [反馈发送失败](probes.py#L172) | [Worker](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/runtime/worker.py#L685-L700) 先设置提交成功标志。模拟反馈写入失败后标志仍为真，[主循环](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/runtime/worker.py#L849-L864) 可能继续 ACK，导致采样器等不到反馈。 | 反馈丢失时能重试或明确失败。重复提交不应重复计数。 |
| 06 [重试耗尽漏发反馈](probes.py#L160) | [Watchdog](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/runtime/factory.py#L524-L553) 为 AdaptiveBridson 提交一条失败结果，反馈队列却为空。 | 结束对应的等待，明确标记无效点。正常路径和重试耗尽路径共用终态处理。 |
| 07 [运行数重复扣减](probes.py#L165) | [回收任务](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/queue/_redis_proc_board.py#L379-L392) 与[补交失败结果](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/queue/_redis_task_broker.py#L180-L197) 各减一次。原始 `running` 变为 −1，下一任务运行时显示 0。 | 在途任务只释放一次，检查原始计数和监控读数。 |
| 08 [内置 MCMC 历史重复](probes.py#L188) | 两链第 1 步保存，完成第 2 步后从第 1 步恢复。[历史文件持续追加](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/sampling/mcmc_sampler.py#L996-L1023)，产生 6 行，只有 4 个唯一的链与步数组合。 | 快照记录已刷盘的历史前缀，恢复前核验并处理多余尾部。原始评估记录可另行保留。 |
| 09 [拒绝步消失](probes.py#L271) | [诊断序列](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/sampling/mcmc_sampler.py#L1366-L1386) 只取接受步。两条合成链各接受 8 次后再拒绝 248 次，R-hat 和 ESS 仍为 0.8660 和 4.0。 | 保留拒绝后的重复状态，标明 [256 步内存窗口](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/sampling/Source/MCMC/chain_history.py#L9-L12)。分温度统计，标记停滞链，补充参数维度诊断。此例只验证诊断行为。 |
| 10 [外部程序超时](probes.py#L253) | 独立会话的后代进程持有输出管道。[收尾阶段](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/async_subprocess.py#L627-L643) 继续等待。0.3 秒超时、0.1 秒宽限，实测约 1.66 秒才返回。 | 对管道读取收尾设上限，记录截断并回收资源。时长受宿主负载影响。 |

### P2 · 输入、检查和资源占用

| 编号与证据 | 观察到的行为 | 修复验收 |
| --- | --- | --- |
| 11 [重复检查](probes.py#L211) | `DATABASE/test` 已有第 0 行，[加载历史状态](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/runtime/_resume_service.py#L314-L335) 仍给出起点 0，再次分配相同 UUID 和索引。 | 连续两次检查使用独立身份或独立输出目录。 |
| 12 [CSV 检查补空点](probes.py#L233) | 固定检查文件缺失，CSV 源只有 1 行，要求 3 点时，[随机补点](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/runtime/_scan_driver.py#L113-L163) 产生了两个空参数字典。 | CSV 按实际行数停止，输入错误应保留原始诊断。 |
| 13 [空行](probes.py#L130) 和 [UUID 表头](probes.py#L121) | [CSV 校验和回放](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/sampling/csv_sampler.py#L87-L180) 的解析规则不一致。空行生成全空点，表头 ` uuid ` 可绕过重复检查，前一个同名点结束后又能提交。 | 表头只规范化一次，校验、回放和恢复游标共用行规则。 |
| 14 [空 HDF5 分片](probes.py#L243) | 用同名空文件替换旧 HDF5 后，[转换结果](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/io/database.py#L137-L141) 为 `empty`，但[绘图数据源](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/io/database.py#L390-L401) 仍包含旧 CSV。 | 依据转换状态选择数据源，避免绘制历史残留。 |
| 15 [Redis 回执累积](probes.py#L296) | Random 归档 20 个点后仍有 20 条 UUID 回执。另一次直接归档 1,000 条后仍保留 1,000 条。[逐点回执](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/io/archiver.py#L527-L537) 在[内置扫描中默认开启](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/runtime/_runtime_supervisor.py#L1097-L1104)。 | 仅在有消费方时开启逐点回执，保留归档屏障。监测内存随扫描规模的变化。 |

## 后续工程改进

- **科学配置兼容性。** [配置标识](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/sampling/sample_checkpoint.py#L49-L56) 只纳入采样配置和单位信息。单独改变 Calculator 命令，标识不变。建议记录影响结果的计算器、操作模块、外部输入和版本，允许调整并发及日志。旧快照如何迁移需要单独决策。
- **内存与 I/O。** [Grid](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/sampling/grid.py#L18-L28) 物化整个笛卡尔积，[导出](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/jarvishep2/io/database.py#L476-L490) 一次读完整个分片。可分别试验按索引生成、分块扫描字段后再分块写 CSV。CSV 建立索引时可评估合并校验和文件指纹读取。先测峰值内存，再决定改造范围。
- **模块边界。** 优先统一 Worker 和 Watchdog 的终态提交。之后可将 AdaptiveBridson 几何运算、MCMC 诊断、数据库恢复与导出、CLI 手册数据从各自的大模块拆出。用行为测试约束重构。
- **持续集成。** [发布工作流](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/96e2e046a96c4c4b8a787706f15dd529e2b063fe/.github/workflows/publish-pypi.yml#L1-L10) 由发布和手动触发。建议 PR 跑快速回归，定时跑 Redis 故障和恢复测试，发布前在源码目录外验证已安装 wheel 及支持的 Python 版本。

## 验证与复现

审查时现有测试合计 **1,601 项通过**。其中快速测试 1,556 项，另选 12 项独立反馈测试和 33 项慢测试。没有运行所有慢测试和依赖兄弟仓库示例的用例。快速测试有一条 `PytestUnhandledThreadExceptionWarning`，日志监听线程写入已关闭的输出流，尚未确认根因。

[审查附件](probes.py) 保存了 **18 个独立运行的回归用例**，其中 3 个覆盖问题 01，2 个覆盖问题 13。它们断言期望行为，在审查版本上 18 项均失败。部分使用内部接口、模拟队列和合成数据。它们不参与默认测试收集，修复时应将相应断言迁入正式测试，尤其要补上真实进程的异常退出测试。

在安装了项目及测试依赖的仓库根目录执行。第一条只运行审查附件，其余三条对应原有测试的选择范围。

```sh
PYTHONPATH=.:tests python -m pytest -q --tb=short .github/reviews/2026-12-20/probes.py

python -m pytest -q --ignore=tests/test_task_schema_corpus.py \
  --ignore=tests/test_generational_plugin.py --ignore=tests/test_generational_plugin_runtime.py \
  --ignore=tests/test_operas_units_runtime.py

python -m pytest -q tests/test_generational_plugin.py \
  -k 'test_valid_terminal_including_negative_infinity or test_failed_or_invalid_score_gets_explicit_terminal_failure or test_strict_likelihood'

python -m pytest -q -m slow tests/test_mcmc_sampler.py::ConfigContractTests \
  tests/test_mcmc_sampler.py::EngineUnitTests tests/test_mcmc_sampler.py::DistributorMCMCTests \
  tests/test_worker_failure.py::IdleWatchdogTests tests/test_distributed_resume.py::CheckpointPathResolutionTests
```
