# 五个 Manager 开发准备清单

Jarvis-HEP · 代码起点 `c8d5e4af` · [设计](calculator-packs.md) · [台账](calculator-packs-ledger.md) · [首期实测](baseline/validation.md) · [恢复演练](baseline/recovery.md)

**本清单保留开工时的计划。** 当前进度见[开发台账](calculator-packs-ledger.md)和[五方结果](five/README.md)。

**第一步复测 B09。** 先让同一份归档输入分别走普通队列和背压队列，再定位授权、排队时间记账及 Redis 脚本的成本。保留这组结果，后面移交归档职责时还要用它做对照。

开工时的 `CandidateFactory` 已联通四个 Manager，默认 CLI 仍使用 `TaskFactory`。本轮准备工作没有改动运行行为。下轮范围为完善四个 Manager，加入 ArchiveManager，在隔离环境完成五方联测。预计代码开发 6–10 小时，含分项回归、短测、提交和台账约 8–12 小时。发生故障复现或性能退化时重新估算。

## 开发完成和生产启用分开记录

- **开发完成**要求下面每项有实现、故障用例、相关回归和短测记录。缺少证据或有失败时写明未决项。保留现有 YAML、Worker 数量、插件接口和旧协议，候选仅由隔离测试显式装配。
- **生产启用**仍受 C08 约束。24 小时长稳、跨控制器接管、监控功能对等、真实计算及慢盘验收继续挂账。允许先在独占测试环境开发 M05。不能据此把 C08 改成已通过，不能让两个恢复者同时管理同一进程或目录。
- **暂缓** M06、新快照格式、外部 DNN 状态接口改动和生产切换。保留现有 checkpoint 与 resume 行为。后续再讨论 1 分钟和 5 分钟周期，小时方案仅作历史对照。频率、冻结时长和吞吐容差均待评估。

## 按提交拆分

每行对应一个可独立复查的变更。先固化可重复触发的失败或测量，再实现、回归、更新台账并提交。遇到互斥、结果一致性或控制权错误时，保留故障现场并先修复。性能未决项可以继续在隔离环境比较，禁止据此切换默认路径。

| 顺序 | 负责人和入口 | 必须验证的行为 | 证据 |
| --- | --- | --- | --- |
| 1 | TaskManager · [授权脚本](../../../jarvishep2/management/tasks.py) 与 [背压队列](../../../jarvishep2/queue/_redis_dispatch.py) | 对照普通、背压开放、短暂停发再恢复。分别计时领取与终态提交。保留实例、代际、许可和原始尝试校验，丢回包重试只产生一次有效反馈和归档 | G02、G05、B07、B09 |
| 2 | GeneralManager · [状态和许可](../../../jarvishep2/management/general.py)、[管理循环](../../../jarvishep2/management/team.py) | 同时暂停、限流、排空和停止，打乱解除顺序。停滞时外层续租不能延长领取许可。归档慢操作不能阻塞许可刷新。管理线程退出后报告原因 | G03、G06–G08、B08、B10 |
| 3 | WorkerManager · [实例管理](../../../jarvishep2/management/workers.py)、[恢复顺序](../../../jarvishep2/management/recovery.py) | 启动失败、连续崩溃、迟到报告、冷却补员和退出交错。按 YAML 补足，停止后不补员。保持就绪后 1 秒监控阈值下 3 秒健康作业不误杀 | G01、G04、T08、T10 |
| 4 | CalculatorManager · [目录保护](../../../jarvishep2/management/lifetime.py)、[安装控制](../../../jarvishep2/calculators/runtime_preparer.py#L197)、[监督入口](../../../jarvishep2/runtime/_runtime_supervisor.py#L1061) | 把物理目录核验前移到安装控制首次写入前。模拟旧标记、同根别名、重装中断、延时写入。拒绝启动时旧控制文件不变。无停写证据不放号、不重派。监控区分占用和隔离 | T01–T13、B01–B06 |
| 5 | ArchiveManager · 监督与背压 | 将存活检查、重启决策、压力观测接入候选。模拟进程退出、重复报告和停止时重启。线程及进程模式分别测试，只有一个执行者能重启或调节同一闸门 | G03、G07、G09、B09 |
| 6 | ArchiveManager · 交付与封存 | 逐一中断批写、回执、打包和退出。核对正确代际、UUID、分片及附件。写失败不报成功，回执丢失先查已提交记录再决定如何恢复 | G05、G06、G09、B11 |
| 7 | GeneralManager · 五方联测 | 两类采样器、用户暂停叠加慢盘、单池隔离、Worker 与 Archiver 先后退出。复核终态、剩余在途、数据库、目录和旧版回退。另跟踪历史日志线程写已关闭流问题 | G01–G09、B07–B11 |

## ArchiveManager 的交接顺序

**先固定归档职责归属，再启动服务。** 启动时选定本次运行的唯一归档监督者，停止前不做在线移交。保持 `Sampler → Redis → Worker → Redis → Archiver` 数据路径。Worker 正常提交不等待管理线程逐点批准。

| 环节 | 当前入口 | 候选路径的职责边界 |
| --- | --- | --- |
| 运行控制权 | [RuntimeSupervisor 续租循环](../../../jarvishep2/runtime/_runtime_supervisor.py#L425) | 外层保留 Redis 控制权、服务失效保护和紧急停止。候选启用时，外层的 Archiver 存活检查只送达一个负责人，禁止再独立拉起 |
| 生命周期 | [存活检查](../../../jarvishep2/runtime/_runtime_supervisor.py#L485)、[启动](../../../jarvishep2/runtime/_runtime_supervisor.py#L1085) | ArchiveManager 按运行代际、归档实例及事件去重。先确认旧写入者退出，再复用现有启动入口。不能确认时暂停新增领取，保留证据 |
| 背压 | [水位策略和轮询](../../../jarvishep2/runtime/archive_backpressure.py#L97)、[队列闸门](../../../jarvishep2/queue/_redis_dispatch.py) | 复用水位和迟滞规则。ArchiveManager 负责压力原因及闸门，GeneralManager 合并全局限制。TaskManager 在原领取操作内核验。解除压力不能解除用户暂停，已授权结果仍可交付 |
| 持久化 | [批提交](../../../jarvishep2/io/archiver.py#L217)、[回执](../../../jarvishep2/io/archiver.py#L528)、[FIFO 标记](../../../jarvishep2/io/archiver.py#L575) | Archiver 独占写盘。队列交付、批写提交、附件封存分别核对。复用已有回执和标记，不能假设所有模式都开启逐 UUID 回执。回执过期或归属不明时不宣告完成 |
| 封存与停机 | [样本桶](../../../jarvishep2/queue/_redis_sample_buckets.py#L380)、[归档屏障](../../../jarvishep2/runtime/_scan_driver.py#L244)、[退出](../../../jarvishep2/runtime/_runtime_supervisor.py#L1355) | 先停止提案，排空已授权尝试，确认结果生产者停止。核对尾批持久化、所需附件与打包状态，再注销管理登记并交还控制权。紧急退出单列未结清项，强制停止不能当作落盘证明 |

**重点故障窗口**是批写已经成功而 Redis 回执尚未发布，以及 Redis 已确认标记而样本桶记账失败。现有 `_note_last_flushed` 在桶记账失败时记录警告，标记本身无法证明所有附件已封存。应在这两处注入异常，检查恢复后不重复写同一结果、不静默漏附件。未来 checkpoint 可消费经核验的归档边界，本轮不实现定时器或版本发布。

## 性能对照

| 先前观察 | 下轮优先检查 |
| --- | --- |
| [B09 背压队列](baseline/B09.jsonl)吞吐比 0.939，95% 区间 0.899–0.955 | 拆分领取、提交、等待记账。分开记录 Redis 内部命令和客户端往返。优化不能删减安全校验 |
| [8 Worker 背压实扫](baseline/admission.jsonl)扫描比 0.986，含启停 1.175 | 两边均开启样本存储并确认闸门生效。增加可控慢盘和恢复，计入整段停顿 |
| [8 和 32 Worker](baseline/C08.jsonl)扫描比 1.002、1.026，区间下界 0.900、0.907 | 加长单轮、固定输入和并行度，交替顺序。保留慢轮。机器负载变化时标为未决 |
| [B10 隔离](baseline/stress.jsonl)只测资源层 | 补测真实管理循环中阻塞一池清理时，健康池有效吞吐、等待 p95、许可余量与重派次数 |

每个场景先同版本预热，再交替跑至少 7 对。比较相同有效点数，分别报扫描和全程吞吐，记录配对中位数及 95% 区间。沿用[台账建议](calculator-packs-ledger.md#性能验收)，吞吐比下界至少 0.97，竞争等待 p95 比不高于 1.10。样本不足时增加轮次。结果校验、错放目录、漏点、重复提交、饥饿和控制权失效单独判断。

**对照版本**包括旧路径、四个 Manager 和五个 Manager。开工时的 `--paired` 只比较旧路径与当时的候选实现。M05 开发前留存四方基线，并在隔离测量入口加入明确的四方与五方选择及运行时断言。B11 的持续慢盘和封存故障还需新用例。禁止用旧版与五方的总差值代替归档迁移的开销。

## 开工命令

以下是历史准备记录。当前五方比较使用 [复跑命令](five/README.md#复跑命令)。

从 Jarvis-HEP 根目录执行。当前准备阶段已核对 Python 3.13.13、Redis Server 8.8.0，收集以下 236 项测试，并用报告脚本复算 5 份已有数据的 10 组结果。未运行新扫描。正式开发时先记录当时版本和工作区差异，使用私有 Redis、临时项目与独立目录。性能测量期间不并行跑回归。

```sh
git rev-parse HEAD
git status --short
R=.github/reviews/2026-12-20
python3 -m scripts.benchmark_manager_report "$R"/baseline/{C08,admission,compat,B09,stress}.jsonl

# 只收集用例。开发时去掉 --collect-only 可执行这组回归。
python3 -m pytest -p no:cacheprovider --collect-only -q \
  tests/test_management.py tests/test_manager_factory.py \
  tests/test_manager_packs.py tests/test_invocation.py \
  tests/test_watchdog_races.py tests/test_worker_failure.py \
  tests/test_worker_pool.py tests/test_calculator_modes.py \
  tests/test_layer_concurrency.py tests/test_monitor_snapshot.py \
  tests/test_archive_backpressure.py tests/test_archiver_handoff.py \
  tests/test_archiver_parity.py tests/test_sample_bucket.py \
  tests/test_runtime_finalization.py tests/test_sampler_plugins.py::test_interrupt_and_scan_mode_stop_backpressure_wait \
  tests/test_checkpoint_atomic_write.py
```

以下只在开始开发后执行。输出写到新建的临时目录。先检查每条命令的退出码及轮数，再把有效数据和失败记录整理进台账。保留已有基线。

```sh
out=$(mktemp -d)
git rev-parse HEAD > "$out/revision.txt"
python3 -m scripts.benchmark_manager_tasks > "$out/tasks.jsonl"
python3 -m scripts.benchmark_manager_scan --paired --admission --label before > "$out/admission.jsonl"
python3 -m scripts.benchmark_manager_scan --paired --label before > "$out/scan.jsonl"
python3 -m scripts.benchmark_manager_report "$out"/{tasks,admission,scan}.jsonl
python3 -m pytest -q --tb=short
```

现有默认门禁会排除慢测。分项回归需显式指向相关文件，新增测试也要加入清单。6 个旧协议已知竞争复现单列。提交记录至少写明修改项、版本、实际测试及未运行项、配对原始记录、风险与下一步。只提交本项文件，保持其他工作区改动原样。
