# 五方联测与扫描性能

2026-12-21 · [开发台账](../calculator-packs-ledger.md) · [职责与协议](../calculator-packs.md) · [开工清单](../manager-team-next.md)

**实验性开关，仅在独占环境中试跑。** 默认 CLI 继续装配 `TaskFactory`。对照组 `CandidateFactory` 管理控制、任务、Worker 和 Calculator。实验组 `FiveManagerFactory` 另接管归档。两个工厂见 [team.py](../../../../jarvishep2/management/team.py)。一个运行只启用一套恢复者。没有增加 YAML 开关，未改动 checkpoint。C08 未放行。

## 用真实任务试跑五方

开关只对当前一次扫描有效。在项目目录中用安装了当前版本 Jarvis-HEP 的环境执行。两种五方命令等价，同一任务任选一条。

```sh
# 原架构，默认 TaskFactory
Jarvis run bin/task.yaml

# 五方，推荐写法
Jarvis run bin/task.yaml --manager-team

# 显式选择五方时也接受 YAML 路径在前的写法
Jarvis bin/task.yaml --manager-team
```

- 任务卡不增加字段，Worker 数量和现有配置继续从 YAML 读取。裸路径 `Jarvis bin/task.yaml` 仍不能代替 `Jarvis run`。`check` 和 `validate` 不接受此开关。
- 五方启动后，`logs/<scan_name>/core.log` 会出现 `Manager Team active (FiveManagerFactory, experimental)`。开关不写入配置、不跨调用继承。启动失败会报告错误，程序不会自行换回旧架构重跑。
- 建议从新扫描名和独立输出目录开始，使用专用 Redis 和独占的 Calculator 工作目录。不要让两个架构并发操作同一批目录，或直接用旧版接管五方异常现场。`--resume` 保留已有语义，不提供跨架构接管。下次独立扫描省略开关即可使用旧版。

## CLI 开关实测

以 `e9283a59` 为起点，原有工作区改动保留。`--cli --paired` 在两个独立临时工程中分别调用正式 `main` 入口，保留真实的任务卡校验和启动流程，仅实验侧增加 `--manager-team`。两侧共用相同的采样参数和种子，各自使用私有 Redis 端口。基准脚本观察 CLI 创建的 Core，核对实际 Factory 类型、启动日志、管理巡检、归档线程与封存结果，不注入 Factory。此表全程从 CLI 入口计至返回和日志排空，包含命令解析与结果汇总，计时范围比下文的 Python 直接调用多。

[原始记录](cli.jsonl)包含预热后的 28 轮，每轮 8000 点。两档并发各交替七对，累计 224000 点。各轮提交数、归档数、唯一 UUID 数和行数一致，无失败点，各对数据摘要一致。报告使用同轮吞吐比的中位数，不能直接用两列点速中位数相除。

| Worker | TaskFactory 点/秒 | FiveManagerFactory 点/秒 | 扫描比与 95% 区间 | 全程比与 95% 区间 |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 3704 | 3857 | 1.032 [0.945, 1.204] | 1.008 [0.956, 1.120] |
| 32 | 3748 | 4134 | 1.008 [0.928, 1.161] | 1.094 [1.005, 1.149] |

两档扫描中位数未下降，区间下界低于 0.97，无法排除超过 3% 的退化。这组比较衡量两种架构的实际表现，不能单独归因于解析开关的耗时。保留实验性入口，C08 仍开放。

[CLI 回归](../../../../tests/test_manager_team_cli.py)覆盖默认、显式启用、连续调用、参数传递、无自动回退、命令冲突、帮助及真实双路径扫描。专项和关联回归 77 项、42 子测试通过，另跑 CLI 版本、运行结果、任务卡 schema 和运行元数据等 52 项、52 子测试通过，重复用例不累加。独立从临时项目调用已安装的 `Jarvis task.yaml --manager-team`，未注入 PYTHONPATH，退出码 0，32 个唯一 UUID 均完成入库，启动日志匹配，运行前后任务卡字节一致。

## 读数方法

同一台机器、相同输入，每个子进程用独立临时目录和本地私有 Redis。扫描吞吐取有效点数除以 `run_distributed` 时间，全程吞吐取有效点数除以 `core.run` 时间。后者含启动、排空和封存。对每一对求实验组吞吐除以对照组吞吐，再取中位数与配对 bootstrap 95% 区间。下界 0.97 是性能放行线。统计区间跨过门槛时仍有退化风险。竞争等待 p95 的比值越小越好，目标不超过 1.10。

每轮核对退出码、提交数、归档数、数据库行数、唯一 UUID 数、失败数，以及按 UUID 排序的 x、y、z、LogL 摘要。`managers` 标明实际装配，0 为旧版、4 为四方、5 为五方。`candidate` 只表示这一对的实验侧，不能跨文件推断版本。新对照脚本支持 `--warmup`，预热不计入样本，交替先后顺序。早期未指定预热的实扫保留首轮。后台巡检的毫秒数和资源池每秒操作数不能当作扫描点速。

## 最终实扫

运行代码 `fbcd2889`。前四行直接比较默认旧版和五方，最后一行比较同版四方和五方，两侧都开启背压与样本存储。七对中每对的原始摘要一致。默认测试在日志专项修复前为 1603 通过，343 未选中，953 子测试通过。测试输出另有 52 次日志线程写已关闭流的报错。

| 原始记录 | 场景 | Worker | 单轮点数 | 对数 | 对照点/秒 | 实验点/秒 | 扫描比与 95% 区间 | 全程比与 95% 区间 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [final](final.jsonl) | egg | 1 | 4000 | 7 | 1241 | 1315 | 1.056 [1.030, 1.066] | 1.016 [0.998, 1.035] |
| [final](final.jsonl) | egg | 8 | 8000 | 7 | 4354 | 4482 | 1.018 [0.984, 1.065] | 0.999 [0.998, 1.004] |
| [final](final.jsonl) | egg | 32 | 8000 | 7 | 4333 | 4595 | 1.103 [1.027, 1.123] | 1.085 [1.039, 1.109] |
| [final](final.jsonl) | profile | 4 | 800 | 7 | 2467 | 2585 | 1.029 [0.961, 1.083] | 0.999 [0.994, 1.019] |
| [admission](admission.jsonl) | admission | 8 | 2048 | 7 | 3243 | 3264 | 0.989 [0.979, 1.006] | 1.000 [0.997, 1.026] |

旧版对五方共 56 轮、291,200 点，全部入库且没有重复或失败点。EggBox 三组扫描和全程的区间下界都超过 0.97。Profile 每轮 800 点，扫描下界为 0.961，仍然存在不确定性。背压队列在独立进程模式下的增量开销用最后一行衡量，14 轮、28,672 点全部通过核对。B11 的线程慢写和 B09 的热队列微测仍有下界不达标的场景，不能据此放行生产切换。

## 运行中怎样处理故障

1. [TaskManager](../../../../jarvishep2/management/tasks.py) 在 Redis 领取和提交时核验原始尝试、Worker 实例和运行代际。领取额外需要有效管理许可。暂停期间允许已授权的结果交付。授权与提交分段计时见 [优化前](timing-before.jsonl)、[优化后](timing-after.jsonl)。
2. [GeneralManager](../../../../jarvishep2/management/general.py) 分来源合并暂停原因。外层 Redis 租约和管理许可独立。管理失败后撤销本代许可，迟到事件不能恢复新实例。Sampler 在提案边界读取本地状态。
3. [WorkerManager](../../../../jarvishep2/management/workers.py) 按 YAML 目标数补员。死亡按实例撤销，隔离检查期间占用原 Worker 编号。仅控制线程能重派和补员。连续崩溃触发退避，排空和停止期间不补员。
4. [CalculatorManager](../../../../jarvishep2/management/calculators.py) 在安装控制首次写入前保护物理目录和共享控制文件。Factory 内部快照按每秒最多 10 次批量读取槽状态，分别显示 free、busy、quarantined。若存在未核清的外部写入者，保留目录标记和在途记录。当前没有任务依赖路由，无法确认安全时显式暂停整场，禁止自动归还或重派。
5. [ArchiveManager](../../../../jarvishep2/management/archive.py) 独占进程替换与压力策略，外层续租循环只发通知。进程模式确认旧进程已退出，且代际、控制锁、待确认区、数据库和回执一致后，才允许有限重启。线程退出或带实体样本桶的进程中断需要人工核对。停机时先停归档监督、收拢结果生产者，再等待写入和打包结束。
6. [交付协议](../../../../jarvishep2/management/delivery.py) 将 FIFO 结果原子移到本代待确认区。原有 HDF5 批提交成功后，一次脚本登记批次凭证、UUID 与桶计数并移除对应前缀。可关闭逐 UUID 外部通知，FIFO 标记仍有回执。回包丢失只认本代本实例的同一提交凭证。磁盘写失败、发布中断或已写入但凭证缺失，保留现场。禁止盲目重放。
7. [封存核对](../../../../jarvishep2/management/seal.py) 在写入者退出后读取分片与主文件，核对唯一 UUID、已存在记录、当次回执和统计，检查样本桶计数、封存状态、清单和归档文件。该检查不覆盖每个压缩包内容的逐字节校验。运行内 UUID 集合和退出核对内存按点数增长，长任务峰值、退出延迟及跨控制器恢复仍待验收。

## 回退边界

保留旧协议作为默认路径。正常结束先核对数据库和样本桶，再注销登记、清理目录标记，最后释放控制权。异常现场保留 `hep:management:v1`、该 epoch 的待确认记录、物理目录标记和日志。先确认所有写入进程、外部后代和文件操作已停止，再比对 HDF5、回执与附件。仓库没有提供强制清理或在线换代命令。联测中的回退使用新建的独立 Redis 和目录重跑同一输入，不覆盖异常现场。

## 加长 Profile 复测

补测使用日志修复后的同一工作区，两侧均包含日志修复。预热后交替七对，14 轮共 56,000 点。加长后该组扫描下界达到 0.97。800 点短轮和其他未决项仍保留。该组单列，不与 800 点的结果合并。

| 原始记录 | 场景 | Worker | 单轮点数 | 对数 | 对照点/秒 | 实验点/秒 | 扫描比与 95% 区间 | 全程比与 95% 区间 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [profile](profile.jsonl) | profile | 4 | 4000 | 7 | 2591 | 2679 | 1.034 [0.984, 1.086] | 0.999 [0.994, 1.006] |

## 分项实扫与性能追查

前三行是各阶段四方对旧版。`supervise` 及后面三行是五方对同时期四方。`supervise` 只有监督和背压移交，`slow` 起包含待确认队列、回执和封存核对。早期的每阶段版本见台账，不能把不同阶段中的绝对点速直接相除。

| 原始记录 | 场景 | Worker | 单轮点数 | 对数 | 对照点/秒 | 实验点/秒 | 扫描比与 95% 区间 | 全程比与 95% 区间 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [before-scan](before-scan.jsonl) | admission | 8 | 2048 | 7 | 3561 | 3353 | 0.927 [0.907, 1.003] | 1.236 [1.211, 1.247] |
| [worker](worker.jsonl) | egg | 8 | 8000 | 7 | 3947 | 4152 | 1.027 [0.971, 1.308] | 1.001 [0.928, 1.078] |
| [before5](before5.jsonl) | admission | 8 | 2048 | 7 | 1671 | 1883 | 1.027 [1.004, 1.207] | 1.160 [1.149, 1.293] |
| [supervise](supervise.jsonl) | admission | 8 | 2048 | 7 | 1806 | 1835 | 0.988 [0.969, 1.082] | 0.983 [0.978, 1.059] |
| [slow](slow.jsonl) | slow | 8 | 2048 | 7 | 1907 | 1370 | 0.784 [0.517, 1.061] | 1.007 [0.961, 1.053] |
| [longer](longer.jsonl) | slow | 8 | 4096 | 7 | 1605 | 1513 | 0.943 [0.810, 1.134] | 1.126 [1.083, 1.195] |
| [bounded](bounded.jsonl) | slow | 8 | 4096 | 7 | 2288 | 2259 | 0.996 [0.964, 1.010] | 0.978 [0.977, 0.986] |

**B11 复现和处置。** 线程归档、样本打包、背压开，向每 64 行批提交注入 25 ms 延迟。2048 点首轮降速，因此加长至 4096 点并记录闸门事件和扫描期累计批写时间。加长测试中两组均没有触发背压。五方扫描期累计批写中位数 1.159 秒，四方 0.577 秒，更多写盘与采样并行。全程和扫描读数方向不同，尚不能将差异全部归因于某一个线程。`58ec0c70` 将本地同进程打包的预取量改为 1，并批量登记回执。重测两侧累计批写分别为 0.562、0.578 秒。扫描比中位数接近 1，下界 0.964。此项仍未放行。此模拟没有覆盖真实慢盘或长时间压满队列。

**B10 故障隔离。** [原始记录](isolate.jsonl)使用真实管理循环、Redis 授权和文件读写，模拟失效 Worker。阻塞已撤销实例的目录复核，独立健康池保持 2 个槽、4 个调用者。普通池吞吐比 1.009 [0.962, 1.050]，共享池 1.012 [0.984, 1.034]。两组等待 p95 比分别为 0.996 和 1.022。普通池吞吐下界未过线。管理许可 10 秒，最小剩余 9969 毫秒，未误补员。[五方故障测试](../../../../tests/test_five.py)另外使用真实 Worker 和归档子进程，覆盖用户暂停叠加模拟高水位、隔离阻塞、恢复补员和归档接替，且核对物理目录和最终行数。Random 和 Grid 同属 CompletionSampler 家族，另用 FixedSetSampler 子类提交恢复后的一点。

## 验证范围

- 五方混合故障与回退专项 3 项通过。扩大回归 241 项和 13 个子测试通过，6 项旧协议已知竞争按预期失败。归档背压专项已在第 5 项单独执行，各轮用例有重叠，不相加。
- 关键故障证据见 [任务和实例](../../../../tests/test_management.py)、[归档监督](../../../../tests/test_archive_manager.py)、[批写与交付](../../../../tests/test_archive_delivery.py)。真实子进程退出接替、重复退出、未经确认的批写、回包丢失、分片消失与附件缺失均有用例。
- 仅覆盖本地进程与隔离环境。未进行 24 小时长稳、真实生产负载、跨控制器接管或外部监控等价性验收。未实现新 checkpoint。

## 日志输出生命周期

日志专项之前，默认回归通过，但 Python 3.13.13 的 `logging.StreamHandler.emit` 在 `stream.write` 处记录了 52 次 `ValueError: I/O operation on closed file`。异常清理与 Grid 进度都是触发消息。此计数统计异常文本出现次数，无法推算扫描丢点数。

[最小复现](../../../../tests/test_logging_lifetime.py)先重定向标准错误，初始化 Jarvis 日志，再关闭旧流并切换到另一个流。修复前同步、队列两种控制台路径都复现，另外两项断言发现停机后仍挂着旧处理器。原 5 项中 4 失败，重配隔离 1 项通过。该复现证明了失效流路径，无法仅凭旧堆栈锁定每个触发用例中最先关闭流的对象。

- [日志实现](../../../../jarvishep2/logging/toplevel.py)检测失效的控制台流，尝试使用当前有效的标准错误流。无可用终端时文件继续记录。关闭时解除本次注册的入口，排空监听队列，再关闭自有输出处理器。不会关闭外部传入的终端。
- [测试清理](../../../../tests/conftest.py)在测试结束时排空进程级日志，不把临时输出或扫描目录带到下一用例。关闭和重新初始化均有专项用例。
- 日志、采样日志、运行时退出及测试筛选回归共 62 项、42 子测试通过。另对比 `fbcd2889` 日志模块与修复版，使用临时文件和内存控制台，每轮 2048 条 WARNING，计时含排空与关闭。同步和队列模式各预热再交替七对，双端逐轮核对条数。[原始记录](logging.jsonl)吞吐比分别为 0.990 和 0.988。该测量反映密集写日志的开销，不能换算为扫描点速。

修复提交 `d157e3b5`。同一份默认测试命令重跑，1609 项通过，343 项未选中，953 个子测试通过。完整标准输出和错误输出合并统计，`Logging error` 和 `I/O operation on closed file` 均由 52 次变为 0 次。关闭流计数与错误标题是同一批日志。该结果覆盖测试捕获流失效，不能证明所有外部宿主并发关闭文件的时序都已验证。

## 复跑命令

在 Jarvis-HEP 根目录执行。每条命令串行运行，保留原始文件。测试与扫描使用临时工程、独立 Redis 和子进程，需本地 socket 权限。`--paired --five` 比较四方与五方，加 `--vs-legacy` 后比较旧版与五方。只测旧版与四方时去掉 `--five`。

```sh
out=$(mktemp -d)
python3 -m pytest -q --tb=short tests/test_five.py \
  tests/test_management.py \
  tests/test_manager_factory.py \
  tests/test_manager_packs.py \
  tests/test_invocation.py \
  tests/test_watchdog_races.py \
  tests/test_worker_failure.py \
  tests/test_worker_pool.py \
  tests/test_calculator_modes.py \
  tests/test_layer_concurrency.py \
  tests/test_monitor_snapshot.py \
  tests/test_archive_manager.py \
  tests/test_archive_delivery.py \
  tests/test_archiver_handoff.py \
  tests/test_archiver_parity.py \
  tests/test_sample_bucket.py \
  tests/test_runtime_finalization.py \
  tests/test_sampler_plugins.py::test_interrupt_and_scan_mode_stop_backpressure_wait
python3 -m pytest -q --tb=short tests/test_archive_backpressure.py
python3 -m pytest -q --tb=short tests/test_logging_lifetime.py tests/test_logging_layers.py tests/test_sampler_logging_contract.py tests/test_runtime_finalization.py tests/test_pytest_slow_filter.py
python3 -m pytest -q --tb=short
python3 -m scripts.benchmark_manager --observe > "$out/observe.jsonl"
python3 -m scripts.benchmark_manager_stress > "$out/isolate.jsonl"
python3 -m scripts.benchmark_manager_scan --paired --warmup --five --vs-legacy --label final > "$out/final.jsonl"
python3 -m scripts.benchmark_manager_scan --paired --warmup --five --admission --label admission > "$out/admission.jsonl"
python3 -m scripts.benchmark_manager_scan --paired --warmup --five --slow --points 4096 --label bounded > "$out/bounded.jsonl"
python3 -m scripts.benchmark_manager_scan --paired --warmup --five --vs-legacy --workers 4 --points 4000 --label profile > "$out/profile.jsonl"
python3 -m pytest -q --tb=short tests/test_manager_team_cli.py
python3 -m scripts.benchmark_manager_scan --cli --paired --warmup --rounds 7 --workers 8 32 --label cli > "$out/cli.jsonl"
python3 -m scripts.benchmark_manager_report "$out"/*.jsonl
```

报告脚本里的 `legacy` 和 `team` 是两侧的统计字段，取值对应本文件的对照组与实验组。B05 对照组为关闭观察的候选，B10 对照组为未阻塞的同容量候选。分段计时文件单独读取，不混入吞吐报告。
