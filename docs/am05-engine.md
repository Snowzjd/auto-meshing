# AM-05 统一执行入口

原生入口为 auto-meshing/scripts/am05_cli.py。它调度已有冻结流程，按任务生成私有运行目录、资源监测和逐例证据。am05_engine.py 继续用于离线验证。

## 能力范围

启动环境为 Windows、Python 3.12、SpaceClaim V21 和 Fluent V221。能力标识覆盖 AM-03 的 AM03、AM-04-01 的 BASE/L01/L02/W01/W02/H01/H02、AM-04-02 的 CHT、AM-04-03 的 C00–C03、AM-04-04 的 F03/F02/F01。各案例使用冻结 CAD 或生成配方、专用验收契约和 Hexcore 混合网格路线。AM03 与 BASE 分别登记。

任务模式 am05-task/v1 绑定 ID、阶段、案例、毫米单位、后端产品和版本、网格族、CAD 或生成配方及验收契约的 SHA-256。入口校验任务与已验证能力的一致性。任意 CAD、其他 Fluent 版本、其他网格族及并行任务超出当前能力范围。

## 执行方法

从仓库根目录执行。单任务使用已创建的专用 SSD 目录，目录名以 am05- 开头，位于从正式运行记录解析出的本机 SSD 根目录中。每次尝试由引擎创建新子目录。批次使用尚不存在的专用目录。

~~~powershell
python -B -X utf8 auto-meshing/scripts/am05_cli.py task AM03
python -B -X utf8 auto-meshing/scripts/am05_cli.py run --case AM03 --root $runDirectory
python -B -X utf8 auto-meshing/scripts/am05_cli.py run --task $taskJson --root $runDirectory
python -B -X utf8 auto-meshing/scripts/am05_cli.py batch stability --root $newStabilityDirectory
python -B -X utf8 auto-meshing/scripts/am05_cli.py batch regression --root $newRegressionDirectory
~~~

单独运行 C01–C03、F02、F01 时，通过 --predecessor 指向同一运行根目录中对应前一例的 AM-05 合格封签。批次按案例关系传递该文件。

## 状态与恢复

每次尝试保留 attempt.json、连续编号的状态文件、每阶段调用和 Job 清理回执及 result.json。原生处理依次经历准备、执行、保存、新 Solver 重开和独立检查。部分旧入口在一次调用内完成多步，引擎在读到对应证据后登记观察状态。任何必须检查失败、缺失或未知均不通过工程验收。

F03 的恢复边界为完整原生网格保存后。--pause-after-save 产生检查点。使用同一任务和目录，追加 --resume $checkpointPath 创建新的后继尝试。恢复核对源尝试、保存证据、代码、契约和工件哈希，并在新 Solver 中重开网格，重新执行独立检查。其他案例以及保存前中止的尝试从原生 CAD 重新运行。

批次在首个不合格、拒绝或预算耗尽时停止，保留已执行案例和后续未执行项。稳定性依序运行 BASE、CHT、F03 两轮，预算 90 分钟。最终回归为全部 16 个任务身份，使用独立批次。

## 资源与证据

使用会话级互斥锁和每命令私有 Windows Job。启动至少需要 6 GiB 可用物理内存、6 GiB 系统提交余量及 12 GiB SSD 空间。运行中每 5 秒采样。物理内存或提交余量一次低于 1 GiB，或连续两次低于 2.5 GiB 时中止。磁盘低于 4 GiB 时中止。单条命令最多 1,800 秒，同时受所在试验预算约束。

根进程在创建时原子加入 Job。监测结束要求根进程退出且 Job 成员归零。已审查的 Python 子脚本通过受监督启动器运行，旧的外部 PID 清理调用会被拒绝。外部系统和许可证服务不纳入清理。

只有 result.json 的 phase 为 accepted，且网格、Solver 和独立检查的文件身份均匹配，才计为合格。历史工件可通过 am05_baseline.py --receipt <新文件> 只读核对。
