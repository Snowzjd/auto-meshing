# 原生 CAD 严格三层联合实测（2026-11-25）

**历史试验状态（2026-11-25）：未通过联合验收。** 后续新生成路线已独立完成 [AM-03 验收](am03-qualified-native-cad.md)，本页原参数路线仍为失败。 新增入口已经实际完成公开原生 CAD 构建、独立重开、Watertight 导入、表面前置检查、Hexcore 生成、保存和新求解器重开。原生网格的最低正交质量和严格层高均未满足冻结条件；保留失败，不进入批处理或扩大能力声明。

## 冻结案例

一个 40 × 10 × 10 mm 单流体直流道；六个边界为 `inlet`、`outlet`、`wall_ymin`、`wall_ymax`、`wall_zmin`、`wall_zmax`。表面及核心目标尺寸 0.5 mm。三层首高 0.1 mm，增长率 1.2，总厚 0.364 mm，逐原始壁面节点各层高度、增长率和总厚相对容差均为 5%。要求少于 1,000,000 个单元、最低正交质量 ≥ 0.1、最小体积为正、总体积 4e-6 m³（相对容差 1e-6）。

本轮使用真实新建 `.scdoc` 直接进入 Fluent 2022 R1 Watertight Geometry，`VolumeFill=hexcore`、uniform 首层控制及正交层诊断参数 3。没有调用旧表面生成器或坐标修复器。Hexcore 仍是混合网格。

## 已执行结果

正式失败运行：`runs/native-cad-layers-api-20261125/trial-02/`。

| 检查 | 结果 |
|---|---|
| CAD 原生保存与独立重开 | 通过；一个 fluid 实体、六个准确命名面、几何与体积契约一致 |
| CAD 派生表面 | 通过；同一 Fluent 会话原生保存，宿主检查通过后才运行边界层与体网格 |
| 原生任务与保存 | 任务状态 Up-to-date；保存后在原生会话记录 CAD／表面／网格哈希链 |
| 新求解器重开 | 通过；同一网格哈希，原生 mesh/check 完成 |
| 单元／面／存储节点 | 186,168 / 442,185 / 79,051 |
| 被面使用／未使用存储节点 | 78,575 / 476 |
| 实际单元组成 | 111,016 四面体；19,677 六面体；45,420 楔形；10,055 多面体 |
| 最低正交质量 | **0.0401797，失败**（门槛 0.1） |
| 最大长宽比 | 58.3411 |
| 最小／总体积 | 2.480595e-13 / 4e-6 m³ |
| 命名／结构／连通 | 六个准确边界名称与类型；完整边界覆盖；一个流体单元连接分量 |
| 原始壁面节点 | 全部按墙名与原坐标唯一匹配到最终网格 |
| 严格层高 | **失败**；2,527 个壁面三角面违约，54 个面路径未知 |
| 原生体网格 skewness | 未测；不以正交质量替代 |

网格 `trial-02/mesh.msh.h5`：5,103,962 字节，SHA-256：
`8ef1ce3a10f242dbfacef5365569c7c9b4c9ca82fbc0328d3dd8e80d1e13b84b`。

原生最低质量单元报告位置为 `(0.0297312, 0.000382238, 0.00959254) m`。位置和质量是原生日志证据，不足以单独确定层高违约的根因。

| 壁面 | 满足 | 违约 | 未知 |
|---|---:|---:|---:|
| wall_ymin | 3150 | 628 | 14 |
| wall_ymax | 3136 | 629 | 11 |
| wall_zmin | 3139 | 643 | 12 |
| wall_zmax | 3134 | 627 | 17 |

正式 runner 在 `quality_and_volume` 首次失败后停止。随后只读检查同一哈希网格，结果单独放在 `trial-02-diagnostics/`，没有改写正式失败状态，也没有修改网格。全墙路径一致性检查同样失败。

原生层控制父任务的 `TaskList` 实测为内部 ID `TaskObject12`，`InactiveTaskList` 为 null。当前归因检查器对内部 ID 到层控制名的映射仍保守标为 pending；这与已测得的质量、层高失败分开记录，不能靠修复状态解析消除真实网格违约。

## 首次运行与格式适配

`trial-01/` 在生成体网格之前停止：检查器错误要求零单元表面也含体网格的求解器缩放字段。

实测 V221 CAD 表面明确存储 `units=mm`，没有求解器缩放字段；还含六个 `origin-*`、type 40 的 CAD 参考面区，以及六个实际边界。读取器现在分别核验参考面与真实边界的平面、面积、覆盖和类型，只用实际边界建立封闭边缘与壁面节点全集，记录未使用存储节点。仅这个明确的零单元 CAD 表面签名允许缺少求解器缩放字段；体网格仍必须具有明确的 0.001 缩放证据。第一次失败文件字节不变，离线重读通过后才启动全新的 trial-02。

## 代码与复现

- `auto-meshing/scripts/generate_single_duct_scdoc.py`：独立单流体 CAD 构建／重开脚本。
- `auto-meshing/scripts/run_v221_native_layer_benchmark.py`：同会话表面检查、原生保存身份链、独立重开、结构与严格层高验收，失败非零退出并写 result.json。
- `tests/test_native_layer_benchmark.py`：表面签名、单位、节点、路径、日志及拒绝路径回归。

在安装 `requirements-dev.txt` 的 Python 环境中运行，使用实际本机 V221 安装路径：

```powershell
python auto-meshing/scripts/run_v221_native_layer_benchmark.py `
  --spaceclaim '<SpaceClaim.exe>' --fluent '<fluent.exe>' `
  --run-dir 'runs/<new-directory>' --diagnostic-orthogonal-layers 3
```

输出目录必须不存在。每个原生阶段默认超时 900 秒。检查器在受支持的本机 Windows 环境执行；超时清理限于当前启动器创建的进程树。源码、输入、输出身份均留存核对。本次原生进程已退出。

最终 `python -m pytest tests -q`：**134 tests passed、34 subtests passed**；官方技能包校验通过。测试通过证明检查器的受测行为，不改变本次网格联合验收失败的结论。

## API 协作与证据

方案调用使用现有 `advise_mesh.py`；脚本生成及修正使用 Sol High API，关键代码审查使用 Astra High API。五次成功调用合计 161,059 tokens；最后一次针对实测失败的诊断调用发生 APIConnectionError，已记录失败，无诊断建议返回。已计数成功调用不等于账户结算金额：除初次方案外，其余调用含未定价缓存写入或未知模型费率，因此没有完整总费用估算。

公开代码及事实摘要用于 API；CAD、网格和原生日志保留本地。审计为 `runs/openai-usage.jsonl`，本批上下文／回复保存在 `runs/native-cad-layers-api-20261125/`。最终测试和技能校验见该目录的 `tests-final.txt`、`skill-validation.txt`。

[脱敏证据索引](evidence/native-cad-strict-layers-2026-11-25.json)记录各工件哈希、指标与失败状态。原始证据还包括 `surface-inspection.json`、`final-preflight.json`、`native-seal.json`、`reopen-metrics.json`、`topology.json` 及诊断层路径。所有运行文件保持 ignored；未配置 Git remote，未发布 GitHub。

下一步是定位原生层顶过渡区低质量与层压缩问题，并补齐内部任务 ID 的归因映射；任何后续候选仍须满足相同门槛，重新完成保存、独立重开和严格路径验证。
