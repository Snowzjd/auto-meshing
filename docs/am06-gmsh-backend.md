# AM-06 独立网格后端（Gmsh 4.15.2）工程验收报告

日期：2026-12-01 · 后端：`gmsh 4.15.2`（原生 `MSH 4.1`，一阶 `hex8` 全六面体）

## 1. 验收结论与能力边界

AM-06 在**完全不依赖 Ansys Fluent / SpaceClaim** 的独立环境中完成了 Gmsh 4.15.2 原生生成、原生保存、独立子进程新会话重开及逐面三层/质量/共形接口验收。

- **已验证通过（6/6 声明支持案例）**：`BASE`、`C00`、`C01`、`CHT`、`F03`、`F02`，总耗时 **8.22 秒**。
- **网格族**：全部为 **一阶全六面体（`all_hex` / `hex8`）**，明确区分于 Fluent V221 的 Hexcore 混合网格路线。
- **严格三层边界层（0.100 / 0.120 / 0.144 mm，增长率 1.2，总厚 0.364 mm，容差 5%）**：累计 **16,152 张目标壁面**全部通过逐面墙到顶层拓扑与法向厚度核验，**违约 0、未知 0**。
- **后端原生质量指标（不换算、不伪造 Fluent OQ）**：全部案例 `minSJ ≥ 0.716470`、`minSICN ≥ 0.202502`（验收门槛均为 `≥ 0.20`），全单元独立有向体积为正且 8 角点雅可比行列式为正。
- **诚实能力边界**：
  - `F01`（±45° 对称单分叉）显式登记为 **`unsupported`**（超出当前纯结构化 `transfinite hex8` 路线范围，需另行验证非结构边界层拉伸与交汇区质量）。
  - OpenFOAM `snappyHexMesh` 候选路线因本机 Windows 环境未安装 OpenFOAM，登记为 `not_installed_on_host_windows_candidate_deferred`，不宣称已验证。

## 2. 逐例实测结果矩阵

脱敏公开证据见 [am06-gmsh-4.15.2-2026-12-01.json](evidence/am06-gmsh-4.15.2-2026-12-01.json)。

| 案例 | 几何类型 | 网格族与单元数 | 目标壁面数（违约） | 最大三层相对误差 | 原生 `minSJ` | 原生 `minSICN` | 共形接口 | 状态 |
| :--- | :--- | :--- | ---: | :--- | ---: | ---: | :--- | :--- |
| **BASE** | 40×10×10 mm 矩形直流道 | `hex8`: 19,360 | 3,520 (0) | 0.000% | 1.000000 | 0.209519 | N/A | `accepted` |
| **C00** | L=40 mm, R=5 mm 直圆管 | `hex8`: 15,200 | 1,600 (0) | 0.308% | 0.721773 | 0.231560 | N/A | `accepted` |
| **C01** | Rc=20 mm, R=5 mm 90° 弯管 | `hex8`: 12,160 | 1,280 (0) | 0.338% | 0.716470 | 0.202502 | N/A | `accepted` |
| **CHT** | 40×10×10 流体 + 40×2×10 固体 | 流体 `hex8`: 19,360<br>固体 `hex8`: 3,520 | 3,520 (0)<br>含接口流体侧 | 0.000% | 1.000000 | 0.209519 | 880/880 完全配对、法向相反 | `accepted` |
| **F03** | 10×10→5×10→10×10 缩扩流道 | `hex8`: 16,192 | 3,496 (0) | 0.000% | 0.931836 | 0.208473 | N/A | `accepted` |
| **F02** | 10×10 90° 尖角弯折（两 20 mm 段） | `hex8`: 12,312 | 2,736 (0) | 0.000% | 1.000000 | 0.209519 | N/A | `accepted` |
| **F01** | ±45° 对称单分叉 | — | — | — | — | — | — | `unsupported` |

## 3. 独立复现命令

```powershell
python -m venv .venv-gmsh
.venv-gmsh/Scripts/python -m pip install -r requirements-gmsh.txt
.venv-gmsh/Scripts/python -B -X utf8 auto-meshing/scripts/am06_runner.py --out-root runs/my-am06-gmsh --python .venv-gmsh/Scripts/python
```

说明：
- 生产器 [am06_gmsh_producer.py](../auto-meshing/scripts/am06_gmsh_producer.py) 与检查器 [am06_gmsh_inspector.py](../auto-meshing/scripts/am06_gmsh_inspector.py) 由 [am06_runner.py](../auto-meshing/scripts/am06_runner.py) 在**两个独立 OS 子进程**中运行，保证真正的保存后新会话重开与代码身份隔离（`reader_code_sha256 != producer_code_sha256`）。
- 历史失败试跑（`live-matrix-01` 中 `C01` 因未过滤内部径向面导致 64 个非外壁面被误选并被检查器准确拒绝）已保留于 `runs/am06-gmsh-20261201/live-matrix-01/`。
