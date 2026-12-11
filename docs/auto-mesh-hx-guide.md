# 通用换热器自动网格 · Heat-exchanger meshing

在仓库根目录执行以下命令。诊断和网格生成需要 Gmsh 4.15.2，其余命令可在普通 Python 环境下运行。网格和交接包各使用一个尚不存在的输出目录。

Run the commands from the repository root. Diagnosis and meshing require Gmsh 4.15.2. The other commands run with standard Python. Choose fresh directories for the mesh and handoff package.

| 命令 / Command | 中文 | English |
| --- | --- | --- |
| `catalog` | 查看预设、后端版本、单元族与验证范围。 | List presets, backend versions, cell families and verification scope. |
| `diagnose` | 读取磁盘 STEP，测量几何并推荐路线。可附加相变边界层请求。 | Read a STEP file, measure geometry and recommend a route. A phase-change boundary-layer request is optional. |
| `plan` | 校验 v1 网格任务或 `am08-cad-job/v1` CAD 任务。 | Validate a v1 meshing job or an `am08-cad-job/v1` CAD job. |
| `mesh` | 生成公开预设并在独立进程重开验收。可选 Fluent ASCII 守恒导出。 | Generate a public preset and verify it in a fresh process. Optionally audit a Fluent ASCII export. |
| `gci` | 用已绑定网格身份的三个指标集计算 GCI，可导出 Markdown、CSV 与 LaTeX。 | Calculate GCI from three mesh-bound metric sets. Optionally export Markdown, CSV and LaTeX. |
| `package-handoff` | 打包验收网格、证据摘要、校验和及 Fluent 自检 journal。 | Package an accepted mesh with an evidence summary, checksums and a Fluent check journal. |

```sh
python auto-meshing/scripts/auto_mesh_hx.py catalog --format text
python auto-meshing/scripts/auto_mesh_hx.py diagnose --step model.step --bl-request phase-bl.json --out runs/triage.json
python auto-meshing/scripts/auto_mesh_hx.py plan examples/job.json --out runs/job-plan.json
python auto-meshing/scripts/auto_mesh_hx.py mesh --preset ZIGZAG-PCHE --out-root runs/hx-demo --bridge-fluent
python auto-meshing/scripts/auto_mesh_hx.py gci gci-request.json --out runs/gci.json --md runs/gci.md --csv runs/gci.csv --tex runs/gci.tex
python auto-meshing/scripts/auto_mesh_hx.py package-handoff --mesh runs/hx-demo/ZIGZAG-PCHE/fluent-bridge.msh --inspection runs/hx-demo/mesh-result.json --out-dir runs/hx-handoff --case-name ZIGZAG-PCHE
```

`model.step`、`phase-bl.json` 和 `gci-request.json` 由用户提供。只查看几何时可省略 `--bl-request`。如果 Gmsh 安装在另一 Python 环境中，给 `mesh` 传入 `--python`。通过目录命令可查看已实测配置。

Supply your own `model.step`, `phase-bl.json` and `gci-request.json`. Omit `--bl-request` for geometry-only diagnosis. Pass `--python` to `mesh` if Gmsh is installed in another Python environment. Run the catalog to see the tested configurations.

进入交接包目录后，使用下列命令验证文件。校验清单覆盖网格、清单和 journal。journal 可在 Fluent 中独立读取网格并执行检查。

Verify the package from inside its directory. The checksum list covers the mesh, manifest and journal. Use the journal in Fluent to independently read and check the mesh.

```sh
cd runs/hx-handoff
sha256sum -c SHA256SUMS
```

## 能力边界 / Verification scope

- STEP 分诊依据曲率与几何采样推荐路线。任意外部 STEP 的可扫掠性、网格质量和边界层须在实际生成后验收。 / STEP triage recommends a route from sampled geometry and curvature. Confirm sweepability, quality and layers on the generated mesh.
- Fluent ASCII 导出核对节点、单元、面、接口、周期和体积守恒。Fluent Solver 独立重开证据适用于目录所列的已实测案例。Gmsh 的 `minSJ`、`minSICN` 保持原生含义。 / Fluent ASCII export audits node, cell, face, interface, periodic and volume conservation. Independent Fluent Solver reopen evidence applies to the tested cases in the catalog. Gmsh `minSJ` and `minSICN` retain their native meanings.
- 交接包接受 Fluent `.msh` 和 `.msh.h5`。省略验收报告时，交接包仍核验文件身份，质量与边界层证据保持未提供。GCI 合成指标仅用于流程验证。 / The handoff accepts Fluent `.msh` and `.msh.h5`. Without an inspection report, package verification covers file identity and leaves quality and layer evidence unspecified. Synthetic GCI metrics verify the workflow.
