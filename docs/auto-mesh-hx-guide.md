# 通用换热器自动网格 · Heat-exchanger meshing

在仓库根目录执行以下命令。诊断和网格生成需要 Gmsh 4.15.2，从 STEP 导出 OpenFOAM 算例同样需要 Gmsh，其余离线命令可在普通 Python 环境下运行。网格、交接包和适配脚本使用新目录。

Run the commands from the repository root. Diagnosis and meshing require Gmsh 4.15.2. OpenFOAM export from STEP also needs Gmsh. Other offline commands run with standard Python. Choose fresh directories for meshes, handoff packages and adapter scripts.

| 命令 / Command | 中文 | English |
| --- | --- | --- |
| `catalog` | 查看预设、后端版本、单元族与验证范围。 | List presets, backend versions, cell families and verification scope. |
| `diagnose` | 读取磁盘 STEP，测量几何并推荐路线。可附加相变边界层请求。 | Read a STEP file, measure geometry and recommend a route. A phase-change boundary-layer request is optional. |
| `plan` | 校验 v1 网格任务或 `am08-cad-job/v1` CAD 任务。 | Validate a v1 meshing job or an `am08-cad-job/v1` CAD job. |
| `mesh` | 生成公开预设并在独立进程重开验收。可选 Fluent ASCII 守恒导出。 | Generate a public preset and verify it in a fresh process. Optionally audit a Fluent ASCII export. |
| `gci` | 用已绑定网格身份的三个指标集计算 GCI，可导出 Markdown、CSV 与 LaTeX。 | Calculate GCI from three mesh-bound metric sets. Optionally export Markdown, CSV and LaTeX. |
| `package-handoff` | 打包验收网格、证据摘要、校验和及 Fluent 自检 journal。 | Package an accepted mesh with an evidence summary, checksums and a Fluent check journal. |
| `export-openfoam` | 生成便携的 snappyHexMesh 算例与校验清单。 | Export a portable snappyHexMesh case and checksum list. |
| `fluent-adapter` | 生成与发行版本匹配的 journal 或 PyFluent 脚本。 | Generate a release-specific journal or PyFluent script. |
| `compare` | 读取公开证据并导出原生质量对比表。 | Compare native quality from public evidence and export tables. |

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

## 后端导出与对比 / Backend export and comparison

```sh
python auto-meshing/scripts/auto_mesh_hx.py export-openfoam --preset BASE --out-dir runs/foam-base --layers 3 --first-layer-m 0.0001
python auto-meshing/scripts/auto_mesh_hx.py fluent-adapter --version V221 --interface tui_journal --mesh-family hexcore --input-mesh mesh.msh --out-dir runs/v221-adapter
python auto-meshing/scripts/auto_mesh_hx.py compare --evidence docs/evidence/am06-gmsh-4.15.2-2026-12-01.json docs/evidence/am12-01-cht-bridge-mc-cht-2026-12-11.json --out-dir runs/hx-comparison
```

- **OpenFOAM**。可用 `--stl` 或 `--step` 提供 SI 封闭流体几何。离线导出的算例可传到带 OpenFOAM 的 Linux 主机，在算例目录执行 `sha256sum -c SHA256SUMS`，随后运行 `sh Allrun.sh`。添加 `--execute` 可在当前主机执行。运行时缺失会返回 `unavailable_on_host`，已导出的算例仍可转移。生成网格采用 `snappy_hex_dominant` 语义。 / Supply closed SI fluid geometry with `--stl` or `--step`. On a Linux host with OpenFOAM, verify the exported case with `sha256sum -c SHA256SUMS` and run `sh Allrun.sh` from the case directory. Use `--execute` to run on the current host. An unavailable runtime returns `unavailable_on_host` and leaves the portable case on disk. The mesh family is `snappy_hex_dominant`.
- **Fluent**。脚本中的输入文件相对于运行目录解析。可选 `watertight_workflow` 或 `pyfluent_grpc` 生成工作流脚本。仅 V221 公开算例有原生证据，V222 及以后与 PyFluent gRPC 均为 `unverified_adapter_candidate`。V221 的 `.msh.h5` 写出使用 Meshing 会话。 / Input references resolve relative to the working directory. Select `watertight_workflow` or `pyfluent_grpc` for workflow scripts. Native evidence covers the public V221 cases. Fluent V222 and later and PyFluent gRPC are `unverified_adapter_candidate`. V221 mesh-only `.msh.h5` export uses a Meshing session.
- **证据对比 / Evidence comparison**。输出 JSON、Markdown 和 LaTeX `booktabs`，保留各后端原生指标与验收状态，未测指标为空。 / Export JSON, Markdown and LaTeX `booktabs` with each backend's native metrics and acceptance status. Unmeasured metrics are left blank.

## 能力边界 / Verification scope

- STEP 分诊依据曲率与几何采样推荐路线。任意外部 STEP 的可扫掠性、网格质量和边界层须在实际生成后验收。 / STEP triage recommends a route from sampled geometry and curvature. Confirm sweepability, quality and layers on the generated mesh.
- Fluent ASCII 导出核对节点、单元、面、接口、周期和体积守恒。Fluent Solver 独立重开证据适用于目录所列的已实测案例。Gmsh 的 `minSJ`、`minSICN` 保持原生含义。 / Fluent ASCII export audits node, cell, face, interface, periodic and volume conservation. Independent Fluent Solver reopen evidence applies to the tested cases in the catalog. Gmsh `minSJ` and `minSICN` retain their native meanings.
- 交接包接受 Fluent `.msh` 和 `.msh.h5`。省略验收报告时，交接包仍核验文件身份，质量与边界层证据保持未提供。GCI 合成指标仅用于流程验证。 / The handoff accepts Fluent `.msh` and `.msh.h5`. Without an inspection report, package verification covers file identity and leaves quality and layer evidence unspecified. Synthetic GCI metrics verify the workflow.
