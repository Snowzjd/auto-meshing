# Fluent Meshing 自动化：GitHub 源码调研

调研日期：2026-10-31。下列代码均通过 GitHub 连接器读取指定提交；此文是源码分析，不是本机运行或兼容性证明。实际目标为本地 Fluent 2022 R1（V221），现代 PyFluent、示例字段和调用方式是否适配本机均 **未验证**。

## 固定来源及许可

| 来源 | 固定提交 | 许可与定位 |
| --- | --- | --- |
| [Ansys PyFluent](https://github.com/ansys/pyfluent/tree/ee3529f845f290573d63758e9f78778f1b8b00d9) | `ee3529f845f290573d63758e9f78778f1b8b00d9` | [MIT](https://github.com/ansys/pyfluent/blob/ee3529f845f290573d63758e9f78778f1b8b00d9/LICENSE)；官方示例。复制或分发实质代码时须保留版权及许可声明。 |
| [fluent-automation-tool](https://github.com/ngoducphi12761/fluent-automation-tool/tree/35e56cc8e766e1f7ac42cbda0d3906a938ba8ea9) | `35e56cc8e766e1f7ac42cbda0d3906a938ba8ea9` | [MIT](https://github.com/ngoducphi12761/fluent-automation-tool/blob/35e56cc8e766e1f7ac42cbda0d3906a938ba8ea9/LICENSE)；社区样例，须独立验证。 |
| [meshing-skript-fluent](https://github.com/Joannis96/meshing-skript-fluent/tree/4a2d803eb1634c56adfa2c5c22dba7bdaec7950f) | `4a2d803eb1634c56adfa2c5c22dba7bdaec7950f` | 仓库根目录无许可证文件，GitHub 元数据 `license: null`；仅阅读和链接，不复制其代码或几何。 |

## 可借鉴的源码模式

### 官方共轭换热示例

[conjugate_heat_transfer.py](https://github.com/ansys/pyfluent/blob/ee3529f845f290573d63758e9f78778f1b8b00d9/examples/00-fluent/conjugate_heat_transfer.py#L95-L139) 使用 `launch_fluent(mode="meshing", precision="double", processor_count=4)`，随后以 `workflow.InitializeWorkflow(WorkflowType="Watertight Geometry")` 初始化，给 `TaskObject["Import Geometry"].Arguments` 设置 `FileName` 并 `Execute()`；之后运行局部尺寸、设置 `CFDSurfaceMeshControls` 并生成表面网格。`Describe Geometry` 根据流固域设置 `SetupType`、`CappingRequired`、`InvokeShareTopology`、`NonConformal`；示例中值服务于特定几何，不能作为所有共轭问题的默认值。

接下来示例根据实际命名标签设置边界、创建和更新区域，在选定流体区域和壁面上插入并执行边界层子任务，再生成和改善体网格。源代码展示的旧式工作流对象访问形式如下，供在独立测试环境里逐项核对，**不应直接视为 V221 可运行脚本**：

```python
wf = meshing_session.workflow
wf.InitializeWorkflow(WorkflowType="Watertight Geometry")
wf.TaskObject["Import Geometry"].Arguments = {"FileName": geometry_path}
wf.TaskObject["Import Geometry"].Execute()
wf.TaskObject["Generate the Surface Mesh"].Execute()
# 几何描述、边界、区域与边界层需按目标模型正确设置和执行。
wf.TaskObject["Generate the Volume Mesh"].Execute()
```

该示例还[插入自定义 journal 创建特定平移周期、建立边界层子任务、改善并写出网格](https://github.com/ansys/pyfluent/blob/ee3529f845f290573d63758e9f78778f1b8b00d9/examples/00-fluent/conjugate_heat_transfer.py#L350-L469)，然后切换求解器、创建示例所需的非共形接口并执行 `settings.mesh.check()`。周期向量、区域与边界名称、非共形接口操作均为该实例专用；有共享拓扑的模型不能机械套用。写出文件和任务返回本身不证明网格连通性或质量合格。

### 官方求解器检查示例

[mixing_elbow_settings_api.py](https://github.com/ansys/pyfluent/blob/ee3529f845f290573d63758e9f78778f1b8b00d9/examples/00-fluent/mixing_elbow_settings_api.py#L61-L95) 直接启动 solver，调用 `settings.file.read_case(file_name=...)` 然后 `settings.mesh.check()`，提示检查负体积及 transcript 中的错误。它导入已有网格，**并不生成网格**；该现代 settings API 不代表与 V221 兼容。

### 社区项目

[fluent_automation.py](https://github.com/ngoducphi12761/fluent-automation-tool/blob/35e56cc8e766e1f7ac42cbda0d3906a938ba8ea9/fluent_automation.py#L5-L60) 将会话、导入、工作流和求解阶段封装为类，先设置全局长度单位，再按任务顺序执行。这种分层可借鉴，但它将 `SetupType` 固定为仅流体、只设置边界层参数并未显式执行对应边界层子任务；不能据此声称成功生成了预期棱柱层。原例还启动 GUI 和求解设置，应按本项目需要独立设计。

[Joannis96 笔记本](https://github.com/Joannis96/meshing-skript-fluent/blob/4a2d803eb1634c56adfa2c5c22dba7bdaec7950f/meshing_skript_2-personen-buero.ipynb) 展示 CAD/网格导入、单位、按名称设置边界、区域、边界层和体网格控制等字段的探索；它不是完整可复现案例：边界更新和体网格 `Execute()` 被注释，某体网格单元存有 `SyntaxError` 输出，边界字典重复键会覆盖前面的值。不得复制其代码，也不将笔记本输出当作网格验收。

## 对本项目的验证门槛

1. 先识别实际 Fluent/Python/PyFluent 版本及可用入口；仅对安装环境实测通过的命令启用自动化，API 不可用时记录阻塞，不将新版示例宣称为 V221 支持。
2. 明确几何路径、单位、流固区、命名边界、拓扑和周期契约；逐步记录任务参数、实际状态、错误和 transcript。无可靠几何特征与命名依据时不要猜测。
3. 在独立会话重新读取产物并做 `mesh/check`、单元质量及区/边界/周期映射和共享接口连通性检查。V221 的文件读取命令应以本机实测为准；生成日志或输出文件存在不等于验收通过。
4. 网格检查结果与求解器收敛、守恒、网格无关性及科学结论分别报告。源码调研没有启动 Fluent、安装依赖或验证任何本机网格。
