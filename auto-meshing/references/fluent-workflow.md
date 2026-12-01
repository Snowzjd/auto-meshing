# Fluent backend

## Compatibility before execution

Record product build, meshing mode, workflow type, controller/library version and parallelism.
Treat modern PyFluent workflow conveniences and older Fluent releases as separate compatibility targets.
Historical local V221 execution used GUI-driven workflows and journals; that does not establish
compatibility with current PyFluent or prove a new portable backend.

Prefer supported programmatic workflows when available and live-tested. A version-matched
journal/TUI adapter is an alternative. A GUI adapter must observe the current application state
and protect against wrong-window input. Do not infer execution support from installed packages.

## Initial execution sequence

Start with the supported Watertight Geometry route for suitable connected, closed CAD.
Use a different preparation workflow only when the geometry warrants it and the version supports it.

1. Load the approved workflow/template and bind the input geometry and unit contract.
2. Update local sizing and generate the surface mesh.
3. Apply the template's periodic-boundary task when required; describe geometry and update boundaries.
4. Create/update regions and check fluid/solid identity against the contract.
5. Update the existing boundary-layer configuration, including scope and layer parameters.
6. Select the explicitly requested supported volume family and generate volume cells.
7. Save the mesh and required workflow resources to a distinct output path.
8. Reopen and perform the requested acceptance checks before advancing a fully validated batch.

Task availability and ordering can vary by workflow/version. Resolve actual tasks from the
live workflow; this sequence is not a fixed API schema. Geometry import can invalidate downstream
tasks. Do not change mesh-family selection midway and call it “unchanged template settings.”

## Failure and recovery

- Memory exhaustion: inspect the actual error and system resources; stop only task-owned processes
  or specifically authorized unrelated cleanup. Do not indiscriminately kill Python/Node services.
- Save dialogs: ensure focus, absolute destination and completed write; unexpected overwrite prompts
  require resolving the output identity before continuing.
- Runtime reading: meshing and solver modes can use different commands. An invalid read command
  is an adapter failure, not proof that the artifact itself is corrupt. Preserve the failed attempt,
  correct the invocation, rerun in a fresh session and do not advance the batch while validation is unresolved.
- A workflow green check is task-state evidence, not final quality or interface connectivity evidence.

Do not redistribute private session automation as a general adapter without removing local paths,
process IDs and screen-coordinate assumptions and demonstrating it on a public test case.
