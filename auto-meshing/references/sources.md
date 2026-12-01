# Public source entry points

Review date: 2026-10-31. These are primary-source pointers, not copied vendor manuals.

Repository-level source inspection with pinned commits, licenses, adopted patterns and rejected
assumptions is recorded in `docs/github-research.md`. The native V221 benchmark implementation
was independently authored and tested; no third-party project was installed as a runtime dependency.

- [PyFluent meshing workflows](https://fluent.docs.pyansys.com/version/stable/user_guide/meshing/new_meshing_workflows.html): current workflow interface documentation. The page was reachable during setup; check exact release compatibility before using examples with an older Fluent product.
- [PyFluent source](https://github.com/ansys/pyfluent): candidate programmatic controller; pin a supported release and establish a live test before activation.
- [Ansys product documentation](https://ansyshelp.ansys.com/): consult the installed product release's Meshing chapters for Hexcore/Poly-Hexcore options and limits. Specific release pages still need to be catalogued during phase 1.
- [Gmsh official site](https://gmsh.info/): candidate independent backend to investigate, not an implemented or all-hex-qualified route.
- [OpenFOAM official documentation](https://doc.cfd.direct/): candidate independent hex-dominant workflow to investigate; version, distribution, capabilities and licensing remain separate evaluation items.

The local historical workflow demonstrated polyhedral meshing on private geometry. It is background
experience only: private outputs are not public regression assets, and they do not certify new cell families.
