# FEBio Volumetric Mesh Generation

This repository contains research utilities for building, converting and remeshing labelled breast finite-element meshes for FEBio.

The tools cover three related stages:

```text
registered STL surfaces
        |
        v
labelled tetrahedral .msh/.vtu
        |
        |  missing BREASTV1 packaging step
        v
custom .bvm volume
        |
        v
FEBio 4 .feb mesh
        |
        v
optional uniform FEBio remesh
```

For new OBJ segmentations, `obj_to_feb/obj_to_feb.py` provides a separate direct route from registered surfaces to a labelled `.msh` and provisional `.feb`, without the legacy BVM intermediate.

These are research preprocessing utilities. Their output is not clinically validated and must not be used for diagnosis, treatment planning, surgical navigation, or patient-specific prediction without appropriate verification and validation.

## Repository structure

```text
FEBio_Volumetric_Mesh_Gen/
|-- surface_repair/
|   |-- build_labeled_fallback.py
|   `-- README.md
|-- bvm_to_feb/
|   |-- convert_bvm_to_feb.py
|   `-- README.md
|-- remesh/
|   |-- uniform_remesh_febio.py
|   `-- README.md
|-- obj_to_feb/
|   |-- obj_to_feb.py
|   `-- README.md
`-- README.md
```

## Tools

### Surface repair and labelled tetrahedralization

[`surface_repair/build_labeled_fallback.py`](surface_repair/build_labeled_fallback.py) reads registered binary STL surfaces for the breast exterior, fibroglandular tissue and tumour. It voxel-repairs the exterior, generates a TetGen volume mesh, labels tetrahedra by centroid containment and writes Gmsh/VTK outputs.

See [`surface_repair/README.md`](surface_repair/README.md) for its dataset assumptions, hard-coded paths, dependencies, outputs and validation requirements.

### BVM to FEBio conversion

[`bvm_to_feb/convert_bvm_to_feb.py`](bvm_to_feb/convert_bvm_to_feb.py) reads the project-specific `BREASTV1` binary format and writes a FEBio 4 XML file with three tetrahedral material domains.

See [`bvm_to_feb/README.md`](bvm_to_feb/README.md) for the binary layout, command-line usage and generated FEBio structure.

### Uniform FEBio remeshing

[`remesh/uniform_remesh_febio.py`](remesh/uniform_remesh_febio.py) remeshes an existing compatible FEBio model using Gmsh, transfers tissue labels, reconstructs chest-wall and anchor sets, rebuilds a skin shell and generates mesh-quality metrics.

See [`remesh/README.md`](remesh/README.md) for usage and requirements.

### Direct OBJ to FEBio test model

[`obj_to_feb/obj_to_feb.py`](obj_to_feb/obj_to_feb.py) cleans registered fat, parenchyma and ROI OBJ surfaces, tetrahedralizes the largest closed fat exterior, transfers internal labels by centroid containment and writes both a labelled mesh and a provisional FEBio test model.

See [`obj_to_feb/README.md`](obj_to_feb/README.md) for assumptions, commands, generated mechanics and mandatory validation.

## Current end-to-end status

The repository does not yet provide a directly executable end-to-end STL-to-FEBio command:

- the surface-repair utility produces `.msh` and `.vtu`;
- the FEBio converter requires a `BREASTV1 .bvm` file;
- the `.msh`-to-`.bvm` packaging script used by the original prototype is not included;
- the generated `.feb` contains placeholder materials and no loads or boundary conditions.

Consequently, a complete workflow currently requires:

1. generating the labelled tetrahedral mesh;
2. packaging it into the exact `BREASTV1` binary layout using an external or restored packager;
3. converting the BVM to FEBio XML;
4. defining unit-consistent materials, attachments, loads, solver settings and outputs;
5. validating and running the model in FEBio;
6. optionally using the remesher on a compatible completed FEBio model.

## Environment setup

Create a project-local Python environment:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install numpy scipy tetgen trimesh meshio pyvista gmsh
```

`convert_bvm_to_feb.py` itself uses only the Python standard library. Individual tools may require only a subset of the packages above.

## Data and unit conventions

- STL and OBJ geometry formats do not intrinsically define physical units.
- FEBio does not correct inconsistent units automatically.
- Record the assumed length, force, time, stress and density units for every model.
- Keep source surfaces registered in one coordinate system.
- Treat label transfer near tissue interfaces as an approximation requiring visual and quantitative validation.

## Recommended validation

Before interpreting a simulation:

- audit input surfaces for holes, self-intersections, non-manifold edges and disconnected components;
- compare source and generated region volumes;
- inspect minimum and percentile-based tetrahedral quality;
- confirm positive element orientation and the absence of degenerate elements;
- inspect every tissue domain, attachment set and load direction in FEBio Studio;
- verify normal solver termination and review element-volume behaviour;
- perform mesh-convergence and material-parameter sensitivity studies;
- compare predicted deformation with independent imaging or experimental measurements.

## Reproducibility improvements

The most useful next improvements would be:

- replace hard-coded surface-repair paths with command-line arguments;
- restore or implement the `.msh`-to-`BREASTV1 .bvm` packager;
- add automated surface and tetrahedral quality checks;
- add small synthetic test fixtures for all three stages;
- record package versions, command-line arguments and input hashes in a run manifest.

