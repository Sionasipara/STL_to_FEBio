# Surface Repair and Labelled Volume Meshing

`build_labeled_fallback.py` converts three registered binary STL surfaces into one labelled linear-tetrahedral volume mesh for downstream finite-element processing.

This utility was written for a specific breast-model dataset. It is not a general-purpose anatomical mesher, and its paths, surface names, voxel sizes, and material labels are currently fixed in the source code.

## Inputs

The script expects these binary STL files in the directory assigned to `src` inside `main()`:

- `breast_surface.stl` — closed exterior breast surface;
- `fibroglandular.stl` — fibroglandular region surface;
- `tumour.stl` — tumour region surface.

All three surfaces must share the same coordinate system and units. STL does not store units, so confirm the export convention before interpreting volumes or using the mesh in FEBio.

The current source and output directories are hard-coded:

```python
src = Path(r"C:\Users\siona\Downloads\Meshes\Meshes")
out = Path(r"C:\Users\siona\Documents\Codex\2026-08-17\can\outputs")
```

Edit these values before running the script on another machine or dataset. The script does not currently accept command-line paths.

## Method

The pipeline performs the following operations:

1. Reads the three binary STL files and deduplicates identical vertex coordinates.
2. Repairs the exterior breast surface using a filled `2 mm` voxel representation and marching cubes. This fallback was introduced because the original dataset contained five self-intersecting exterior triangles.
3. Tetrahedralizes the repaired exterior with TetGen using quality constraints.
4. Calculates the centroid of every tetrahedron.
5. Assigns material labels using voxel containment:

   | Label | Region | Occupancy pitch |
   |---:|---|---:|
   | `1` | Breast background/adipose | Exterior TetGen domain |
   | `2` | Fibroglandular tissue | `1.0 mm` |
   | `3` | Tumour | `0.5 mm` |

   Tumour classification is applied last and therefore takes priority where the internal surfaces overlap.
6. Writes labelled Gmsh and VTK meshes plus a text summary.

Internal interfaces are approximated by the tetrahedral mesh and centroid labels. They are not conforming copies of the internal STL triangles.

## Requirements

- Python 3.10 or newer
- NumPy
- TetGen Python package
- Trimesh
- Meshio

Install the packages in a virtual environment:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install numpy tetgen trimesh meshio
```

The script also prepends `tet_vendor`, `geo_vendor`, and `vendor` directories beside the script to `sys.path`. Those directories are optional when the packages are installed in the active environment.

## Run

After updating `src` and `out` in the script:

```powershell
python .\surface_repair\build_labeled_fallback.py
```

## Outputs

The configured output directory receives:

- `breast_labeled_tetra.msh` — binary Gmsh 2.2 tetrahedral mesh;
- `breast_labeled_tetra.vtu` — VTK unstructured grid for inspection;
- `breast_labeled_tetra_summary.txt` — node, element, label and volume summary.

The generated mesh contains `gmsh:physical`, `gmsh:geometrical`, and `material_id` cell data. Physical labels are named `breast_background`, `fibroglandular`, and `tumour`.

## Validation

Before conversion or simulation:

- inspect the repaired exterior and all three material regions in ParaView or Gmsh;
- confirm that the three input surfaces are registered and use the intended units;
- compare generated material volumes with the source segmentations;
- verify that the tumour contains enough tetrahedra for the intended analysis;
- check minimum tetrahedral quality and signed volumes;
- repeat the process at finer resolution to assess mesh convergence;
- verify that voxel repair has not removed clinically or mechanically important surface features.

## Limitations

- Only binary STL input is supported.
- File locations and meshing parameters are hard-coded.
- The `2 mm` exterior repair changes the original surface geometry.
- Centroid classification approximates internal boundaries and can miss features smaller than the local element or voxel size.
- The script does not generate boundary conditions, material properties, loads, solver controls, or a complete FEBio simulation.
- It does not produce the `BREASTV1` `.bvm` file required by `bvm_to_feb/convert_bvm_to_feb.py`.

