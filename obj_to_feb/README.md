# OBJ to Labelled Volume Mesh and FEBio

`obj_to_feb.py` converts three registered OBJ segmentation surfaces into one conforming tetrahedral mesh and a provisional FEBio 4 test model.

The workflow is intended for research preprocessing and model-development tests. Its default mechanics are not patient-calibrated or clinically validated.

## Inputs

- outer `subcutaneous_fat.obj` surface;
- registered `parenchyma.obj` surface, which may contain multiple closed components;
- registered `roi_segment.obj` surface.

The script assumes the OBJ coordinates are millimetres. OBJ does not store physical units, so verify this assumption at export.

## Method

1. Read and triangulate each OBJ surface.
2. Merge duplicate points and remove zero-area triangles.
3. Retain the largest closed fat component and reconstruct it with a filled voxel grid to remove overlaps and self-intersections.
4. Retain closed parenchyma/ROI components above the configured volume threshold.
5. Tetrahedralize the repaired exterior directly with TetGen.
6. Write labelled Gmsh and VTK meshes with Meshio.
7. Classify tetrahedron centroids with priority `ROI > parenchyma > fat`.
8. Correct negative tetrahedron orientation and calculate mesh quality.
9. Select a provisional posterior boundary band from exterior nodes.
10. Write `.msh`, `.vtk`, `.feb`, a cleaned exterior STL cache and a provenance/quality report.

The internal OBJ surfaces are used for material classification; they are not preserved as exact conforming facets. Interface accuracy therefore depends on the tetrahedral target size.

## Requirements

- Python 3.10+
- NumPy
- PyVista/VTK
- Trimesh and scikit-image
- TetGen
- Meshio

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install numpy pyvista trimesh scikit-image tetgen meshio
```

## Example

```powershell
python .\obj_to_feb\obj_to_feb.py `
  --fat "C:\path\to\subcutaneous_fat.obj" `
  --parenchyma "C:\path\to\parenchyma.obj" `
  --roi "C:\path\to\roi_segment.obj" `
  --output-dir ".\obj_to_feb\outputs" `
  --stem "breast-obj-test" `
  --target 4.0
```

For the three supplied files preserved in `inputs`, run:

```powershell
.\obj_to_feb\run_supplied_objs.ps1
```

The completed validation run and its limitations are recorded in `SIMULATION-REPORT.md`.

Useful options:

| Option | Default | Meaning |
|---|---:|---|
| `--target` | `4.0` | Gmsh target edge length in OBJ coordinate units |
| `--repair-pitch` | `2.0` | Filled-voxel pitch used to repair the outer surface |
| `--minimum-component-volume` | `10.0` | Minimum closed parenchyma-component volume retained |
| `--posterior-axis` | `y` | Provisional posterior coordinate axis |
| `--posterior-side` | `max` | Posterior extreme used for restraint |
| `--posterior-band` | `20.0` | Width of the fully fixed boundary band |
| `--gravity` | `9.81` | Smoke-test acceleration magnitude in mm/s² (`0.001g`) |
| `--gravity-axis` | `y` | Test-gravity coordinate axis |
| `--gravity-sign` | `-1` | Sign of the acceleration |

## FEBio model

The `.feb` model contains:

- `subcutaneous_fat`, `parenchyma`, and `roi` neo-Hookean solid domains;
- provisional N–mm–s material values;
- a fully fixed `ChestWall` node set selected geometrically;
- a ramped `0.001g` smoke-test body load;
- displacement, stress, relative-volume, strain-energy-density and reaction-force output;
- nodal displacement and element strain-energy text logs.

The fixed posterior band and gravity direction are coordinate assumptions, not anatomical findings. Confirm them in FEBio Studio before running or interpreting the model. The reduced load is intended to verify model execution and displacement output; it is not a physiological loading case. A full-gravity run requires improved element quality and validated skin/contact/attachment mechanics.

If marching cubes produces a non-manifold voxel surface at the requested repair pitch, the script tries modestly coarser pitches and records the pitch actually used in the report.

## Run FEBio

From the output directory:

```powershell
& "C:\Program Files\FEBioStudio\bin\febio4.exe" -i ".\breast-obj-test.feb"
```

Normal completion ends with `N O R M A L   T E R M I N A T I O N` in the solver log.

## Required validation

- inspect every retained/discarded connected component;
- confirm millimetre units and anatomical axes;
- compare the source, voxel-repaired and generated region volumes;
- check ROI resolution and mesh-quality percentiles;
- inspect the posterior node set and gravity arrow in FEBio Studio;
- verify element Jacobians and relative volume;
- perform mesh-convergence and material-sensitivity studies;
- calibrate against paired imaging or experimental displacement data.

The test model has no explicit skin, fascia, ligaments, pectoral contact or recovered unloaded configuration.

