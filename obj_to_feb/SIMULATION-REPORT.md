# Supplied OBJ conversion and FEBio smoke test

The three supplied OBJ segmentations were converted into one labelled tetrahedral mesh and a FEBio 4 model. FEBio 4.13.0 read the generated file successfully and completed all 20 load steps with **normal termination**.

## Generated model

- Nodes: 77,118
- Linear tetrahedra: 312,187
- Subcutaneous-fat tetrahedra: 290,051
- Parenchyma tetrahedra: 21,046
- ROI tetrahedra: 1,090
- Fixed provisional posterior nodes: 2,343
- Material priority where segmentations overlap: `ROI > parenchyma > subcutaneous fat`

## Smoke-test result

The supplied `.feb` applies `9.81 mm/s^2` in negative Y, which is **0.001g**, not full gravity. It is deliberately a small load used to verify model execution and displacement output.

| Node group | Median displacement | 95th percentile | Maximum |
|---|---:|---:|---:|
| All nodes | 0.498 mm | 1.522 mm | 1.902 mm |
| Subcutaneous fat | 0.518 mm | 1.534 mm | 1.902 mm |
| Parenchyma | 0.127 mm | 0.392 mm | 0.623 mm |
| ROI | 0.289 mm | 0.335 mm | 0.363 mm |
| Fixed posterior nodes | 0 mm | 0 mm | 0 mm |

Open `outputs/breast-obj-test.xplt` in FEBio Studio to inspect the solved displacement field. Open `outputs/breast-obj-test.feb` to change materials, loads, or restraints and rerun the analysis.

## Important limitations

- Material constants, the negative-Y gravity direction, and the maximum-Y posterior restraint are provisional assumptions, not anatomical or patient-calibrated findings.
- The outer fat OBJ had 62 connected components and 94 degenerate triangles. The largest component was used as the exterior.
- Repairing the self-intersecting exterior required a 2.25 mm voxel pitch. Its enclosed volume increased from about 1,597,891 to 1,946,407 mm3 (about 21.8%), so the repaired surface must be visually checked against the original anatomy.
- Internal surfaces label tetrahedron centroids; they are not preserved as exact conforming interfaces.
- There is no explicit skin, fascia, contact, pectoral interface, or anatomically fitted chest-wall boundary.
- A full-gravity run is not validated. Refine the geometry, improve poor tetrahedra, define calibrated constitutive models, and validate the attachment/loading setup before interpreting physiological displacement.

## Reproduce and audit

Run `run_supplied_objs.ps1` after installing the dependencies listed in the README. After solving in FEBio, summarize the last displacement frame with:

```powershell
python .\audit_displacements.py `
  --feb .\outputs\breast-obj-test.feb `
  --displacements .\outputs\breast-obj-test-disp-out.txt
```

