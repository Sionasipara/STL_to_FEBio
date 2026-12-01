# BREASTV1 BVM to FEBio Converter

`convert_bvm_to_feb.py` converts a labelled `BREASTV1` volumetric mesh (`.bvm`) into a FEBio 4 XML mesh (`.feb`).

The generated FEBio file is a mesh-and-domain starting point, not a simulation-ready or clinically validated model.

## Input format

The converter accepts the project-specific little-endian `BREASTV1` binary layout:

1. 8-byte magic value: `BREASTV1`;
2. unsigned 32-bit node count and tetrahedron count;
3. node coordinates as 32-bit floats (`x, y, z`);
4. tetrahedral connectivity as zero-based unsigned 32-bit indices;
5. one unsigned 8-bit material label per tetrahedron;
6. padding to a four-byte boundary;
7. cached tetrahedron centroids, volumes, and four neighbour indices.

Supported labels are fixed in the script:

| Label | FEBio domain |
|---:|---|
| `1` | `breast_tissue` |
| `2` | `fibroglandular_tissue` |
| `3` | `tumour` |

Unknown labels, truncated data, out-of-range connectivity, and unexpected trailing data cause conversion to stop.

## Requirements

- Python 3.10 or newer
- No third-party Python packages

## Usage

From the repository root:

```powershell
python .\bvm_to_feb\convert_bvm_to_feb.py `
  C:\path\to\breast-volume.bvm `
  C:\path\to\breast-volume.feb
```

Display command-line help:

```powershell
python .\bvm_to_feb\convert_bvm_to_feb.py --help
```

The destination directory is created automatically if it does not exist.

## Conversion behaviour

The converter:

- validates the `BREASTV1` header and exact file length;
- reads nodes, tetrahedral connectivity, and material labels;
- rejects degenerate or non-finite tetrahedra;
- reverses the first two node indices of negatively oriented tetrahedra;
- converts connectivity from zero-based BVM indices to one-based FEBio node IDs;
- groups elements into three `tet4` blocks;
- creates matching FEBio `SolidDomain` entries;
- reports node count, tetrahedron count, material counts, and the number of reoriented elements.

## Generated FEBio content

The output uses FEBio 4 XML and contains:

- a solid mechanics module declaration;
- node coordinates;
- three labelled `tet4` element blocks;
- three solid-domain definitions;
- placeholder compressible neo-Hookean materials with `E = 1` and `v = 0.3`.

The placeholder parameters exist only to make the domains explicit. Replace them with a documented, unit-consistent and appropriately calibrated material model before simulation.

## What is not generated

The converter does not add:

- a unit declaration or unit conversion;
- density values;
- boundary or attachment node sets;
- boundary conditions;
- loads or load curves;
- nonlinear solver and time-step controls;
- plot or text-output requests;
- skin, fascia, ligaments or contact definitions.

These definitions must be added and validated before running FEBio.

## Pipeline gap

`surface_repair/build_labeled_fallback.py` writes `.msh` and `.vtu` files, but this converter reads `.bvm`. The repository currently does not contain the intermediate `.msh`-to-`BREASTV1 .bvm` packager. Supply a compatible `.bvm` from the original prototype workflow or add the missing packaging step before attempting an end-to-end run.

## Validation

After conversion:

1. Open the `.feb` file in FEBio Studio and confirm that all domains load.
2. Inspect each material region independently.
3. Compare node, element and label counts with the source BVM metadata.
4. Confirm coordinate units and anatomical orientation.
5. Add and review the required simulation definitions.
6. Run FEBio and inspect the log for negative Jacobians, excessive element distortion and convergence failure.

