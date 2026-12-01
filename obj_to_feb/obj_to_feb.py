"""Build a labelled tetrahedral mesh and provisional FEBio test model from OBJ surfaces.

The outer subcutaneous-fat surface is remeshed and tetrahedralized with Gmsh.
Parenchyma and ROI labels are transferred by tetrahedron-centroid containment.
The generated FEBio mechanics are explicitly provisional and require validation.
"""

from __future__ import annotations

import argparse
import hashlib
import math
from collections import Counter
from pathlib import Path

import meshio
import numpy as np
import pyvista as pv
import tetgen
import trimesh


REGIONS = {
    1: ("subcutaneous_fat", 9.50e-10, 0.0010, 0.45),
    2: ("parenchyma", 1.04e-9, 0.0060, 0.45),
    3: ("roi", 1.04e-9, 0.0600, 0.45),
}
TET_FACES = np.asarray(((1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)), dtype=np.int64)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Convert registered fat, parenchyma and ROI OBJ surfaces to a labelled mesh and FEBio test model."
    )
    parser.add_argument("--fat", required=True, type=Path, help="Closed outer subcutaneous-fat OBJ")
    parser.add_argument("--parenchyma", required=True, type=Path, help="Registered parenchyma OBJ")
    parser.add_argument("--roi", required=True, type=Path, help="Registered ROI OBJ")
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--stem", default="breast-obj-test")
    parser.add_argument("--target", type=float, default=4.0, help="Gmsh target edge length in OBJ coordinate units")
    parser.add_argument("--repair-pitch", type=float, default=2.0, help="Filled-voxel pitch used to repair the outer surface")
    parser.add_argument(
        "--minimum-component-volume",
        type=float,
        default=10.0,
        help="Discard internal closed components below this absolute volume",
    )
    parser.add_argument("--gravity", type=float, default=9.81, help="Smoke-test acceleration magnitude in mm/s^2 (default 0.001g)")
    parser.add_argument("--gravity-axis", choices=("x", "y", "z"), default="y")
    parser.add_argument("--gravity-sign", choices=(-1, 1), type=int, default=-1)
    parser.add_argument("--posterior-axis", choices=("x", "y", "z"), default="y")
    parser.add_argument("--posterior-side", choices=("min", "max"), default="max")
    parser.add_argument("--posterior-band", type=float, default=20.0)
    args = parser.parse_args()
    if args.target <= 0 or args.repair_pitch <= 0 or args.minimum_component_volume < 0 or args.gravity < 0 or args.posterior_band <= 0:
        parser.error("target, repair-pitch, gravity and posterior-band must be positive; minimum-component-volume cannot be negative")
    return args


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def remove_degenerate_triangles(mesh: pv.PolyData) -> tuple[pv.PolyData, int]:
    surface = mesh.extract_surface().triangulate().clean(tolerance=0.0)
    faces = np.asarray(surface.faces).reshape(-1, 4)[:, 1:]
    xyz = np.asarray(surface.points, dtype=np.float64)
    cross = np.cross(xyz[faces[:, 1]] - xyz[faces[:, 0]], xyz[faces[:, 2]] - xyz[faces[:, 0]])
    keep = np.einsum("ij,ij->i", cross, cross) > 1e-20
    removed = int(np.count_nonzero(~keep))
    packed = np.column_stack((np.full(np.count_nonzero(keep), 3, dtype=np.int64), faces[keep])).ravel()
    cleaned = pv.PolyData(xyz, packed).clean(tolerance=0.0)
    return cleaned, removed


def load_clean_obj(path: Path) -> tuple[pv.PolyData, int]:
    mesh = pv.read(path)
    if not isinstance(mesh, pv.PolyData):
        mesh = mesh.extract_surface()
    cleaned, removed = remove_degenerate_triangles(mesh)
    if cleaned.n_cells == 0:
        raise ValueError(f"{path} has no nondegenerate triangles")
    return cleaned, removed


def connected_components(mesh: pv.PolyData) -> list[pv.PolyData]:
    tagged = mesh.connectivity(extraction_mode="all")
    ids = np.asarray(tagged.cell_data["RegionId"], dtype=np.int64)
    result = []
    for region_id, count in sorted(Counter(ids.tolist()).items(), key=lambda item: item[1], reverse=True):
        component = tagged.extract_cells(ids == region_id).extract_surface().triangulate().clean(tolerance=0.0)
        if component.n_cells:
            result.append(component)
    return result


def oriented_closed_surface(mesh: pv.PolyData) -> pv.PolyData:
    return mesh.compute_normals(
        cell_normals=True,
        point_normals=False,
        consistent_normals=True,
        auto_orient_normals=True,
        non_manifold_traversal=False,
        inplace=False,
    )


def select_outer_component(mesh: pv.PolyData) -> tuple[pv.PolyData, int]:
    components = connected_components(mesh)
    if not components:
        raise ValueError("No exterior components were found")
    outer = oriented_closed_surface(components[0])
    if outer.n_open_edges:
        raise ValueError(f"Largest fat component has {outer.n_open_edges} open edges")
    return outer, len(components)


def voxel_repair_outer(surface: pv.PolyData, pitch: float) -> tuple[pv.PolyData, float]:
    faces = np.asarray(surface.faces).reshape(-1, 4)[:, 1:]
    source = trimesh.Trimesh(vertices=np.asarray(surface.points), faces=faces, process=False)
    failures = []
    for candidate in (pitch, pitch * 1.125, pitch * 1.25, pitch * 1.5):
        voxel = source.voxelized(pitch=candidate).fill()
        # Padding ensures marching cubes closes surfaces that touch the occupancy-grid boundary.
        repaired = trimesh.voxel.ops.matrix_to_marching_cubes(np.pad(voxel.matrix, 1, mode="constant"))
        repaired.vertices -= 1.0
        repaired.apply_transform(voxel.transform)
        packed = np.column_stack(
            (np.full(len(repaired.faces), 3, dtype=np.int64), np.asarray(repaired.faces, dtype=np.int64))
        ).ravel()
        result = pv.PolyData(np.asarray(repaired.vertices), packed).clean(tolerance=0.0)
        if result.n_open_edges == 0:
            return oriented_closed_surface(result), candidate
        failures.append((candidate, int(result.n_open_edges)))
    raise ValueError(f"Voxel-repaired exterior remained non-manifold: {failures}")


def select_internal_components(mesh: pv.PolyData, minimum_volume: float) -> tuple[list[pv.PolyData], list[tuple[int, float, int]]]:
    kept = []
    audit = []
    for component in connected_components(mesh):
        volume = abs(float(component.volume))
        open_edges = int(component.n_open_edges)
        audit.append((int(component.n_cells), volume, open_edges))
        if open_edges == 0 and volume >= minimum_volume:
            kept.append(oriented_closed_surface(component))
    return kept, audit


def tetgen_tetrahedralize(surface: pv.PolyData, target: float, cache_stl: Path):
    surface.save(cache_stl, binary=True)
    faces = np.asarray(surface.faces).reshape(-1, 4)[:, 1:].astype(np.int32)
    generator = tetgen.TetGen(np.asarray(surface.points, dtype=np.float64), faces)
    points, tetrahedra, _, _ = generator.tetrahedralize(
        plc=True,
        quality=True,
        nobisect=False,
        minratio=1.5,
        mindihedral=5.0,
        maxvolume=target ** 3 / 6.0,
        quiet=False,
        verbose=1,
    )
    if len(tetrahedra) == 0:
        raise RuntimeError("TetGen generated no tetrahedra")
    return np.asarray(points, dtype=np.float64), np.asarray(tetrahedra, dtype=np.int64)


def write_labelled_mesh(msh: Path, vtk: Path, points, tetrahedra, labels) -> None:
    field_data = {
        "subcutaneous_fat": np.asarray([1, 3]),
        "parenchyma": np.asarray([2, 3]),
        "roi": np.asarray([3, 3]),
    }
    mesh = meshio.Mesh(
        points,
        [("tetra", tetrahedra)],
        cell_data={
            "gmsh:physical": [labels.astype(np.int32)],
            "gmsh:geometrical": [labels.astype(np.int32)],
            "material_id": [labels.astype(np.int32)],
        },
        field_data=field_data,
    )
    meshio.write(msh, mesh, file_format="gmsh22", binary=True)
    meshio.write(vtk, mesh, binary=True)


def inside_components(points: np.ndarray, components: list[pv.PolyData]) -> np.ndarray:
    selected = np.zeros(len(points), dtype=bool)
    cloud = pv.PolyData(points)
    for component in components:
        result = cloud.select_enclosed_points(component, tolerance=1e-6, check_surface=False)
        selected |= np.asarray(result.point_data["SelectedPoints"], dtype=bool)
    return selected


def orient_and_quality(points: np.ndarray, tetrahedra: np.ndarray):
    xyz = points[tetrahedra]
    signed_six = np.einsum(
        "ij,ij->i",
        xyz[:, 1] - xyz[:, 0],
        np.cross(xyz[:, 2] - xyz[:, 0], xyz[:, 3] - xyz[:, 0]),
    )
    flip = signed_six < 0
    tetrahedra[flip, 0], tetrahedra[flip, 1] = tetrahedra[flip, 1].copy(), tetrahedra[flip, 0].copy()
    volumes = np.abs(signed_six) / 6.0
    if np.any(~np.isfinite(volumes)) or np.any(volumes <= 1e-12):
        raise ValueError(f"Generated mesh contains {np.count_nonzero(volumes <= 1e-12)} zero-volume tetrahedra")
    xyz = points[tetrahedra]
    edges = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
    sum_edge_sq = sum(np.einsum("ij,ij->i", xyz[:, b] - xyz[:, a], xyz[:, b] - xyz[:, a]) for a, b in edges)
    quality = 12.0 * np.power(3.0 * volumes, 2.0 / 3.0) / sum_edge_sq
    return int(np.count_nonzero(flip)), volumes, quality


def boundary_faces(tetrahedra: np.ndarray) -> np.ndarray:
    faces = tetrahedra[:, TET_FACES].reshape(-1, 3)
    sorted_faces = np.sort(faces, axis=1)
    _, first, counts = np.unique(sorted_faces, axis=0, return_index=True, return_counts=True)
    return faces[first[counts == 1]]


def chest_wall_nodes(points, tetrahedra, axis: str, side: str, band: float):
    axis_index = "xyz".index(axis)
    faces = boundary_faces(tetrahedra)
    boundary_nodes = np.unique(faces)
    values = points[boundary_nodes, axis_index]
    extreme = float(values.max() if side == "max" else values.min())
    if side == "max":
        selected = boundary_nodes[values >= extreme - band]
    else:
        selected = boundary_nodes[values <= extreme + band]
    if len(selected) < 3:
        raise ValueError("Posterior-band selection produced fewer than three boundary nodes")
    return np.sort(selected), extreme, len(faces)


def write_feb(path: Path, points, tetrahedra, labels, chest_nodes, gravity, gravity_axis, gravity_sign):
    stem = path.stem
    acceleration = {axis: 0.0 for axis in "xyz"}
    acceleration[gravity_axis] = gravity_sign * gravity
    with path.open("w", encoding="utf-8", newline="\n") as out:
        out.write('<?xml version="1.0" encoding="UTF-8"?>\n')
        out.write('<!-- Provisional OBJ-derived research smoke-test model. Units assumed: N, mm, s, MPa, tonne/mm^3. -->\n')
        out.write('<!-- Verify anatomical axes, posterior restraint, material properties and reference configuration before interpretation. -->\n')
        out.write('<febio_spec version="4.0">\n  <Module type="solid"/>\n')
        out.write('  <Control>\n    <analysis>STATIC</analysis>\n    <time_steps>20</time_steps>\n    <step_size>0.05</step_size>\n')
        out.write('    <plot_zero_state>1</plot_zero_state>\n    <plot_range>0,-1</plot_range>\n    <plot_level>PLOT_MAJOR_ITRS</plot_level>\n')
        out.write('    <time_stepper type="default"><max_retries>10</max_retries><opt_iter>10</opt_iter><dtmin>1e-4</dtmin><dtmax>0.05</dtmax><cutback>0.5</cutback></time_stepper>\n')
        out.write('    <solver type="solid"><symmetric_stiffness>symmetric</symmetric_stiffness><max_refs>50</max_refs><reform_each_time_step>1</reform_each_time_step><diverge_reform>1</diverge_reform><dtol>0.001</dtol><etol>0.01</etol><rtol>0</rtol><qn_method type="BFGS"><max_ups>10</max_ups></qn_method></solver>\n')
        out.write('  </Control>\n  <Material>\n')
        for material_id, (name, density, youngs, poisson) in REGIONS.items():
            out.write(f'    <material id="{material_id}" name="{name}" type="neo-Hookean"><density>{density:.9g}</density><E>{youngs:.9g}</E><v>{poisson:.9g}</v></material>\n')
        out.write('  </Material>\n  <Mesh>\n    <Nodes name="obj_nodes">\n')
        for node_id, (x, y, z) in enumerate(points, 1):
            out.write(f'      <node id="{node_id}">{x:.9g},{y:.9g},{z:.9g}</node>\n')
        out.write('    </Nodes>\n')
        element_ids = np.arange(1, len(tetrahedra) + 1)
        for material_id, (name, _, _, _) in REGIONS.items():
            out.write(f'    <Elements type="tet4" name="{name}">\n')
            for element_id, tet in zip(element_ids[labels == material_id], tetrahedra[labels == material_id]):
                nodes = ",".join(str(int(node) + 1) for node in tet)
                out.write(f'      <elem id="{int(element_id)}">{nodes}</elem>\n')
            out.write('    </Elements>\n')
        chest_ids = ",".join(str(int(node) + 1) for node in chest_nodes)
        out.write(f'    <NodeSet name="ChestWall">{chest_ids}</NodeSet>\n  </Mesh>\n  <MeshDomains>\n')
        for _, (name, _, _, _) in REGIONS.items():
            out.write(f'    <SolidDomain name="{name}" mat="{name}"/>\n')
        out.write('  </MeshDomains>\n  <Boundary>\n    <bc name="provisional_posterior_fix" node_set="ChestWall" type="zero displacement"><x_dof>1</x_dof><y_dof>1</y_dof><z_dof>1</z_dof></bc>\n  </Boundary>\n')
        out.write('  <Loads>\n')
        for _, (name, _, _, _) in REGIONS.items():
            out.write(f'    <body_load elem_set="{name}" type="const"><x lc="1">{acceleration["x"]:.9g}</x><y lc="1">{acceleration["y"]:.9g}</y><z lc="1">{acceleration["z"]:.9g}</z></body_load>\n')
        out.write('  </Loads>\n  <LoadData><load_controller id="1" name="gravity_ramp" type="loadcurve"><interpolate>LINEAR</interpolate><extend>CONSTANT</extend><points><pt>0,0</pt><pt>1,1</pt></points></load_controller></LoadData>\n')
        out.write('  <Output>\n    <plotfile type="febio"><var type="displacement"/><var type="stress"/><var type="relative volume"/><var type="strain energy density"/><var type="reaction forces"/></plotfile>\n')
        out.write(f'    <logfile><node_data data="ux;uy;uz" file="{stem}-disp-out.txt"/><element_data data="sed" file="{stem}-energy-out.txt"/></logfile>\n  </Output>\n</febio_spec>\n')


def main() -> None:
    args = parse_args()
    inputs = {"fat": args.fat.resolve(), "parenchyma": args.parenchyma.resolve(), "roi": args.roi.resolve()}
    for path in inputs.values():
        if not path.is_file():
            raise FileNotFoundError(path)
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)
    cache = output / ".cache"
    cache.mkdir(exist_ok=True)

    fat_raw, fat_degenerate = load_clean_obj(inputs["fat"])
    parenchyma_raw, parenchyma_degenerate = load_clean_obj(inputs["parenchyma"])
    roi_raw, roi_degenerate = load_clean_obj(inputs["roi"])
    fat_outer_source, fat_component_count = select_outer_component(fat_raw)
    fat_outer, actual_repair_pitch = voxel_repair_outer(fat_outer_source, args.repair_pitch)
    parenchyma_components, parenchyma_audit = select_internal_components(parenchyma_raw, args.minimum_component_volume)
    roi_components, roi_audit = select_internal_components(roi_raw, 0.0)
    if not parenchyma_components or not roi_components:
        raise ValueError("No closed parenchyma or ROI components passed the selection criteria")

    msh_path = output / f"{args.stem}.msh"
    vtk_path = output / f"{args.stem}.vtk"
    feb_path = output / f"{args.stem}.feb"
    stl_path = cache / f"{args.stem}-outer-fat.stl"
    points, tetrahedra = tetgen_tetrahedralize(fat_outer, args.target, stl_path)
    flipped, volumes, quality = orient_and_quality(points, tetrahedra)
    centroids = points[tetrahedra].mean(axis=1)
    in_parenchyma = inside_components(centroids, parenchyma_components)
    in_roi = inside_components(centroids, roi_components)
    labels = np.ones(len(tetrahedra), dtype=np.uint8)
    labels[in_parenchyma] = 2
    labels[in_roi] = 3
    if not np.all(np.isin(labels, (1, 2, 3))) or any(np.count_nonzero(labels == material_id) == 0 for material_id in REGIONS):
        raise ValueError("One or more required material domains has no tetrahedra")
    write_labelled_mesh(msh_path, vtk_path, points, tetrahedra, labels)

    chest_nodes, posterior_extreme, boundary_face_count = chest_wall_nodes(
        points, tetrahedra, args.posterior_axis, args.posterior_side, args.posterior_band
    )
    write_feb(feb_path, points, tetrahedra, labels, chest_nodes, args.gravity, args.gravity_axis, args.gravity_sign)

    percentiles = (0, 1, 5, 50, 95, 99, 100)
    report = [
        "OBJ to FEBio test-model report",
        "",
        *(f"{name}_source={path}" for name, path in inputs.items()),
        *(f"{name}_sha256={file_sha256(path)}" for name, path in inputs.items()),
        f"target_edge={args.target}",
        f"requested_outer_voxel_repair_pitch={args.repair_pitch}",
        f"actual_outer_voxel_repair_pitch={actual_repair_pitch}",
        f"outer_source_volume={abs(float(fat_outer_source.volume)):.9g}",
        f"outer_repaired_volume={abs(float(fat_outer.volume)):.9g}",
        f"nodes={len(points)}",
        f"tetrahedra={len(tetrahedra)}",
        *(f"{REGIONS[i][0]}_tetrahedra={int(np.count_nonzero(labels == i))}" for i in REGIONS),
        *(f"{REGIONS[i][0]}_volume={float(volumes[labels == i].sum()):.9g}" for i in REGIONS),
        f"reoriented_tetrahedra={flipped}",
        f"tet_quality_percentiles={','.join(f'{value:.6g}' for value in np.percentile(quality, percentiles))}",
        f"boundary_faces={boundary_face_count}",
        f"chest_wall_nodes={len(chest_nodes)}",
        f"posterior_rule={args.posterior_axis}:{args.posterior_side}:band={args.posterior_band}:extreme={posterior_extreme:.9g}",
        f"gravity={args.gravity_sign * args.gravity} along {args.gravity_axis}",
        f"fat_input_components={fat_component_count}",
        f"fat_degenerate_triangles_removed={fat_degenerate}",
        f"parenchyma_degenerate_triangles_removed={parenchyma_degenerate}",
        f"roi_degenerate_triangles_removed={roi_degenerate}",
        f"parenchyma_components_retained={len(parenchyma_components)}",
        f"roi_components_retained={len(roi_components)}",
        f"parenchyma_component_audit_faces_volume_open_edges={parenchyma_audit}",
        f"roi_component_audit_faces_volume_open_edges={roi_audit}",
        "",
        "WARNING: Units are assumed to be millimetres. Materials, posterior axis, restraint, gravity direction,",
        "reference configuration and lack of skin/contact are provisional research assumptions requiring validation.",
    ]
    report_path = output / f"{args.stem}-REPORT.txt"
    report_path.write_text("\n".join(report) + "\n", encoding="utf-8")
    print("\n".join(report))
    print(f"FEBio model: {feb_path}")


if __name__ == "__main__":
    main()

