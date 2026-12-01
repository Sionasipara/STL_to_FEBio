import struct
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE / "tet_vendor"), str(HERE / "geo_vendor"), str(HERE / "vendor")]
import numpy as np
import tetgen
import trimesh
import meshio


def load_stl(path):
    data = Path(path).read_bytes()
    n = struct.unpack_from("<I", data, 80)[0]
    raw = np.empty((n, 3, 3), dtype=np.float64)
    for i in range(n):
        vals = struct.unpack_from("<12fH", data, 84 + 50*i)
        raw[i] = np.asarray(vals[3:12]).reshape(3, 3)
    vertices, inverse = np.unique(raw.reshape(-1, 3), axis=0, return_inverse=True)
    return vertices, inverse.reshape(-1, 3).astype(np.int32)


def voxel_contains(mesh, points, pitch):
    vox = mesh.voxelized(pitch=pitch).fill()
    inverse = np.linalg.inv(vox.transform)
    hom = np.column_stack((points, np.ones(len(points))))
    index = np.rint((hom @ inverse.T)[:, :3]).astype(np.int64)
    shape = np.asarray(vox.matrix.shape)
    valid = np.all((index >= 0) & (index < shape), axis=1)
    result = np.zeros(len(points), dtype=bool)
    iv = index[valid]
    result[valid] = vox.matrix[iv[:, 0], iv[:, 1], iv[:, 2]]
    return result


def main():
    src = Path(r"C:\Users\siona\Downloads\Meshes\Meshes")
    out = Path(r"C:\Users\siona\Documents\Codex\2026-08-17\can\outputs")
    breast = load_stl(src / "breast_surface.stl")
    fibro = load_stl(src / "fibroglandular.stl")
    tumour = load_stl(src / "tumour.stl")

    # Repair the five detected outer-surface self-intersections with a 2 mm
    # voxel remesh. marching_cubes is returned in the original world frame.
    breast_original = trimesh.Trimesh(*breast, process=False)
    voxel = breast_original.voxelized(pitch=2.0).fill()
    repaired = voxel.marching_cubes
    repaired.apply_transform(voxel.transform)
    breast_repaired = (np.asarray(repaired.vertices, dtype=np.float64),
                       np.asarray(repaired.faces, dtype=np.int32))
    tgen = tetgen.TetGen(*breast_repaired)
    nodes, tetra, _, _ = tgen.tetrahedralize(
        plc=True, quality=True, nobisect=False, minratio=1.5, mindihedral=5.0,
        quiet=False, verbose=1,
    )
    if len(tetra) == 0:
        raise RuntimeError("No tetrahedra generated")
    centroids = nodes[tetra].mean(axis=1)
    fibro_mesh = trimesh.Trimesh(*fibro, process=False)
    tumour_mesh = trimesh.Trimesh(*tumour, process=False)
    labels = np.ones(len(tetra), dtype=np.int32)
    labels[voxel_contains(fibro_mesh, centroids, pitch=1.0)] = 2
    labels[voxel_contains(tumour_mesh, centroids, pitch=0.5)] = 3  # tumour priority

    field_data = {
        "breast_background": np.array([1, 3]),
        "fibroglandular": np.array([2, 3]),
        "tumour": np.array([3, 3]),
    }
    mesh = meshio.Mesh(nodes, [("tetra", tetra)],
        cell_data={"gmsh:physical": [labels], "gmsh:geometrical": [labels], "material_id": [labels]},
        field_data=field_data)
    msh = out / "breast_labeled_tetra.msh"
    vtu = out / "breast_labeled_tetra.vtu"
    meshio.write(msh, mesh, file_format="gmsh22", binary=True)
    meshio.write(vtu, mesh, binary=True)
    counts = {i: int(np.count_nonzero(labels == i)) for i in (1, 2, 3)}
    volumes = np.abs(np.einsum('ij,ij->i', nodes[tetra[:,1]]-nodes[tetra[:,0]],
        np.cross(nodes[tetra[:,2]]-nodes[tetra[:,0]], nodes[tetra[:,3]]-nodes[tetra[:,0]]))) / 6
    volume_by_label = {i: float(volumes[labels == i].sum()) for i in (1, 2, 3)}
    summary = (
        "Labeled tetrahedral mesh generated from the outer breast STL.\n"
        "Internal material IDs were assigned by tetrahedron-centroid containment.\n"
        "Outer breast surface was repaired by a 2 mm voxel remesh due to 5 self-intersecting triangles.\n"
        "Priority at overlapping fibroglandular/tumour surfaces: tumour.\n"
        "Material occupancy resolution: 1 mm fibroglandular, 0.5 mm tumour.\n"
        "Internal interfaces are mesh-resolved approximations, not exact conformal STL facets.\n\n"
        f"Nodes: {len(nodes)}\nTetrahedra: {len(tetra)}\n"
        f"Material 1 breast_background: {counts[1]} tets, volume {volume_by_label[1]:.6g}\n"
        f"Material 2 fibroglandular: {counts[2]} tets, volume {volume_by_label[2]:.6g}\n"
        f"Material 3 tumour: {counts[3]} tets, volume {volume_by_label[3]:.6g}\n"
    )
    (out / "breast_labeled_tetra_summary.txt").write_text(summary, encoding="utf-8")
    print(summary)


if __name__ == "__main__":
    main()
