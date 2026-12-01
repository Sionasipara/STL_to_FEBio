import argparse
import math
import struct
from array import array
from pathlib import Path
from xml.sax.saxutils import escape


MAGIC = b"BREASTV1"
MATERIAL_NAMES = {
    1: "breast_tissue",
    2: "fibroglandular_tissue",
    3: "tumour",
}


def read_exact(handle, size: int) -> bytes:
    data = handle.read(size)
    if len(data) != size:
        raise ValueError(f"Unexpected end of BVM file (wanted {size} bytes, got {len(data)})")
    return data


def signed_six_volume(points, tet) -> float:
    a, b, c, d = (points[index] for index in tet)
    bax, bay, baz = b[0] - a[0], b[1] - a[1], b[2] - a[2]
    cax, cay, caz = c[0] - a[0], c[1] - a[1], c[2] - a[2]
    dax, day, daz = d[0] - a[0], d[1] - a[1], d[2] - a[2]
    return (
        bax * (cay * daz - caz * day)
        - bay * (cax * daz - caz * dax)
        + baz * (cax * day - cay * dax)
    )


def load_bvm(path: Path):
    with path.open("rb") as handle:
        if read_exact(handle, 8) != MAGIC:
            raise ValueError("Unsupported BVM file: expected BREASTV1 magic")
        node_count, tetra_count = struct.unpack("<II", read_exact(handle, 8))

        coordinates = array("f")
        coordinates.frombytes(read_exact(handle, node_count * 3 * 4))
        connectivity = array("I")
        connectivity.frombytes(read_exact(handle, tetra_count * 4 * 4))
        labels = read_exact(handle, tetra_count)

        offset = 16 + node_count * 12 + tetra_count * 16 + tetra_count
        padding = (-offset) % 4
        read_exact(handle, padding)
        # Centroids, volumes, and neighbor indices are BVM visualization caches.
        # FEBio derives the corresponding information from nodes/elements.
        expected_tail = tetra_count * (3 * 4 + 4 + 4 * 4)
        read_exact(handle, expected_tail)
        if handle.read(1):
            raise ValueError("Unexpected trailing data in BVM file")

    if coordinates.itemsize != 4 or connectivity.itemsize != 4:
        raise RuntimeError("This converter requires 32-bit Python float and unsigned-int arrays")
    points = [tuple(coordinates[i : i + 3]) for i in range(0, len(coordinates), 3)]
    tetrahedra = [list(connectivity[i : i + 4]) for i in range(0, len(connectivity), 4)]
    if any(index >= node_count for tet in tetrahedra for index in tet):
        raise ValueError("BVM connectivity contains an out-of-range node index")
    unknown = sorted(set(labels) - MATERIAL_NAMES.keys())
    if unknown:
        raise ValueError(f"Unsupported BVM material labels: {unknown}")
    return points, tetrahedra, labels


def write_feb(path: Path, source: Path, points, tetrahedra, labels):
    groups = {label: [] for label in MATERIAL_NAMES}
    flipped = 0
    degenerate = 0
    for element_id, (tet, label) in enumerate(zip(tetrahedra, labels), start=1):
        six_volume = signed_six_volume(points, tet)
        if not math.isfinite(six_volume) or abs(six_volume) <= 1e-10:
            degenerate += 1
        elif six_volume < 0:
            tet[0], tet[1] = tet[1], tet[0]
            flipped += 1
        groups[label].append((element_id, tet))

    if degenerate:
        raise ValueError(f"Refusing to write FEBio mesh with {degenerate} degenerate tetrahedra")

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as out:
        out.write('<?xml version="1.0" encoding="UTF-8"?>\n')
        out.write('<!-- Converted from {}. Material parameters below are placeholders; replace them before simulation. -->\n'.format(escape(source.name)))
        out.write('<febio_spec version="4.0">\n')
        out.write('  <Module type="solid"/>\n')
        out.write('  <Material>\n')
        for material_id, name in MATERIAL_NAMES.items():
            # A compressible neo-Hookean placeholder makes each domain explicit
            # while avoiding any claim of validated breast/tumour mechanics.
            out.write(f'    <material id="{material_id}" name="{name}" type="neo-Hookean">\n')
            out.write('      <E>1</E>\n')
            out.write('      <v>0.3</v>\n')
            out.write('    </material>\n')
        out.write('  </Material>\n')
        out.write('  <Mesh>\n')
        out.write('    <Nodes name="breast_nodes">\n')
        for node_id, (x, y, z) in enumerate(points, start=1):
            out.write(f'      <node id="{node_id}">{x:.9g},{y:.9g},{z:.9g}</node>\n')
        out.write('    </Nodes>\n')
        for material_id, name in MATERIAL_NAMES.items():
            out.write(f'    <Elements type="tet4" name="{name}">\n')
            for element_id, tet in groups[material_id]:
                nodes = ",".join(str(index + 1) for index in tet)
                out.write(f'      <elem id="{element_id}">{nodes}</elem>\n')
            out.write('    </Elements>\n')
        out.write('  </Mesh>\n')
        out.write('  <MeshDomains>\n')
        for material_id, name in MATERIAL_NAMES.items():
            out.write(f'    <SolidDomain name="{name}" mat="{name}"/>\n')
        out.write('  </MeshDomains>\n')
        out.write('</febio_spec>\n')
    return flipped, {label: len(elements) for label, elements in groups.items()}


def main():
    parser = argparse.ArgumentParser(description="Convert a BREASTV1 BVM tetrahedral mesh to FEBio 4 XML")
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    points, tetrahedra, labels = load_bvm(args.source)
    flipped, counts = write_feb(args.destination, args.source, points, tetrahedra, labels)
    print(f"Wrote {args.destination}")
    print(f"Nodes: {len(points)}")
    print(f"Tetrahedra: {len(tetrahedra)}")
    print(f"Material counts: {counts}")
    print(f"Reoriented tetrahedra: {flipped}")


if __name__ == "__main__":
    main()
