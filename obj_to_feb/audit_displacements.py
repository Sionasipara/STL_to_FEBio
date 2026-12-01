#!/usr/bin/env python3
"""Summarize the final FEBio nodal-displacement frame by material domain."""

from __future__ import annotations

import argparse
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np


def arguments():
    parser = argparse.ArgumentParser()
    parser.add_argument("--feb", required=True, type=Path)
    parser.add_argument("--displacements", required=True, type=Path)
    return parser.parse_args()


def main():
    args = arguments()
    root = ET.parse(args.feb).getroot()
    mesh = root.find("Mesh")
    if mesh is None:
        raise ValueError("FEBio file has no Mesh section")

    domain_nodes: dict[str, set[int]] = {}
    for block in mesh.findall("Elements"):
        node_ids: set[int] = set()
        for element in block.findall("elem"):
            node_ids.update(int(value) for value in element.text.split(","))
        domain_nodes[block.attrib["name"]] = node_ids

    chest = mesh.find("NodeSet[@name='ChestWall']")
    if chest is None or not chest.text:
        raise ValueError("FEBio file has no populated ChestWall node set")
    chest_nodes = {int(value) for value in chest.text.split(",")}

    final_time = None
    frame: dict[int, tuple[float, float, float]] = {}
    with args.displacements.open("r", encoding="utf-8") as handle:
        for raw in handle:
            line = raw.strip()
            if line.startswith("*Time"):
                final_time = float(line.split("=", 1)[1])
                frame = {}
            elif line and line[0].isdigit():
                values = line.split()
                if len(values) == 4:
                    frame[int(values[0])] = tuple(float(value) for value in values[1:])

    def stats(node_ids):
        magnitudes = np.linalg.norm(np.asarray([frame[node] for node in node_ids]), axis=1)
        return {
            "nodes": len(node_ids),
            "median_mm": float(np.median(magnitudes)),
            "p95_mm": float(np.percentile(magnitudes, 95)),
            "max_mm": float(magnitudes.max()),
        }

    print(f"final_time={final_time:g}")
    print(f"frame_nodes={len(frame)}")
    for name, node_ids in (("all", set(frame)), *domain_nodes.items(), ("ChestWall", chest_nodes)):
        values = stats(node_ids)
        print(
            f"{name}: nodes={values['nodes']}, median_mm={values['median_mm']:.9g}, "
            f"p95_mm={values['p95_mm']:.9g}, max_mm={values['max_mm']:.9g}"
        )


if __name__ == "__main__":
    main()
