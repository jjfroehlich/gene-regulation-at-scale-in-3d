#!/usr/bin/env python3
"""Shared Blender scene primitives used by canonical and retained experiments."""

from __future__ import annotations

import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import bpy
from mathutils import Vector

_SRC_DIR = Path(__file__).resolve().parents[1]
_CANONICAL_DIR = Path(__file__).resolve().parent
for _p in (str(_SRC_DIR), str(_CANONICAL_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import common  # noqa: E402
from geometry_utils import WATER_COMPS, parse_atom_site, polyline_length  # noqa: E402

ROOT = common.REPO_ROOT
MANIFEST_PATH = common.MANIFEST_PATH
ASSET_DIR = ROOT / "assets" / "rcsb"

NUCLEIC_COMPS = {
    "A",
    "C",
    "G",
    "U",
    "I",
    "DA",
    "DC",
    "DG",
    "DT",
    "DI",
    "ADE",
    "CYT",
    "GUA",
    "THY",
    "URA",
    # Common modified RNA bases, especially in tRNA structures such as 1EHZ.
    "1MA",
    "2MG",
    "5MC",
    "5MU",
    "7MG",
    "8AN",
    "H2U",
    "M2G",
    "OMC",
    "OMG",
    "PSU",
    "YYG",
}
WATER_COMPS = {"HOH", "WAT", "DOD"}

COLORS = {
    "dna_orange": (0.92, 0.45, 0.18, 1.0),
    "dna_dark": (0.58, 0.25, 0.08, 1.0),
    "dna_promoter_blue": (0.18, 0.42, 0.86, 1.0),
    "dna_exon_orange": (0.94, 0.48, 0.17, 1.0),
    "dna_intron_olive": (0.48, 0.55, 0.24, 1.0),
    "olive": (0.63, 0.58, 0.22, 1.0),
    "orange": (0.86, 0.43, 0.18, 1.0),
    "yellow_olive": (0.74, 0.68, 0.32, 1.0),
    "rna_gold": (0.80, 0.66, 0.30, 1.0),
    "rna_red": (0.88, 0.24, 0.22, 1.0),
    "ribosome_red": (0.88, 0.32, 0.38, 1.0),
    "ribosome_blue": (0.30, 0.43, 0.74, 1.0),
    "pol_green": (0.22, 0.64, 0.26, 1.0),
    "histone_green": (0.42, 0.70, 0.25, 1.0),
    "cas9_blue": (0.17, 0.58, 0.78, 1.0),
    "guide_orange": (0.95, 0.48, 0.22, 1.0),
    "actin_blue": (0.36, 0.48, 0.78, 1.0),
    "tf_cyan": (0.22, 0.72, 0.70, 1.0),
    "tf_lavender": (0.52, 0.50, 0.84, 1.0),
    "tf_purple": (0.38, 0.31, 0.78, 1.0),
    "ago_pink": (0.84, 0.34, 0.58, 1.0),
    "rbp_purple": (0.58, 0.36, 0.78, 1.0),
    "mcp_blue": (0.34, 0.54, 0.74, 1.0),
    "rfp_red": (0.90, 0.22, 0.22, 1.0),
    "label_grey": (0.43, 0.43, 0.43, 1.0),
    "scale_grey": (0.55, 0.55, 0.55, 1.0),
    "white": (0.92, 0.92, 0.90, 1.0),
    "black": (0.05, 0.05, 0.05, 1.0),
}


def load_manifest() -> dict:
    return json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))


def clean_scene() -> None:
    bpy.ops.object.select_all(action="SELECT")
    bpy.ops.object.delete()
    for block in list(bpy.data.meshes):
        if block.users == 0:
            bpy.data.meshes.remove(block)
    for block in list(bpy.data.curves):
        if block.users == 0:
            bpy.data.curves.remove(block)


def configure_scene() -> None:
    scene = bpy.context.scene
    scene.unit_settings.system = "METRIC"
    scene.unit_settings.length_unit = "MILLIMETERS"
    scene.unit_settings.scale_length = 0.001
    scene.render.engine = "BLENDER_EEVEE"
    scene.eevee.use_gtao = False
    scene.render.resolution_x = 2600
    scene.render.resolution_y = 1600
    scene.view_settings.view_transform = "Standard"
    scene.view_settings.look = "None"
    scene.view_settings.exposure = 0.0
    scene.view_settings.gamma = 1.0
    scene.world = bpy.data.worlds.new("World") if scene.world is None else scene.world
    scene.world.color = (1.0, 1.0, 1.0)
    scene.world.use_nodes = True
    background = scene.world.node_tree.nodes.get("Background")
    if background:
        background.inputs["Color"].default_value = (1.0, 1.0, 1.0, 1.0)
        background.inputs["Strength"].default_value = 1.0


def make_collections(names: list[str]) -> dict[str, bpy.types.Collection]:
    collections = {}
    for name in names:
        collection = bpy.data.collections.new(name)
        bpy.context.scene.collection.children.link(collection)
        collections[name] = collection
    return collections


def make_materials() -> dict[str, bpy.types.Material]:
    materials = {}
    for name, color in COLORS.items():
        mat = bpy.data.materials.new(name)
        mat.diffuse_color = color
        mat.use_nodes = True
        bsdf = mat.node_tree.nodes.get("Principled BSDF")
        if bsdf:
            bsdf.inputs["Base Color"].default_value = color
            bsdf.inputs["Roughness"].default_value = 0.72
            bsdf.inputs["Metallic"].default_value = 0.0
            if "Emission" in bsdf.inputs:
                bsdf.inputs["Emission"].default_value = color
            if "Emission Strength" in bsdf.inputs:
                bsdf.inputs["Emission Strength"].default_value = 0.12
        materials[name] = mat
    return materials


def link_to_collection(obj: bpy.types.Object, collection: bpy.types.Collection) -> None:
    collection.objects.link(obj)
    for coll in list(obj.users_collection):
        if coll != collection:
            coll.objects.unlink(obj)


def create_curve(
    name: str,
    points: list[tuple[float, float, float]],
    bevel_depth: float,
    material: bpy.types.Material,
    collection: bpy.types.Collection,
    resolution: int = 3,
) -> bpy.types.Object:
    curve = bpy.data.curves.new(name, "CURVE")
    curve.dimensions = "3D"
    curve.resolution_u = resolution
    curve.bevel_depth = bevel_depth
    curve.bevel_resolution = 4
    spline = curve.splines.new("POLY")
    spline.points.add(len(points) - 1)
    for point, co in zip(spline.points, points):
        point.co = (co[0], co[1], co[2], 1.0)
    curve.materials.append(material)
    obj = bpy.data.objects.new(name, curve)
    link_to_collection(obj, collection)
    return obj


def create_text(
    name: str,
    text: str,
    location: tuple[float, float, float],
    size: float,
    material: bpy.types.Material,
    collection: bpy.types.Collection,
    align: str = "CENTER",
) -> bpy.types.Object:
    curve = bpy.data.curves.new(name, "FONT")
    curve.body = text
    curve.align_x = align
    curve.align_y = "CENTER"
    curve.size = size
    curve.materials.append(material)
    obj = bpy.data.objects.new(name, curve)
    obj.location = location
    link_to_collection(obj, collection)
    return obj


def build_scale_bars(manifest: dict, collections: dict, materials: dict) -> dict:
    units = manifest["units"]
    reports = {}
    bp100 = 100 * units["dna_bp_to_mm"]
    nt100 = 100 * units["mrna_nt_to_mm"]
    for name, length, origin, label in [
        ("scale_100_bp", bp100, (-103.0, -56.5, 0.0), "100 bp"),
        ("scale_100_nt", nt100, (28.0, 20.0, 0.0), "100 nt"),
    ]:
        x, y, z = origin
        create_curve(name, [(x, y, z), (x + length, y, z)], 0.07, materials["scale_grey"], collections["Scale bars"])
        create_curve(f"{name}_left_tick", [(x, y - 0.8, z), (x, y + 0.8, z)], 0.055, materials["scale_grey"], collections["Scale bars"])
        create_curve(f"{name}_right_tick", [(x + length, y - 0.8, z), (x + length, y + 0.8, z)], 0.055, materials["scale_grey"], collections["Scale bars"])
        create_text(f"label_{name}", label, (x + length / 2.0, y - 2.3, z), 1.9, materials["label_grey"], collections["Labels"])
        reports[name] = {"length_mm": length}
    return reports


def residue_points(atoms: list[dict]) -> list[dict]:
    grouped = defaultdict(list)
    ligand_counter = 0
    for atom in atoms:
        seq = atom["seq"]
        if seq in {"", ".", "?"}:
            ligand_counter += 1
            seq = f"ligand_{ligand_counter}"
        grouped[(atom["chain"], seq, atom["comp"])].append(atom)

    points = []
    for (chain, seq, comp), items in grouped.items():
        is_nucleic = comp in NUCLEIC_COMPS
        preferred = ["P", "C4'", "C3'", "C1'"] if is_nucleic else ["CA", "C4'", "P"]
        chosen = None
        atom_by_name = {item["atom"]: item for item in items}
        for atom_name in preferred:
            if atom_name in atom_by_name:
                chosen = atom_by_name[atom_name]
                break
        if chosen is None:
            x = sum(item["x"] for item in items) / len(items)
            y = sum(item["y"] for item in items) / len(items)
            z = sum(item["z"] for item in items) / len(items)
        else:
            x, y, z = chosen["x"], chosen["y"], chosen["z"]
        kind = "nucleic" if is_nucleic else "protein"
        points.append({"chain": chain, "seq": seq, "comp": comp, "kind": kind, "pos_A": (x, y, z)})
    return points


def sample_points(points: list[dict], max_beads: int) -> list[dict]:
    if len(points) <= max_beads:
        return points
    step = len(points) / float(max_beads)
    sampled = []
    seen = set()
    for i in range(max_beads):
        idx = min(len(points) - 1, int(round(i * step)))
        if idx not in seen:
            sampled.append(points[idx])
            seen.add(idx)
    return sampled


def component_material(asset: dict, point_kind: str, materials: dict) -> bpy.types.Material:
    color_name = asset["nucleic_color"] if point_kind == "nucleic" else asset["protein_color"]
    return materials[color_name]


def mean_vector(vectors: list[Vector]) -> Vector:
    total = Vector((0.0, 0.0, 0.0))
    for vector in vectors:
        total += vector
    return total / max(1, len(vectors))


def bbox_center(vectors: list[Vector]) -> Vector:
    return Vector(
        (
            (min(v.x for v in vectors) + max(v.x for v in vectors)) * 0.5,
            (min(v.y for v in vectors) + max(v.y for v in vectors)) * 0.5,
            (min(v.z for v in vectors) + max(v.z for v in vectors)) * 0.5,
        )
    )


def principal_axis(vectors: list[Vector]) -> Vector:
    center = mean_vector(vectors)
    cov = [[0.0, 0.0, 0.0] for _ in range(3)]
    for vector in vectors:
        d = vector - center
        values = (d.x, d.y, d.z)
        for i in range(3):
            for j in range(3):
                cov[i][j] += values[i] * values[j]

    axis = Vector((1.0, 0.37, 0.19)).normalized()
    for _ in range(30):
        next_axis = Vector(
            (
                cov[0][0] * axis.x + cov[0][1] * axis.y + cov[0][2] * axis.z,
                cov[1][0] * axis.x + cov[1][1] * axis.y + cov[1][2] * axis.z,
                cov[2][0] * axis.x + cov[2][1] * axis.y + cov[2][2] * axis.z,
            )
        )
        if next_axis.length < 1e-9:
            return Vector((1.0, 0.0, 0.0))
        axis = next_axis.normalized()
    return axis


def add_lighting_and_camera(collections: dict, materials: dict) -> None:
    light_data = bpy.data.lights.new("large_softbox", "AREA")
    light_data.energy = 3000
    light_data.size = 120
    light = bpy.data.objects.new("large_softbox", light_data)
    light.location = (0.0, -30.0, 180.0)
    bpy.context.scene.collection.objects.link(light)

    camera_data = bpy.data.cameras.new("Camera")
    camera = bpy.data.objects.new("Camera", camera_data)
    camera.location = (0.0, 2.0, 285.0)
    camera.rotation_euler = (0.0, 0.0, 0.0)
    camera_data.type = "ORTHO"
    camera_data.ortho_scale = 175.0
    bpy.context.scene.collection.objects.link(camera)
    bpy.context.scene.camera = camera
