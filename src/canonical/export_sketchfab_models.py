#!/usr/bin/env python3
"""Export upload-ready canonical models for Sketchfab and the interactive Three.js web viewer.

Run with Blender in background mode after building the canonical scene:
    blender --background outputs/canonical/gene_expression_surface_style.blend \
        --python src/canonical/export_sketchfab_models.py
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import bpy
from mathutils import Vector

ROOT = Path(__file__).resolve().parents[2]
EXPORT_DIR = ROOT / "outputs" / "sketchfab"
WEB_MEDIA_DIR = ROOT / "docs" / "media"
CANONICAL_REPORT = ROOT / "outputs" / "canonical" / "gene_expression_surface_scene_report.json"


def output_paths() -> tuple[Path, Path, Path]:
    stem = "gene_expression_canonical_sketchfab"
    return EXPORT_DIR / f"{stem}.glb", EXPORT_DIR / f"{stem}.fbx", EXPORT_DIR / f"{stem}_export_report.json"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def select_molecular_meshes() -> list[bpy.types.Object]:
    bpy.ops.object.select_all(action="DESELECT")
    selected = []
    excluded_collections = {"Labels", "Scale bars", "Detail context"}
    for obj in bpy.context.scene.objects:
        collection_names = {collection.name for collection in obj.users_collection}
        include = (
            obj.type == "MESH"
            and not obj.hide_render
            and not obj.get("canonical_beauty_object")
            and not obj.get("canonical_detail_title")
            and not obj.get("presentation_overlay")
            and collection_names.isdisjoint(excluded_collections)
        )
        obj.select_set(include)
        if include:
            selected.append(obj)
    if not selected:
        raise RuntimeError("No molecular meshes selected for Sketchfab export")
    bpy.context.view_layer.objects.active = selected[0]
    return selected


def blender_to_gltf_xyz(vec: list[float] | Vector) -> list[float]:
    """Convert Blender Z-up coordinates (x, y, z) to glTF Y-up coordinates (x, z, -y)."""
    return [round(float(vec[0]), 3), round(float(vec[2]), 3), round(-float(vec[1]), 3)]


def write_web_viewer_metadata(selected: list[bpy.types.Object]) -> Path:
    """Write glTF-space camera presets and molecule metadata for the Three.js viewer."""
    report = json.loads(CANONICAL_REPORT.read_text(encoding="utf-8"))
    by_name = {asset["name"]: asset for asset in report.get("pdb_assets", [])}

    def asset_center_gltf(name: str) -> list[float]:
        comps = by_name[name].get("components", [])
        if comps:
            mins = [min(c["min_mm"][i] for c in comps) for i in range(3)]
            maxs = [max(c["max_mm"][i] for c in comps) for i in range(3)]
            center = [(mins[i] + maxs[i]) * 0.5 for i in range(3)]
        else:
            center = by_name[name]["location_mm"]
        return blender_to_gltf_xyz(center)

    # Compute overall scene bounds in glTF space.
    all_pts = [obj.matrix_world @ Vector(corner) for obj in selected for corner in obj.bound_box]
    min_b = [min(p[i] for p in all_pts) for i in range(3)]
    max_b = [max(p[i] for p in all_pts) for i in range(3)]
    scene_center = blender_to_gltf_xyz([(min_b[i] + max_b[i]) * 0.5 for i in range(3)])

    compact_center = blender_to_gltf_xyz(report.get("compact_positioning", {}).get("actual_center_mm", [0, 0, 90]))
    ribo_40 = asset_center_gltf("Ribosome small subunit")
    ribo_60 = asset_center_gltf("Ribosome large subunit")
    ribo_center = [round((ribo_40[i] + ribo_60[i]) * 0.5, 3) for i in range(3)]

    presets = [
        {
            "id": "overview",
            "label": "Overview",
            "target": scene_center,
            "offset": [-55.0, 52.0, 155.0],
        },
        {
            "id": "promoter",
            "label": "Promoter & TFs",
            "target": asset_center_gltf("p53 tetramer bound to DNA"),
            "offset": [-8.0, 10.0, 26.0],
        },
        {
            "id": "nucleosome",
            "label": "Nucleosome",
            "target": asset_center_gltf("Nucleosome"),
            "offset": [-8.0, 9.0, 16.0],
        },
        {
            "id": "pol2",
            "label": "RNA Pol II",
            "target": asset_center_gltf("RNA polymerase II elongation complex"),
            "offset": [-10.0, 10.0, 18.0],
        },
        {
            "id": "ribosome",
            "label": "Human 80S Ribosome",
            "target": ribo_center,
            "offset": [-14.0, 12.0, 26.0],
        },
        {
            "id": "compact",
            "label": "Compact mRNA",
            "target": compact_center,
            "offset": [-10.0, 9.0, 20.0],
        },
        {
            "id": "actin",
            "label": "ACTB Protein",
            "target": asset_center_gltf("Actin protein"),
            "offset": [-6.0, 5.0, 10.0],
        },
    ]

    molecules = []
    for asset in report.get("pdb_assets", []):
        molecules.append(
            {
                "name": asset["name"],
                "pdb_id": asset["pdb_id"],
                "label": asset.get("label_text", asset["name"]),
                "source": f"https://www.rcsb.org/structure/{asset['pdb_id']}",
            }
        )

    WEB_MEDIA_DIR.mkdir(parents=True, exist_ok=True)
    meta_path = WEB_MEDIA_DIR / "scene_viewer_meta.json"
    meta_path.write_text(
        json.dumps({"presets": presets, "molecules": molecules}, indent=2),
        encoding="utf-8",
    )
    return meta_path


def flatten_materials_for_gltf(selected: list[bpy.types.Object]) -> None:
    """Disconnect procedural Cycles AO nodes so glTF/FBX exporters preserve exact Base Color."""
    seen = set()
    for obj in selected:
        for slot in obj.material_slots:
            mat = slot.material
            if mat is None or mat.name in seen:
                continue
            seen.add(mat.name)
            if not mat.use_nodes or not mat.node_tree:
                continue
            bsdf = mat.node_tree.nodes.get("Principled BSDF")
            if bsdf is None:
                continue
            base_input = bsdf.inputs.get("Base Color")
            if base_input is not None:
                for link in list(base_input.links):
                    mat.node_tree.links.remove(link)
                base_input.default_value = tuple(mat.diffuse_color)


def main() -> None:
    glb_path, fbx_path, report_path = output_paths()
    EXPORT_DIR.mkdir(parents=True, exist_ok=True)
    WEB_MEDIA_DIR.mkdir(parents=True, exist_ok=True)
    web_glb_path = WEB_MEDIA_DIR / "scene.glb"

    selected = select_molecular_meshes()
    flatten_materials_for_gltf(selected)
    bpy.ops.export_scene.gltf(
        filepath=str(glb_path),
        export_format="GLB",
        use_selection=True,
        export_apply=True,
        export_cameras=False,
        export_lights=False,
        export_materials="EXPORT",
    )
    bpy.ops.export_scene.gltf(
        filepath=str(web_glb_path),
        export_format="GLB",
        use_selection=True,
        export_apply=True,
        export_cameras=False,
        export_lights=False,
        export_materials="EXPORT",
        export_draco_mesh_compression_enable=True,
        export_draco_mesh_compression_level=6,
        export_draco_position_quantization=12,
        export_draco_normal_quantization=10,
    )
    bpy.ops.export_scene.fbx(
        filepath=str(fbx_path),
        use_selection=True,
        object_types={"MESH"},
        use_mesh_modifiers=True,
        add_leaf_bones=False,
        bake_anim=False,
        apply_unit_scale=True,
        apply_scale_options="FBX_SCALE_UNITS",
        axis_forward="-Z",
        axis_up="Y",
    )
    meta_path = write_web_viewer_metadata(selected)

    report = {
        "source_blend": bpy.data.filepath,
        "selection_policy": "visible molecular meshes only; excludes cameras, lights, backdrop, labels, scale bars, and detail-only context",
        "scale_policy": "one common scene scale preserved across all molecular objects",
        "selected_object_count": len(selected),
        "selected_objects": [obj.name for obj in selected],
        "exports": {},
    }
    for name, path in (
        ("glb_preferred", glb_path),
        ("web_glb_draco", web_glb_path),
        ("web_viewer_meta", meta_path),
        ("fbx_fallback", fbx_path),
    ):
        report["exports"][name] = {
            "path": str(path),
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
        }
    report_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
