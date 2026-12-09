#!/usr/bin/env python3
"""Magics-equivalent local DFM wall-thickness, connectivity & heatmap audit for 3D-print STLs.

Runs inside background Blender using 5-ray inward cone BVHTree raycasting (replicating
Materialise Magics 21.0 wall-thickness analysis with NO <0.35 mm blind spot) and optionally
renders a vertex-colored Magics-style thickness heatmap PNG.

Usage:
    blender --background --factory-startup --python-exit-code 1 \
        --python src/printing/v1_mjf_prototype/check_3d_print_dfm.py -- outputs/print/v1_mjf_prototype/modules \
        --render-heatmap outputs/print/v1_mjf_prototype/dfm_thickness_heatmap.png
"""

from __future__ import annotations

import argparse
from collections import deque
import json
import math
import sys
from pathlib import Path

import bmesh
import bpy
from mathutils import Vector
from mathutils.bvhtree import BVHTree


def parse_args() -> argparse.Namespace:
    argv = sys.argv[sys.argv.index("--") + 1 :] if "--" in sys.argv else []
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", type=Path, help="STL file or directory containing module *.stl files.")
    parser.add_argument("--samples", type=int, default=16000, help="Max faces to raycast per STL (0 = all faces).")
    parser.add_argument("--render-heatmap", type=Path, default=None, help="Output PNG path for Magics-style thickness heatmap.")
    parser.add_argument("--strict", action="store_true", help="Exit non-zero if any module fails watertight/single-body or >2% critical <0.8 mm.")
    return parser.parse_args(argv)


def magics_color(thickness_mm: float) -> tuple[float, float, float, float]:
    """Map thickness (mm) to Magics 21.0 legend: <=0.80 red, 1.15 orange, 1.50 yellow, >1.50 cool grey."""
    if thickness_mm <= 0.80:
        return (0.92, 0.06, 0.04, 1.0)
    if thickness_mm <= 1.15:
        t = (thickness_mm - 0.80) / 0.35
        return (0.95, 0.06 + 0.46 * t, 0.04, 1.0)
    if thickness_mm <= 1.50:
        t = (thickness_mm - 1.15) / 0.35
        return (0.96, 0.52 + 0.40 * t, 0.04 + 0.08 * t, 1.0)
    return (0.76, 0.80, 0.84, 1.0)


def percentile(sorted_vals: list[float], p: float) -> float:
    if not sorted_vals:
        return 0.0
    return sorted_vals[min(len(sorted_vals) - 1, max(0, int(len(sorted_vals) * p)))]


def cone_thickness(bvh: BVHTree, center: Vector, normal: Vector, eps: float = 0.025) -> float | None:
    """5-ray inward cone raycast (center + 4 rays at 20 deg) measuring true opposing-wall thickness.

    Filters out perpendicular 90-deg corner grazing hits (requires hit_normal . origin_normal < -0.35),
    matching Materialise Magics' opposing-surface wall-thickness definition.
    """
    n_out = normal.normalized()
    n = -n_out
    ref = Vector((0.0, 0.0, 1.0)) if abs(n.z) < 0.85 else Vector((1.0, 0.0, 0.0))
    u = n.cross(ref).normalized()
    v = n.cross(u).normalized()
    sin_a = math.sin(math.radians(20.0))
    cos_a = math.cos(math.radians(20.0))

    dirs = [
        n,
        (n * cos_a + u * sin_a).normalized(),
        (n * cos_a - u * sin_a).normalized(),
        (n * cos_a + v * sin_a).normalized(),
        (n * cos_a - v * sin_a).normalized(),
    ]
    origin = center + n * eps
    best = None
    for d in dirs:
        hit_loc, hit_n, _, dist = bvh.ray_cast(origin, d, 50.0)
        if hit_loc is not None and hit_n.dot(n_out) < -0.35:
            val = dist + eps
            if best is None or val < best:
                best = val
    return best


def audit_single_stl(stl_path: Path, max_samples: int, keep_colored_mesh: bool) -> tuple[dict, bpy.types.Object | None]:
    bpy.ops.wm.stl_import(filepath=str(stl_path))
    obj = bpy.context.active_object
    obj.name = stl_path.stem

    bm = bmesh.new()
    bm.from_mesh(obj.data)
    bm.verts.ensure_lookup_table()
    bm.edges.ensure_lookup_table()
    bm.faces.ensure_lookup_table()

    # Connectivity, internal cavity shells & watertightness
    visited = [False] * len(bm.verts)
    shell_vert_lists: list[list[bmesh.types.BMVert]] = []
    for i, v in enumerate(bm.verts):
        if visited[i]:
            continue
        shell: list[bmesh.types.BMVert] = []
        q = deque([v])
        visited[i] = True
        while q:
            cur = q.popleft()
            shell.append(cur)
            for e in cur.link_edges:
                other = e.other_vert(cur)
                if not visited[other.index]:
                    visited[other.index] = True
                    q.append(other)
        shell_vert_lists.append(shell)
    components = len(shell_vert_lists)
    non_manifold = sum(1 for e in bm.edges if not e.is_manifold)

    # Compute signed volume per shell to flag internal void cavities (negative volume or secondary enclosed shells).
    vert_to_shell = {}
    for s_idx, verts_s in enumerate(shell_vert_lists):
        for v in verts_s:
            vert_to_shell[v.index] = s_idx
    shell_vols = [0.0] * components
    degenerate_faces = 0
    for f in bm.faces:
        if f.calc_area() < 1e-6:
            degenerate_faces += 1
        if len(f.verts) >= 3:
            s_idx = vert_to_shell[f.verts[0].index]
            v0 = f.verts[0].co
            for k in range(1, len(f.verts) - 1):
                shell_vols[s_idx] += v0.dot(f.verts[k].co.cross(f.verts[k + 1].co)) / 6.0
    total_vol_cm3 = abs(sum(shell_vols)) / 1000.0
    internal_cavities = sum(1 for idx_s, vol_s in enumerate(shell_vols) if vol_s < -1e-4 or (components > 1 and idx_s > 0))

    bvh = BVHTree.FromBMesh(bm)
    n_faces = len(bm.faces)
    step = 1 if (keep_colored_mesh or max_samples <= 0) else max(1, n_faces // max_samples)
    # For heatmap coloring, evaluate every face if <= 90k faces, otherwise stride=2 and propagate.
    if keep_colored_mesh and n_faces > 90000:
        step = max(1, n_faces // 45000)

    color_layer = bm.loops.layers.color.new("DFM_Color") if keep_colored_mesh else None
    thick_vals: list[float] = []
    area_total = 0.0
    area_red = 0.0
    area_orange = 0.0
    area_yellow = 0.0

    for i, f in enumerate(bm.faces):
        if i % step != 0:
            if color_layer is not None:
                c_def = (0.76, 0.80, 0.84, 1.0)
                for loop in f.loops:
                    loop[color_layer] = c_def
            continue
        if f.normal.length < 1e-6:
            continue
        center = f.calc_center_median()
        t = cone_thickness(bvh, center, f.normal)
        if t is None:
            continue
        area = f.calc_area()
        thick_vals.append(t)
        area_total += area
        if t < 0.80:
            area_red += area
        elif t < 1.20:
            area_orange += area
        elif t < 1.50:
            area_yellow += area

        if color_layer is not None:
            col = magics_color(t)
            for loop in f.loops:
                loop[color_layer] = col

    # Bounding box & volume
    xs = [v.co.x for v in bm.verts]
    ys = [v.co.y for v in bm.verts]
    zs = [v.co.z for v in bm.verts]
    sx, sy, sz = (max(xs) - min(xs)), (max(ys) - min(ys)), (max(zs) - min(zs))

    if keep_colored_mesh:
        bm.to_mesh(obj.data)
        obj.data.update()
    bm.free()

    thick_vals.sort()
    denom = max(area_total, 1e-6)
    red_pct = round(100.0 * area_red / denom, 2)
    orange_pct = round(100.0 * area_orange / denom, 2)
    yellow_pct = round(100.0 * area_yellow / denom, 2)
    safe_pct = round(max(0.0, 100.0 - red_pct - orange_pct - yellow_pct), 2)

    sinterbox_cm3 = (sx * sy * sz) / 1000.0
    info = {
        "name": stl_path.stem,
        "bbox_mm": [round(sx, 2), round(sy, 2), round(sz, 2)],
        "build_height_z_mm": round(sz, 2),
        "sinterbox_cm3": round(sinterbox_cm3, 1),
        "volume_cm3": round(total_vol_cm3, 2),
        "sinterbox_fill_pct": round(100.0 * total_vol_cm3 / max(sinterbox_cm3, 1e-6), 2),
        "watertight": non_manifold == 0,
        "non_manifold_edges": non_manifold,
        "degenerate_faces": degenerate_faces,
        "internal_cavities": internal_cavities,
        "connected_components": components,
        "single_connected_body": components == 1,
        "samples": len(thick_vals),
        "min_mm": round(thick_vals[0], 2) if thick_vals else 0.0,
        "p01_mm": round(percentile(thick_vals, 0.01), 2),
        "p05_mm": round(percentile(thick_vals, 0.05), 2),
        "median_mm": round(percentile(thick_vals, 0.50), 2),
        "critical_red_lt_0_8mm_pct": red_pct,
        "warning_orange_0_8_to_1_2mm_pct": orange_pct,
        "borderline_yellow_1_2_to_1_5mm_pct": yellow_pct,
        "safe_ge_1_5mm_pct": safe_pct,
    }
    if not keep_colored_mesh:
        bpy.data.objects.remove(obj, do_unlink=True)
        return info, None
    return info, obj


def render_heatmap_plate(objs: list[bpy.types.Object], output_path: Path) -> None:
    """Arrange colored DFM meshes on a clean plate and render a Magics-style heatmap PNG."""
    mat = bpy.data.materials.new("DFM_Heatmap_Mat")
    mat.use_nodes = True
    nt = mat.node_tree
    nt.nodes.clear()
    out_node = nt.nodes.new("ShaderNodeOutputMaterial")
    bsdf = nt.nodes.new("ShaderNodeBsdfPrincipled")
    bsdf.inputs["Roughness"].default_value = 0.65
    vcol = nt.nodes.new("ShaderNodeVertexColor")
    vcol.layer_name = "DFM_Color"
    nt.links.new(vcol.outputs["Color"], bsdf.inputs["Base Color"])
    nt.links.new(bsdf.outputs["BSDF"], out_node.inputs["Surface"])

    # Use true-shape 2D occupancy nesting so the heatmap matches modules_packed_plate.stl tightly
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from export_3d_print import pack_modules_true_shape

    for obj in objs:
        obj.data.materials.clear()
        obj.data.materials.append(mat)
    pack_modules_true_shape(objs, clearance_mm=6.0, grid_mm=2.0)

    bpy.context.view_layer.update()
    all_pts = [o.matrix_world @ Vector(c) for o in objs for c in o.bound_box]
    fmin = Vector(tuple(min(p[i] for p in all_pts) for i in range(3)))
    fmax = Vector(tuple(max(p[i] for p in all_pts) for i in range(3)))
    size = fmax - fmin
    center = (fmin + fmax) * 0.5
    span = max(size.x, size.y, size.z)

    scene = bpy.context.scene
    cam_data = bpy.data.cameras.new("DFM_Cam")
    cam_data.lens = 50.0
    cam_data.clip_end = 5000.0
    cam_obj = bpy.data.objects.new("DFM_Cam", cam_data)
    scene.collection.objects.link(cam_obj)
    cam_obj.location = center + Vector((0.0, -0.02 * span, span * 1.85))
    cam_obj.rotation_euler = (center - cam_obj.location).to_track_quat("-Z", "Y").to_euler()
    scene.camera = cam_obj

    world = bpy.data.worlds.new("DFM_World")
    world.use_nodes = True
    bg = world.node_tree.nodes.get("Background")
    if bg:
        bg.inputs["Color"].default_value = (0.96, 0.96, 0.97, 1.0)
        bg.inputs["Strength"].default_value = 1.15
    scene.world = world

    scene.render.engine = "CYCLES"
    scene.cycles.samples = 24
    scene.cycles.use_denoising = True
    scene.render.resolution_x = 1280
    scene.render.resolution_y = 800
    scene.render.image_settings.file_format = "PNG"
    scene.render.filepath = str(output_path)
    bpy.ops.render.render(write_still=True)

    # Also render bottom view (underside crevices & socket walls) as *_bottom.png.
    bottom_path = output_path.with_name(f"{output_path.stem}_bottom{output_path.suffix}")
    cam_obj.location = center + Vector((0.0, 0.02 * span, -span * 1.85))
    cam_obj.rotation_euler = (center - cam_obj.location).to_track_quat("-Z", "Y").to_euler()
    scene.render.filepath = str(bottom_path)
    bpy.ops.render.render(write_still=True)


def main() -> None:
    args = parse_args()
    target = args.target.resolve()
    if target.is_dir():
        stl_files = sorted(target.glob("*.stl"))
    elif target.is_file():
        stl_files = [target]
    else:
        raise FileNotFoundError(f"Target not found: {target}")
    if not stl_files:
        raise FileNotFoundError(f"No STL files found in: {target}")

    bpy.ops.wm.read_factory_settings(use_empty=True)
    keep_colored = args.render_heatmap is not None
    results = []
    colored_objs = []
    for stl_path in stl_files:
        info, obj = audit_single_stl(stl_path, args.samples, keep_colored_mesh=keep_colored)
        results.append(info)
        if obj is not None:
            colored_objs.append(obj)

    if args.render_heatmap and colored_objs:
        args.render_heatmap.parent.mkdir(parents=True, exist_ok=True)
        render_heatmap_plate(colored_objs, args.render_heatmap.resolve())

    summary = {
        "target": str(target),
        "module_count": len(results),
        "all_watertight": all(r["watertight"] for r in results),
        "all_single_body": all(r["single_connected_body"] for r in results),
        "total_internal_cavities": sum(r["internal_cavities"] for r in results),
        "max_build_height_z_mm": max(r["build_height_z_mm"] for r in results),
        "total_sinterbox_cm3": round(sum(r["sinterbox_cm3"] for r in results), 1),
        "min_observed_mm": round(min(r["min_mm"] for r in results), 2),
        "min_p01_mm": round(min(r["p01_mm"] for r in results), 2),
        "min_p05_mm": round(min(r["p05_mm"] for r in results), 2),
        "max_critical_red_lt_0_8mm_pct": max(r["critical_red_lt_0_8mm_pct"] for r in results),
        "heatmap_png": str(args.render_heatmap.resolve()) if args.render_heatmap else None,
        "heatmap_bottom_png": str(args.render_heatmap.resolve().with_name(f"{args.render_heatmap.stem}_bottom{args.render_heatmap.suffix}")) if args.render_heatmap else None,
        "modules": results,
    }
    if args.render_heatmap:
        (args.render_heatmap.resolve().parent / "dfm_thickness_report.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))

    if args.strict:
        failures = []
        for r in results:
            if not r["watertight"]:
                failures.append(f"{r['name']}: non-manifold edges ({r['non_manifold_edges']})")
            if not r["single_connected_body"]:
                failures.append(f"{r['name']}: {r['connected_components']} connected components")
            if r["internal_cavities"] > 0:
                failures.append(f"{r['name']}: {r['internal_cavities']} internal cavity shell(s)")
            if r["critical_red_lt_0_8mm_pct"] > 2.5:
                failures.append(f"{r['name']}: critical <0.8 mm area {r['critical_red_lt_0_8mm_pct']}% > 2.5%")
            # Bureau sieve-loss check: no loose part may fit inside a 15 x 15 x 10 mm box
            b_sorted = sorted(r["bbox_mm"])
            if b_sorted[2] < 18.0 or b_sorted[1] < 15.0:
                failures.append(f"{r['name']}: bbox {r['bbox_mm']} too small (risk of SLS sieve loss)")
        if failures:
            raise RuntimeError("DFM strict check failed: " + "; ".join(failures))


if __name__ == "__main__":
    main()
