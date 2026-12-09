#!/usr/bin/env python3
"""Export split 3D-printable kits from the v2 Complete Central Dogma Knolling Plaque.

Reads ``outputs/print/v2_sculpture/knolling_complete/knolling_complete_sculpture.blend``
(read-only) and produces two printer-friendly split kits:

1. ``knolling_modular_kit/`` (mid-size MSLA / FDM / multi-color painting):
   - ``01_knolling_base_board_with_sockets.stl``: 196 x 196 mm board + nucleic acids + 22 drop-in sockets
   - ``02_knolling_22_complexes_sprue.stl``: all 22 protein/RNA complexes on one break-away sprue plate
   - ``modular_kit_report.json``

2. ``knolling_small_printer_kit/`` (compact resin/FDM beds, <= 105 x 110 mm board tiles):
   - ``01a_board_bottom_left_dna.stl``       (DNA quadrant + dovetail tab)
   - ``01b_board_top_left_rna.stl``          (pre-mRNA + mature mRNA quadrant + dovetail tab)
   - ``01c_board_bottom_right_dna_sockets.stl`` (DNA-side sockets quadrant)
   - ``01d_board_top_right_rna_sockets.stl``    (RNA-side sockets quadrant)
   - ``02a_sprue_large_9_complexes.stl``     (9 largest complexes on compact sprue)
   - ``02b_sprue_small_13_complexes.stl``    (13 smaller complexes on compact sprue)
   - ``small_printer_kit_report.json``

Run in background Blender:
    blender --background outputs/print/v2_sculpture/knolling_complete/knolling_complete_sculpture.blend \\
        --factory-startup --python-exit-code 1 \\
        --python src/printing/v2_sculpture/export_knolling_split_kits.py -- --kit all
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import bmesh
import bpy
from mathutils import Matrix, Vector

_V2_DIR = Path(__file__).resolve().parent
_SRC_DIR = _V2_DIR.parents[1]
for _p in (str(_SRC_DIR), str(_V2_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import common  # noqa: E402
import scale_sculpture_core as core  # noqa: E402

ROOT = common.REPO_ROOT
DEFAULT_OUT_BASE = ROOT / "outputs" / "print" / "v2_sculpture"

COMPLEX_PREFIXES: tuple[str, ...] = (
    "KF_actin",
    "KF_tf1",
    "KF_tf3",
    "KF_tf4",
    "KF_1VOL",
    "KF_5YEL",
    "KF_p53",
    "KF_cas9",
    "KF_nucleosome",
    "KF_6LTJ",
    "KF_pol2",
    "KF_ms2",
    "KF_1H2V",
    "KF_5YZG",
    "KF_hur",
    "KF_pumilio",
    "KF_pabp",
    "KF_argonaute",
    "KF_mcherry",
    "KF_trna",
    "KF_ribosome",
    "KF_7LUM",
)

BOARD_SPLIT_X = 0.0
BOARD_SPLIT_Y = -8.2
BOARD_TOP_Z = 5.0
SOCKET_FLOOR_Z = 2.2


def _parse_args() -> argparse.Namespace:
    argv = sys.argv[sys.argv.index("--") + 1 :] if "--" in sys.argv else []
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--kit",
        choices=["all", "modular", "small"],
        default="all",
        help="Which split kit(s) to export (default: all).",
    )
    parser.add_argument(
        "--output-base",
        type=Path,
        default=DEFAULT_OUT_BASE,
        help="Base v2 output directory containing knolling_modular_kit/ and knolling_small_printer_kit/.",
    )
    parser.add_argument(
        "--socket-clearance-mm",
        type=float,
        default=0.22,
        help="Radial XY clearance (mm) added to each recessed socket (default: 0.22).",
    )
    parser.add_argument(
        "--joint-clearance-mm",
        type=float,
        default=0.20,
        help="Clearance (mm) for quadrant dovetail alignment tabs (default: 0.20).",
    )
    parser.add_argument(
        "--voxel-mm",
        type=float,
        default=0.25,
        help="Voxel remesh size (mm) for watertight boolean unions/differences (default: 0.25).",
    )
    return parser.parse_args(argv)


def _dup_world_mesh(obj: bpy.types.Object, name: str) -> bpy.types.Object:
    """Duplicate a mesh object with world transform baked into its vertices."""
    me = obj.data.copy()
    me.transform(obj.matrix_world)
    dup = bpy.data.objects.new(name, me)
    bpy.context.scene.collection.objects.link(dup)
    return dup


def _join_meshes(objs: list[bpy.types.Object], name: str) -> bpy.types.Object:
    bpy.ops.object.select_all(action="DESELECT")
    for o in objs:
        o.select_set(True)
    bpy.context.view_layer.objects.active = objs[0]
    if len(objs) > 1:
        bpy.ops.object.join()
    joined = bpy.context.view_layer.objects.active
    joined.name = name
    return joined


def _world_bbox(obj: bpy.types.Object) -> tuple[Vector, Vector]:
    pts = [obj.matrix_world @ Vector(c) for c in obj.bound_box]
    mn = Vector((min(p.x for p in pts), min(p.y for p in pts), min(p.z for p in pts)))
    mx = Vector((max(p.x for p in pts), max(p.y for p in pts), max(p.z for p in pts)))
    return mn, mx


def _clip_mesh_above_z(obj: bpy.types.Object, z_min: float) -> None:
    """Clip a mesh cleanly with a horizontal plane at Z = z_min and cap the flat bottom."""
    bm = bmesh.new()
    bm.from_mesh(obj.data)
    geom = bm.verts[:] + bm.edges[:] + bm.faces[:]
    bmesh.ops.bisect_plane(
        bm,
        geom=geom,
        plane_co=(0.0, 0.0, z_min),
        plane_no=(0.0, 0.0, 1.0),
        clear_inner=True,
        clear_outer=False,
    )
    boundary = [e for e in bm.edges if e.is_boundary]
    if boundary:
        bmesh.ops.holes_fill(bm, edges=boundary, sides=0)
    bmesh.ops.recalc_face_normals(bm, faces=bm.faces[:])
    bm.to_mesh(obj.data)
    bm.free()
    obj.data.update()


def _create_box(name: str, mn: tuple[float, float, float], mx: tuple[float, float, float]) -> bpy.types.Object:
    me = bpy.data.meshes.new(name)
    bm = bmesh.new()
    cx = 0.5 * (mn[0] + mx[0])
    cy = 0.5 * (mn[1] + mx[1])
    cz = 0.5 * (mn[2] + mx[2])
    sx = max(0.01, mx[0] - mn[0])
    sy = max(0.01, mx[1] - mn[1])
    sz = max(0.01, mx[2] - mn[2])
    bmesh.ops.create_cube(bm, size=1.0, matrix=Matrix.Translation((cx, cy, cz)) @ Matrix.Diagonal((sx, sy, sz, 1.0)))
    bm.to_mesh(me)
    bm.free()
    obj = bpy.data.objects.new(name, me)
    bpy.context.scene.collection.objects.link(obj)
    return obj


def _create_dovetail_tab(
    name: str,
    center: tuple[float, float, float],
    axis: str,
    direction: float,
    depth: float = 4.6,
    neck_w: float = 10.0,
    head_w: float = 14.0,
    height: float = 5.0,
    inflate: float = 0.0,
) -> bpy.types.Object:
    """Create an extruded trapezoidal dovetail prism along +X/-X or +Y/-Y."""
    d = depth + inflate
    n2 = 0.5 * neck_w + inflate
    h2 = 0.5 * head_w + inflate
    z0 = center[2] - 0.5 * height - inflate
    z1 = center[2] + 0.5 * height + inflate
    cx, cy = center[0], center[1]

    if axis == "X":
        # Extends from x = cx in `direction` (+1 or -1)
        x0 = cx - direction * (0.6 + inflate)
        x1 = cx + direction * d
        base_2d = [(x0, cy - n2), (x1, cy - h2), (x1, cy + h2), (x0, cy + n2)]
    else:
        y0 = cy - direction * (0.6 + inflate)
        y1 = cy + direction * d
        base_2d = [(cx - n2, y0), (cx - h2, y1), (cx + h2, y1), (cx + n2, y0)]

    bm = bmesh.new()
    bot = [bm.verts.new((x, y, z0)) for x, y in base_2d]
    top = [bm.verts.new((x, y, z1)) for x, y in base_2d]
    bm.faces.new(bot[::-1])
    bm.faces.new(top)
    for i in range(4):
        j = (i + 1) % 4
        bm.faces.new([bot[i], bot[j], top[j], top[i]])
    bmesh.ops.recalc_face_normals(bm, faces=bm.faces[:])
    me = bpy.data.meshes.new(name)
    bm.to_mesh(me)
    bm.free()
    obj = bpy.data.objects.new(name, me)
    bpy.context.scene.collection.objects.link(obj)
    return obj


def _apply_boolean(target: bpy.types.Object, cutter: bpy.types.Object, operation: str) -> None:
    mod = target.modifiers.new(name=f"Bool_{operation}", type="BOOLEAN")
    mod.operation = operation
    mod.solver = "EXACT"
    mod.object = cutter
    bpy.ops.object.select_all(action="DESELECT")
    target.select_set(True)
    bpy.context.view_layer.objects.active = target
    bpy.ops.object.modifier_apply(modifier=mod.name)


def _remesh_and_decimate_export(
    obj: bpy.types.Object,
    stl_path: Path,
    voxel_mm: float,
    target_tris: int,
) -> dict:
    """Voxel-remesh for guaranteed watertightness, decimate to target_tris, and export binary STL."""
    bpy.ops.object.select_all(action="DESELECT")
    obj.select_set(True)
    bpy.context.view_layer.objects.active = obj

    if voxel_mm > 0.0:
        rem = obj.modifiers.new(name="WatertightRemesh", type="REMESH")
        rem.mode = "VOXEL"
        rem.voxel_size = voxel_mm
        rem.adaptivity = 0.0
        rem.use_smooth_shade = False
        bpy.ops.object.modifier_apply(modifier=rem.name)

    tri = obj.modifiers.new(name="Triangulate", type="TRIANGULATE")
    bpy.ops.object.modifier_apply(modifier=tri.name)

    cur_tris = len(obj.data.polygons)
    if target_tris > 0 and cur_tris > target_tris:
        dec = obj.modifiers.new(name="Decimate", type="DECIMATE")
        dec.ratio = max(0.05, float(target_tris) / float(cur_tris))
        dec.use_collapse_triangulate = True
        bpy.ops.object.modifier_apply(modifier=dec.name)

    bm = bmesh.new()
    bm.from_mesh(obj.data)
    bmesh.ops.recalc_face_normals(bm, faces=bm.faces[:])
    non_manifold = sum(1 for e in bm.edges if not e.is_manifold)
    volume_cm3 = abs(bm.calc_volume()) / 1000.0
    bm.to_mesh(obj.data)
    bm.free()
    obj.data.update()

    stl_path.parent.mkdir(parents=True, exist_ok=True)
    bpy.ops.object.select_all(action="DESELECT")
    obj.select_set(True)
    bpy.context.view_layer.objects.active = obj
    bpy.ops.wm.stl_export(filepath=str(stl_path), export_selected_objects=True, ascii_format=False)

    mn, mx = _world_bbox(obj)
    return {
        "stl": str(stl_path),
        "tris": len(obj.data.polygons),
        "size_mib": round(stl_path.stat().st_size / (1024 * 1024), 2),
        "bbox_mm": [round(mx.x - mn.x, 2), round(mx.y - mn.y, 2), round(mx.z - mn.z, 2)],
        "volume_cm3": round(volume_cm3, 2),
        "watertight": non_manifold == 0,
        "non_manifold_edges": non_manifold,
    }


def _collect_source_groups() -> tuple[list[bpy.types.Object], dict[str, list[bpy.types.Object]]]:
    col = bpy.data.collections.get("KnollingCompletePlaque")
    if col is None:
        raise RuntimeError("Collection 'KnollingCompletePlaque' not found in blend file.")

    board_objs: list[bpy.types.Object] = []
    complex_groups: dict[str, list[bpy.types.Object]] = {p: [] for p in COMPLEX_PREFIXES}

    for obj in col.objects:
        if obj.type != "MESH":
            continue
        matched = False
        for prefix in COMPLEX_PREFIXES:
            if obj.name.startswith(prefix):
                complex_groups[prefix].append(obj)
                matched = True
                break
        if not matched:
            board_objs.append(obj)

    missing = [p for p, objs in complex_groups.items() if not objs]
    if missing:
        raise RuntimeError(f"Missing expected complex objects in plaque blend: {missing}")
    return board_objs, complex_groups


def _build_socketed_board(
    board_objs: list[bpy.types.Object],
    complex_groups: dict[str, list[bpy.types.Object]],
    socket_clearance_mm: float,
    voxel_mm: float,
) -> tuple[bpy.types.Object, list[bpy.types.Object]]:
    """Build the unified base board with 22 recessed sockets and return clipped complex meshes."""
    board_dups = [_dup_world_mesh(o, f"_tmp_board_{i}") for i, o in enumerate(board_objs)]
    board = _join_meshes(board_dups, "Knolling_Board_Raw")

    # Voxel-union board + nucleic acids + scale bar first for clean boolean subtraction.
    bpy.ops.object.select_all(action="DESELECT")
    board.select_set(True)
    bpy.context.view_layer.objects.active = board
    rem = board.modifiers.new(name="UnionBoard", type="REMESH")
    rem.mode = "VOXEL"
    rem.voxel_size = voxel_mm
    bpy.ops.object.modifier_apply(modifier=rem.name)

    clipped_complexes: list[bpy.types.Object] = []
    cutters: list[bpy.types.Object] = []

    for prefix, objs in complex_groups.items():
        dups = [_dup_world_mesh(o, f"_tmp_{prefix}_{i}") for i, o in enumerate(objs)]
        comp = _join_meshes(dups, f"Comp_{prefix}")
        _clip_mesh_above_z(comp, SOCKET_FLOOR_Z)
        clipped_complexes.append(comp)

        # Build cylindrical/footprint socket cutter with radial clearance.
        mn, mx = _world_bbox(comp)
        cutter = comp.copy()
        cutter.data = comp.data.copy()
        cutter.name = f"_cutter_{prefix}"
        bpy.context.scene.collection.objects.link(cutter)

        cx = 0.5 * (mn.x + mx.x)
        cy = 0.5 * (mn.y + mx.y)
        sx = max(1.0, mx.x - mn.x)
        sy = max(1.0, mx.y - mn.y)
        scale_x = (sx + 2.0 * socket_clearance_mm) / sx
        scale_y = (sy + 2.0 * socket_clearance_mm) / sy
        mat_scale = (
            Matrix.Translation((cx, cy, 0.0))
            @ Matrix.Diagonal((scale_x, scale_y, 1.0, 1.0))
            @ Matrix.Translation((-cx, -cy, 0.0))
        )
        cutter.data.transform(mat_scale)
        # Ensure socket cuts cleanly from SOCKET_FLOOR_Z - 0.15 up through BOARD_TOP_Z + 1.0
        cut_box = _create_box(
            f"_cbox_{prefix}",
            (mn.x - socket_clearance_mm, mn.y - socket_clearance_mm, SOCKET_FLOOR_Z - 0.15),
            (mx.x + socket_clearance_mm, mx.y + socket_clearance_mm, BOARD_TOP_Z + 1.5),
        )
        _apply_boolean(cutter, cut_box, "INTERSECT")
        bpy.data.objects.remove(cut_box, do_unlink=True)
        cutters.append(cutter)

    all_cutters = _join_meshes(cutters, "_All_Socket_Cutters")
    _apply_boolean(board, all_cutters, "DIFFERENCE")
    bpy.data.objects.remove(all_cutters, do_unlink=True)
    return board, clipped_complexes


def _pack_complexes_on_sprue(
    complexes: list[bpy.types.Object],
    name: str,
    max_row_width: float = 165.0,
    gap_mm: float = 3.5,
) -> bpy.types.Object:
    """Arrange clipped complexes in neat rows on a 2.4 mm break-away sprue runner frame."""
    placed: list[bpy.types.Object] = []
    bar_objs: list[bpy.types.Object] = []

    # Sort descending by XY footprint area for compact packing.
    items = []
    for comp in complexes:
        mn, mx = _world_bbox(comp)
        dx, dy = mx.x - mn.x, mx.y - mn.y
        items.append((dx * dy, dx, dy, mn, comp))
    items.sort(key=lambda t: t[0], reverse=True)

    cur_x = 0.0
    cur_y = 0.0
    row_h = 0.0
    row_centers: list[tuple[float, float, float]] = []

    for idx, (_, dx, dy, mn, comp) in enumerate(items):
        if cur_x > 0.0 and cur_x + dx > max_row_width:
            # Close out previous row runner bar
            bar_objs.append(_create_box(f"_runner_row_{idx}", (-3.0, cur_y - 1.2, 0.0), (cur_x - gap_mm + 3.0, cur_y + 1.2, 2.4)))
            cur_x = 0.0
            cur_y += row_h + gap_mm + 3.5
            row_h = 0.0

        dup = comp.copy()
        dup.data = comp.data.copy()
        dup.name = f"_sprue_{comp.name}"
        bpy.context.scene.collection.objects.link(dup)

        shift = Vector((cur_x - mn.x, cur_y + 2.5 - mn.y, -mn.z))
        dup.data.transform(Matrix.Translation(shift))
        placed.append(dup)

        # Short break-away gate from row runner at y = cur_y into complex base
        cx = cur_x + 0.5 * dx
        bar_objs.append(_create_box(f"_gate_{idx}", (cx - 0.8, cur_y, 0.0), (cx + 0.8, cur_y + 3.8, 1.8)))
        row_centers.append((cur_x, cur_y, dx))

        cur_x += dx + gap_mm
        row_h = max(row_h, dy)

    # Final row runner + left spine connecting all rows
    if row_centers:
        bar_objs.append(_create_box("_runner_last", (-3.0, cur_y - 1.2, 0.0), (cur_x - gap_mm + 3.0, cur_y + 1.2, 2.4)))
        bar_objs.append(_create_box("_runner_spine", (-3.0, -1.2, 0.0), (-0.6, cur_y + 1.2, 2.4)))

    return _join_meshes(placed + bar_objs, name)


def _export_quadrant_boards(
    board: bpy.types.Object,
    out_dir: Path,
    joint_clearance_mm: float,
    voxel_mm: float,
) -> dict[str, dict]:
    """Split the socketed board into 4 interlocking quadrants with dovetail tabs."""
    sx, sy = BOARD_SPLIT_X, BOARD_SPLIT_Y
    quads = [
        ("01a_board_bottom_left_dna.stl", (-102.0, -102.0, -2.0), (sx, sy, 15.0), "BL", 250_000),
        ("01b_board_top_left_rna.stl", (-102.0, sy, -2.0), (sx, 102.0, 15.0), "TL", 120_000),
        ("01c_board_bottom_right_dna_sockets.stl", (sx, -102.0, -2.0), (102.0, sy, 15.0), "BR", 60_000),
        ("01d_board_top_right_rna_sockets.stl", (sx, sy, -2.0), (102.0, 102.0, 15.0), "TR", 60_000),
    ]

    # Keyed dovetail tabs along X = 0 (left -> right) and Y = -8.2 (bottom -> top)
    tab_specs = [
        ("X", +1.0, (sx, -55.0, 2.5), "BL", "BR"),
        ("X", +1.0, (sx, 45.0, 2.5), "TL", "TR"),
        ("Y", +1.0, (-49.0, sy, 2.5), "BL", "TL"),
        ("Y", +1.0, (49.0, sy, 2.5), "BR", "TR"),
    ]

    reports: dict[str, dict] = {}
    for filename, mn, mx, code, target_tris in quads:
        q = board.copy()
        q.data = board.data.copy()
        q.name = f"Quad_{code}"
        bpy.context.scene.collection.objects.link(q)

        box = _create_box(f"_qbox_{code}", mn, mx)
        _apply_boolean(q, box, "INTERSECT")
        bpy.data.objects.remove(box, do_unlink=True)

        # Add male tabs owned by this quadrant, subtract female sockets from neighbor tabs
        for idx, (axis, direction, center, owner, receiver) in enumerate(tab_specs):
            if code == owner:
                tab = _create_dovetail_tab(f"_tab_m_{code}_{idx}", center, axis, direction, inflate=0.0)
                _apply_boolean(q, tab, "UNION")
                bpy.data.objects.remove(tab, do_unlink=True)
            elif code == receiver:
                sock = _create_dovetail_tab(
                    f"_tab_f_{code}_{idx}", center, axis, direction, inflate=joint_clearance_mm
                )
                _apply_boolean(q, sock, "DIFFERENCE")
                bpy.data.objects.remove(sock, do_unlink=True)

        reports[filename] = _remesh_and_decimate_export(q, out_dir / filename, voxel_mm=voxel_mm, target_tris=target_tris)
        bpy.data.objects.remove(q, do_unlink=True)

    return reports


def main() -> None:
    args = _parse_args()
    out_base = args.output_base.resolve()
    board_objs, complex_groups = _collect_source_groups()
    board, clipped_complexes = _build_socketed_board(
        board_objs,
        complex_groups,
        socket_clearance_mm=args.socket_clearance_mm,
        voxel_mm=args.voxel_mm,
    )

    if args.kit in ("all", "modular"):
        mod_dir = out_base / "knolling_modular_kit"
        mod_dir.mkdir(parents=True, exist_ok=True)
        board_copy = board.copy()
        board_copy.data = board.data.copy()
        bpy.context.scene.collection.objects.link(board_copy)
        part1 = _remesh_and_decimate_export(
            board_copy,
            mod_dir / "01_knolling_base_board_with_sockets.stl",
            voxel_mm=args.voxel_mm,
            target_tris=550_000,
        )
        part1["sockets_count"] = len(clipped_complexes)
        part1["socket_clearance_mm"] = args.socket_clearance_mm
        bpy.data.objects.remove(board_copy, do_unlink=True)

        sprue_all = _pack_complexes_on_sprue(clipped_complexes, "Sprue_All_22", max_row_width=170.0)
        part2 = _remesh_and_decimate_export(
            sprue_all,
            mod_dir / "02_knolling_22_complexes_sprue.stl",
            voxel_mm=args.voxel_mm,
            target_tris=700_000,
        )
        part2["complexes_count"] = len(clipped_complexes)
        bpy.data.objects.remove(sprue_all, do_unlink=True)

        report = {"part_1_board": part1, "part_2_sprue": part2}
        (mod_dir / "modular_kit_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
        print(f"MODULAR_KIT_EXPORTED -> {mod_dir}", flush=True)

    if args.kit in ("all", "small"):
        small_dir = out_base / "knolling_small_printer_kit"
        small_dir.mkdir(parents=True, exist_ok=True)
        quad_reports = _export_quadrant_boards(
            board,
            small_dir,
            joint_clearance_mm=args.joint_clearance_mm,
            voxel_mm=args.voxel_mm,
        )

        # Split 22 complexes into 9 largest + 13 smaller by XY footprint area
        ranked = sorted(
            clipped_complexes,
            key=lambda o: (lambda bb: (bb[1].x - bb[0].x) * (bb[1].y - bb[0].y))(_world_bbox(o)),
            reverse=True,
        )
        large_9 = ranked[:9]
        small_13 = ranked[9:]

        sprue_l = _pack_complexes_on_sprue(large_9, "Sprue_Large_9", max_row_width=162.0)
        rep_l = _remesh_and_decimate_export(
            sprue_l,
            small_dir / "02a_sprue_large_9_complexes.stl",
            voxel_mm=args.voxel_mm,
            target_tris=420_000,
        )
        rep_l["complexes_count"] = len(large_9)
        bpy.data.objects.remove(sprue_l, do_unlink=True)

        sprue_s = _pack_complexes_on_sprue(small_13, "Sprue_Small_13", max_row_width=160.0)
        rep_s = _remesh_and_decimate_export(
            sprue_s,
            small_dir / "02b_sprue_small_13_complexes.stl",
            voxel_mm=args.voxel_mm,
            target_tris=320_000,
        )
        rep_s["complexes_count"] = len(small_13)
        bpy.data.objects.remove(sprue_s, do_unlink=True)

        small_report = {
            "board_quadrants": quad_reports,
            "sprue_large_9": rep_l,
            "sprue_small_13": rep_s,
            "joint_clearance_mm": args.joint_clearance_mm,
            "socket_clearance_mm": args.socket_clearance_mm,
        }
        (small_dir / "small_printer_kit_report.json").write_text(json.dumps(small_report, indent=2), encoding="utf-8")
        print(f"SMALL_PRINTER_KIT_EXPORTED -> {small_dir}", flush=True)


if __name__ == "__main__":
    main()
