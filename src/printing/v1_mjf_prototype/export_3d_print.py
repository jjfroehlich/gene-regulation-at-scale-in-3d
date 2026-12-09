#!/usr/bin/env python3
"""Generate a modular, Magics-DFM-clean 3D-printable sculpture kit for SLS / MJF PA12 or Tough SLA.

Opens ``outputs/canonical/gene_expression_surface_style.blend`` read-only and writes
print-engineered modular STLs + assembled preview under ``outputs/print/`` without
modifying the canonical scene.

Key engineering features (exact ``1 nm = 1 mm`` = 2.5x canonical scale):
- Morphological protein smoothing (dilate -> voxel remesh -> Laplacian smooth -> erode)
  eliminates sub-0.8 mm cryo-EM fins that trigger Materialise Magics red flags.
- 6 compact, flat-oriented modules connected by non-rotating keyed D-profile peg-and-socket
  joints (0.15 mm radial clearance, 0.4 mm lead-in chamfer). All female sockets sit inside
  thick solid bodies (Pol II, 80S Ribosome, DNA bosses) so socket walls stay >= 1.8 mm.
- Auto-orients every module flat on the print bed (PCA for curved strands), cutting max
  build Z-height from 170 mm to ~34 mm and sinterbox volume by >80%.

Run in background Blender:
    blender --background outputs/canonical/gene_expression_surface_style.blend \
        --factory-startup --python-exit-code 1 --python src/printing/v1_mjf_prototype/export_3d_print.py -- --render-preview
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
import numpy as np
from mathutils import Matrix, Vector

ROOT = Path(__file__).resolve().parents[3]
OUTPUT_DIR = ROOT / "outputs" / "print" / "v1_mjf_prototype"
EXCLUDED_COLLECTIONS = {"Labels", "Scale bars", "Detail context"}
DNA_BASE_TOKENS = (
    "dna b-form",
    "nucleosome",
    "cas9",
    "p53",
    "transcription factor",
    "rna polymerase ii",
)
SMOOTH_PROTEIN_TOKENS = (
    "nucleosome",
    "cas9",
    "p53",
    "transcription factor",
    "rna polymerase ii",
    "ribosome",
    "standalone trna",
    "argonaute",
    "poly(a)-binding",
    "hur-like",
    "pumilio",
    "ms2 coat",
    "mcherry",
    "actin protein",
)


def parse_args() -> argparse.Namespace:
    argv = sys.argv[sys.argv.index("--") + 1 :] if "--" in sys.argv else []
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scale", type=float, default=2.5, help="Uniform print scale multiplier (default: 2.5x = 1 nm : 1 mm).")
    parser.add_argument("--upper-rotation-deg", type=float, default=None, help="Manual Z-rotation (deg) around Pol II; auto-optimized if omitted.")
    parser.add_argument("--flat-cut-mm", type=float, default=0.85, help="Flatten DNA base underside below this height onto z=0.")
    parser.add_argument("--joint-clearance-mm", type=float, default=0.15, help="Radial clearance (mm) for vertical Z-axis D-peg sockets.")
    parser.add_argument("--horizontal-clearance-mm", type=float, default=0.20, help="Radial clearance (mm) for horizontal/angled D-peg sockets.")
    parser.add_argument("--mrna-inflate-mm", type=float, default=1.20, help="Extra radial thickening for elongated mRNA in final print mm (~2.85 mm dia).")
    parser.add_argument("--mrna-z-scale", type=float, default=0.60, help="Vertical Z compaction factor (keeps proteins un-squashed).")
    parser.add_argument("--dna-inflate-mm", type=float, default=0.58, help="Extra radial thickening for DNA in final print mm.")
    parser.add_argument("--voxel-mm", type=float, default=0.34, help="Voxel remesh resolution in final print mm.")
    parser.add_argument("--render-preview", action="store_true", help="Render assembled and packed-plate Cycles preview PNGs.")
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    return parser.parse_args(argv)


def is_dna_base_object(obj: bpy.types.Object) -> bool:
    name = obj.name.lower()
    return any(tok in name for tok in DNA_BASE_TOKENS)


def is_pdb_protein_object(obj: bpy.types.Object) -> bool:
    name = obj.name.lower()
    return any(tok in name for tok in SMOOTH_PROTEIN_TOKENS)


def keep_molecular_meshes() -> list[bpy.types.Object]:
    kept: list[bpy.types.Object] = []
    for obj in list(bpy.data.objects):
        col_names = {c.name for c in obj.users_collection}
        is_molecular = (
            obj.type == "MESH"
            and not obj.hide_render
            and not obj.get("canonical_beauty_object")
            and not obj.get("canonical_detail_title")
            and not obj.get("presentation_overlay")
            and col_names.isdisjoint(EXCLUDED_COLLECTIONS)
        )
        if is_molecular:
            kept.append(obj)
        else:
            bpy.data.objects.remove(obj, do_unlink=True)
    if not kept:
        raise RuntimeError("No molecular meshes found in canonical scene")
    return kept


def world_bounds(objects: list[bpy.types.Object]) -> tuple[Vector, Vector]:
    bpy.context.view_layer.update()
    pts = [obj.matrix_world @ Vector(corner) for obj in objects for corner in obj.bound_box]
    min_v = Vector(tuple(min(p[i] for p in pts) for i in range(3)))
    max_v = Vector(tuple(max(p[i] for p in pts) for i in range(3)))
    return min_v, max_v


def convex_hull_2d(points: list[tuple[float, float]]) -> list[tuple[float, float]]:
    pts = sorted(set((round(x, 3), round(y, 3)) for x, y in points))
    if len(pts) <= 2:
        return pts

    def cross(o, a, b) -> float:
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower = []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    upper = []
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    return lower[:-1] + upper[:-1]


def signed_margin_inside_hull(point: tuple[float, float], hull: list[tuple[float, float]]) -> float:
    if len(hull) < 3:
        return -1e6
    px, py = point
    min_d = float("inf")
    n = len(hull)
    for i in range(n):
        ax, ay = hull[i]
        bx, by = hull[(i + 1) % n]
        ex, ey = bx - ax, by - ay
        elen = math.hypot(ex, ey)
        if elen < 1e-9:
            continue
        d = (ex * (py - ay) - ey * (px - ax)) / elen
        if d < min_d:
            min_d = d
    return min_d


def bake_world_transforms(objects: list[bpy.types.Object]) -> None:
    for obj in objects:
        if obj.data.users > 1:
            obj.data = obj.data.copy()
        mat = obj.matrix_world.copy()
        obj.parent = None
        bm = bmesh.new()
        bm.from_mesh(obj.data)
        bmesh.ops.transform(bm, matrix=mat, verts=bm.verts)
        bm.to_mesh(obj.data)
        bm.free()
        obj.matrix_world = Matrix.Identity(4)
        obj.data.update()
    bpy.context.view_layer.update()


def object_volume_and_com(obj: bpy.types.Object) -> tuple[float, Vector]:
    bm = bmesh.new()
    bm.from_mesh(obj.data)
    bmesh.ops.triangulate(bm, faces=bm.faces[:])
    vol_sum = 0.0
    com_sum = Vector((0.0, 0.0, 0.0))
    for f in bm.faces:
        if len(f.verts) != 3:
            continue
        v0, v1, v2 = f.verts[0].co, f.verts[1].co, f.verts[2].co
        v_tet = v0.dot(v1.cross(v2)) / 6.0
        vol_sum += v_tet
        com_sum += (v0 + v1 + v2) * (0.25 * v_tet)
    bm.free()
    if abs(vol_sum) < 1e-6:
        bmin, bmax = world_bounds([obj])
        bsize = bmax - bmin
        return max(1e-3, bsize.x * bsize.y * bsize.z * 0.35), (bmin + bmax) * 0.5
    return abs(vol_sum), com_sum / vol_sum


def optimize_and_rotate_upper_assembly(
    dna_objs: list[bpy.types.Object],
    upper_objs: list[bpy.types.Object],
    manual_deg: float | None,
) -> tuple[float, Vector]:
    pol_objs = [o for o in dna_objs if "polymerase" in o.name.lower()]
    if not pol_objs:
        return 0.0, Vector((0.0, 0.0, 0.0))
    pmin, pmax = world_bounds(pol_objs)
    anchor = Vector(((pmin.x + pmax.x) * 0.5, (pmin.y + pmax.y) * 0.5, 0.0))

    dna_pts: list[tuple[float, float]] = []
    for obj in dna_objs:
        verts = obj.data.vertices
        step = max(1, len(verts) // 400)
        for i in range(0, len(verts), step):
            co = verts[i].co
            dna_pts.append((co.x, co.y))
    hull = convex_hull_2d(dna_pts)

    base_stats = [object_volume_and_com(o) for o in dna_objs]
    upper_stats = [object_volume_and_com(o) for o in upper_objs]
    ribo_objs = [o for o in upper_objs if "ribosome" in o.name.lower()]
    ribo_center = (world_bounds(ribo_objs)[0] + world_bounds(ribo_objs)[1]) * 0.5 if ribo_objs else anchor

    def eval_angle(deg: float) -> float:
        rad = math.radians(deg)
        c, s = math.cos(rad), math.sin(rad)
        total_w = 0.0
        cx, cy = 0.0, 0.0
        for w, pt in base_stats:
            cx += pt.x * w
            cy += pt.y * w
            total_w += w
        for w, pt in upper_stats:
            dx, dy = pt.x - anchor.x, pt.y - anchor.y
            rx = anchor.x + c * dx - s * dy
            ry = anchor.y + s * dx + c * dy
            cx += rx * w
            cy += ry * w
            total_w += w
        com_xy = (cx / max(total_w, 1e-6), cy / max(total_w, 1e-6))
        com_margin = signed_margin_inside_hull(com_xy, hull)
        rdx, rdy = ribo_center.x - anchor.x, ribo_center.y - anchor.y
        ribo_xy = (anchor.x + c * rdx - s * rdy, anchor.y + s * rdx + c * rdy)
        ribo_margin = signed_margin_inside_hull(ribo_xy, hull)
        return com_margin + 0.65 * ribo_margin

    if manual_deg is not None:
        best_deg = float(manual_deg)
    else:
        best_deg = -78.0
        best_score = -1e9
        for deg in range(-78, -61):
            score = eval_angle(float(deg))
            if score > best_score:
                best_score = score
                best_deg = float(deg)

    rot_mat = (
        Matrix.Translation(anchor)
        @ Matrix.Rotation(math.radians(best_deg), 4, "Z")
        @ Matrix.Translation(-anchor)
    )
    for obj in upper_objs:
        bm = bmesh.new()
        bm.from_mesh(obj.data)
        bmesh.ops.transform(bm, matrix=rot_mat, verts=bm.verts)
        bm.to_mesh(obj.data)
        bm.free()
        obj.data.update()
    bpy.context.view_layer.update()
    return best_deg, anchor


def apply_scale_and_ground(
    all_objs: list[bpy.types.Object],
    dna_objs: list[bpy.types.Object],
    scale: float,
    flat_cut_mm: float,
) -> tuple[Vector, Vector]:
    dna_only = [o for o in dna_objs if "dna b-form" in o.name.lower()] or dna_objs
    dna_min, dna_max = world_bounds(dna_only)
    dna_zs = sorted(v.co.z for o in dna_only for v in o.data.vertices)
    serpentine_z0 = dna_zs[max(0, int(len(dna_zs) * 0.10))] if dna_zs else dna_min.z
    center_xy = Vector(((dna_min.x + dna_max.x) * 0.5, (dna_min.y + dna_max.y) * 0.5, serpentine_z0))

    for obj in all_objs:
        bm = bmesh.new()
        bm.from_mesh(obj.data)
        for v in bm.verts:
            v.co = Vector(
                (
                    (v.co.x - center_xy.x) * scale,
                    (v.co.y - center_xy.y) * scale,
                    (v.co.z - center_xy.z) * scale,
                )
            )
        bm.to_mesh(obj.data)
        bm.free()
        obj.data.update()

    # Smooth Gaussian lift around the localized nucleosome dip so the wrapped DNA isn't sheared off.
    nuc_objs = [o for o in dna_objs if "nucleosome" in o.name.lower()]
    if nuc_objs:
        nmin, nmax = world_bounds(nuc_objs)
        nuc_xy = Vector(((nmin.x + nmax.x) * 0.5, (nmin.y + nmax.y) * 0.5, 0.0))
        if nmin.z < 0.0:
            lift_needed = -nmin.z + 0.15
            sigma = 16.0
            for obj in dna_only:
                bm = bmesh.new()
                bm.from_mesh(obj.data)
                for v in bm.verts:
                    d2 = (v.co.x - nuc_xy.x) ** 2 + (v.co.y - nuc_xy.y) ** 2
                    if d2 < (3.0 * sigma) ** 2:
                        v.co.z += lift_needed * math.exp(-0.5 * d2 / (sigma * sigma))
                bm.to_mesh(obj.data)
                bm.free()
                obj.data.update()
            for obj in nuc_objs:
                bm = bmesh.new()
                bm.from_mesh(obj.data)
                bmesh.ops.translate(bm, vec=Vector((0.0, 0.0, lift_needed)), verts=bm.verts)
                bm.to_mesh(obj.data)
                bm.free()
                obj.data.update()

    bpy.context.view_layer.update()
    for obj in dna_objs:
        if "dna b-form" in obj.name.lower():
            continue
        omin, _ = world_bounds([obj])
        if omin.z < 0.0:
            bm = bmesh.new()
            bm.from_mesh(obj.data)
            bmesh.ops.translate(bm, vec=Vector((0.0, 0.0, -omin.z)), verts=bm.verts)
            bm.to_mesh(obj.data)
            bm.free()
            obj.data.update()

    if flat_cut_mm > 0.0:
        for obj in dna_objs:
            bm = bmesh.new()
            bm.from_mesh(obj.data)
            for v in bm.verts:
                if v.co.z < flat_cut_mm:
                    v.co.z = 0.0
            bm.to_mesh(obj.data)
            bm.free()
            obj.data.update()

    bpy.context.view_layer.update()
    return world_bounds(all_objs)


def apply_mrna_z_compaction(
    upper_objs: list[bpy.types.Object],
    dna_objs: list[bpy.types.Object],
    z_scale: float,
) -> None:
    """Lift the low 3' UTR loop cleanly above the DNA base, tighten the spiral inward, and compact Z.

    Uses a smooth C-infinity displacement field pinned at RNA Pol II and rigidly constant across
    the 80S Ribosome neighborhood so:
    - The low 3' UTR loop floats ~16-24 mm clear above the DNA strands (zero tangling).
    - The outer spiral pulls ~22% inward over the center of the DNA base for tighter balance.
    - All RBPs translate rigidly without distortion, and the mRNA passes through and exits the
      80S Ribosome cleft in exact native alignment.
    """
    pol_objs = [o for o in dna_objs if "polymerase" in o.name.lower()]
    pol_min, pol_max = world_bounds(pol_objs) if pol_objs else (Vector((100, -70, 0)), Vector((108, -64, 14)))
    pol_c = (pol_min + pol_max) * 0.5

    ribo_core = [o for o in upper_objs if "ribosome" in o.name.lower()]
    rmin, rmax = world_bounds(ribo_core)
    ribo_c = (rmin + rmax) * 0.5

    z0 = 2.0
    target_xy = Vector((8.0, -16.0, 0.0))

    def raw_disp(pt: Vector) -> Vector:
        dx_p = pt.x - pol_c.x
        dy_p = pt.y - pol_c.y
        d2_pol = dx_p * dx_p + dy_p * dy_p
        # Smoothly 0 at Pol II -> 1.0 away from Pol II
        w_pol = 1.0 - math.exp(-d2_pol / (28.0 * 28.0))
        dz_comp = (z_scale - 1.0) * max(0.0, pt.z - z0)
        # Lift low-Z 3' UTR loop cleanly above DNA base (~16 mm lift at low Z, tapering off with height)
        dz_lift = 16.5 * w_pol * math.exp(-max(0.0, pt.z - z0) / 55.0)
        # Pull wide spiral inward by 22% toward base center
        dx_in = -0.22 * w_pol * (pt.x - target_xy.x)
        dy_in = -0.22 * w_pol * (pt.y - target_xy.y)
        return Vector((dx_in, dy_in, dz_comp + dz_lift))

    ribo_disp = raw_disp(ribo_c)

    def field_disp(pt: Vector) -> Vector:
        d2_ribo = (pt - ribo_c).length_squared
        # Blend smoothly to exact rigid translation across the 80S Ribosome + exiting 5' UTR neighborhood
        w_ribo = math.exp(-d2_ribo / (46.0 * 46.0))
        return raw_disp(pt) * (1.0 - w_ribo) + ribo_disp * w_ribo

    strand_objs: list[bpy.types.Object] = []
    ribo_grp: list[bpy.types.Object] = []
    compact_grp: list[bpy.types.Object] = []
    rbp_objs: list[bpy.types.Object] = []

    for obj in upper_objs:
        lname = obj.name.lower()
        if "actin mrna elongated" in lname:
            strand_objs.append(obj)
        elif "ribosome" in lname or "nascent actin" in lname or "standalone trna" in lname:
            ribo_grp.append(obj)
        elif "actin mrna compact" in lname or "actin protein" in lname:
            compact_grp.append(obj)
        else:
            rbp_objs.append(obj)

    # Evaluate each RBP's attachment point AND local mRNA tangent BEFORE deforming the strands!
    rbp_transforms: list[tuple[bpy.types.Object, Vector, Vector, Vector]] = []
    for rbp in rbp_objs:
        bmin, bmax = world_bounds([rbp])
        rc = (bmin + bmax) * 0.5
        attach_pt = nearest_vertex_in_objects(strand_objs, rc)
        # Finite-difference Jacobian of (x + field_disp(x)) at attach_pt to rotate RBP cleanly with the strand
        eps_fd = 2.5
        jx = (attach_pt + Vector((eps_fd, 0, 0)) + field_disp(attach_pt + Vector((eps_fd, 0, 0)))) - (attach_pt + field_disp(attach_pt))
        jy = (attach_pt + Vector((0, eps_fd, 0)) + field_disp(attach_pt + Vector((0, eps_fd, 0)))) - (attach_pt + field_disp(attach_pt))
        jz = (attach_pt + Vector((0, 0, eps_fd)) + field_disp(attach_pt + Vector((0, 0, eps_fd)))) - (attach_pt + field_disp(attach_pt))
        # Orthonormalize via polar decomposition (SVD) so the RBP rotates rigidly with zero shear/scale!
        J = np.column_stack([
            [jx.x / eps_fd, jx.y / eps_fd, jx.z / eps_fd],
            [jy.x / eps_fd, jy.y / eps_fd, jy.z / eps_fd],
            [jz.x / eps_fd, jz.y / eps_fd, jz.z / eps_fd],
        ])
        U, _, Vt = np.linalg.svd(J)
        R_np = U @ Vt
        if np.linalg.det(R_np) < 0:
            U[:, -1] *= -1
            R_np = U @ Vt
        rbp_transforms.append((rbp, attach_pt, attach_pt + field_disp(attach_pt), R_np))

    # Smoothly deform elongated mRNA strands (3' UTR, CDS, 5' UTR)
    for obj in strand_objs:
        bm = bmesh.new()
        bm.from_mesh(obj.data)
        for v in bm.verts:
            v.co += field_disp(v.co)
        bm.to_mesh(obj.data)
        bm.free()
        obj.data.update()

    # Translate Ribosome complex rigidly by ribo_disp so mRNA cleft & direct exit stay 100% aligned
    for obj in ribo_grp + compact_grp:
        bm = bmesh.new()
        bm.from_mesh(obj.data)
        bmesh.ops.translate(bm, vec=ribo_disp, verts=bm.verts)
        bm.to_mesh(obj.data)
        bm.free()
        obj.data.update()

    # Rigidly rotate + translate each RBP with the deformed mRNA strand (and seat 0.6 mm into strand to prevent kissing gaps)
    for rbp, old_att, new_att, R_np in rbp_transforms:
        rot4 = Matrix((
            (R_np[0, 0], R_np[0, 1], R_np[0, 2], 0.0),
            (R_np[1, 0], R_np[1, 1], R_np[1, 2], 0.0),
            (R_np[2, 0], R_np[2, 1], R_np[2, 2], 0.0),
            (0.0, 0.0, 0.0, 1.0),
        ))
        bm = bmesh.new()
        bm.from_mesh(rbp.data)
        bmesh.ops.transform(bm, matrix=Matrix.Translation(new_att) @ rot4 @ Matrix.Translation(-old_att), verts=bm.verts)
        bm.to_mesh(rbp.data)
        bm.free()
        rbp.data.update()
        # Gently seat RBP 0.7 mm toward its nearest deformed strand point so there is zero <0.8 mm kissing crevice
        bmin_r, bmax_r = world_bounds([rbp])
        rc_n = (bmin_r + bmax_r) * 0.5
        near_s = nearest_vertex_in_objects(strand_objs, rc_n)
        pull = near_s - rc_n
        if pull.length > 0.5:
            bm2 = bmesh.new()
            bm2.from_mesh(rbp.data)
            bmesh.ops.translate(bm2, vec=pull.normalized() * 0.75, verts=bm2.verts)
            bm2.to_mesh(rbp.data)
            bm2.free()
            rbp.data.update()

    bpy.context.view_layer.update()


def inflate_mesh_along_normals(obj: bpy.types.Object, offset_mm: float, clamp_z_min: float | None = None) -> None:
    if abs(offset_mm) < 1e-5:
        return
    bm = bmesh.new()
    bm.from_mesh(obj.data)
    bm.verts.ensure_lookup_table()
    bm.normal_update()
    for v in bm.verts:
        if v.normal.length > 1e-6:
            v.co += v.normal.normalized() * offset_mm
            if clamp_z_min is not None and v.co.z < clamp_z_min:
                v.co.z = clamp_z_min
    bm.to_mesh(obj.data)
    bm.free()
    obj.data.update()


def smooth_protein_crevices(
    obj: bpy.types.Object,
    clamp_z_min: float | None = None,
    dilate_mm: float = 0.85,
    erode_mm: float = 0.55,
    voxel_mm: float = 0.38,
    smooth_iters: int = 6,
) -> None:
    """Morphological closing (dilate -> voxel remesh -> strip internal voids -> smooth -> erode).

    Seals internal cryo-EM/X-ray channels and eliminates <0.8 mm surface fins so Materialise
    Magics reports solid, cavity-free sculptures.
    """
    inflate_mesh_along_normals(obj, dilate_mm, clamp_z_min=clamp_z_min)

    bpy.ops.object.select_all(action="DESELECT")
    obj.select_set(True)
    bpy.context.view_layer.objects.active = obj
    obj.modifiers.clear()

    rm = obj.modifiers.new("Morph_Close_Remesh", "REMESH")
    rm.mode = "VOXEL"
    rm.voxel_size = voxel_mm
    rm.use_smooth_shade = False
    bpy.ops.object.modifier_apply(modifier=rm.name)

    # Strip all enclosed internal cavity shells — keep strictly the outermost surface shell.
    keep_largest_island(obj)

    sm = obj.modifiers.new("Morph_Close_Smooth", "SMOOTH")
    sm.factor = 0.55
    sm.iterations = smooth_iters
    bpy.ops.object.modifier_apply(modifier=sm.name)

    inflate_mesh_along_normals(obj, -erode_mm, clamp_z_min=clamp_z_min)
    keep_largest_island(obj)


def make_support_material(name: str, rgba: tuple[float, float, float, float]) -> bpy.types.Material:
    mat = bpy.data.materials.get(name) or bpy.data.materials.new(name)
    mat.diffuse_color = rgba
    if mat.node_tree:
        bsdf = mat.node_tree.nodes.get("Principled BSDF")
        if bsdf:
            bsdf.inputs["Base Color"].default_value = rgba
            bsdf.inputs["Roughness"].default_value = 0.52
    return mat


def add_cylinder_strut(
    name: str,
    p_start: Vector,
    p_end: Vector,
    radius_bottom: float,
    radius_top: float,
    collection: bpy.types.Collection,
    material: bpy.types.Material,
    segments: int = 20,
) -> bpy.types.Object:
    delta = p_end - p_start
    length = delta.length
    if length < 1e-4:
        raise ValueError(f"Zero-length strut: {name}")
    bm = bmesh.new()
    bmesh.ops.create_cone(
        bm,
        cap_ends=True,
        cap_tris=False,
        segments=segments,
        radius1=radius_bottom,
        radius2=radius_top,
        depth=length,
    )
    mid = (p_start + p_end) * 0.5
    rot = Vector((0.0, 0.0, 1.0)).rotation_difference(delta.normalized()).to_matrix().to_4x4()
    bmesh.ops.transform(bm, matrix=Matrix.Translation(mid) @ rot, verts=bm.verts)
    mesh = bpy.data.meshes.new(name + "_mesh")
    bm.to_mesh(mesh)
    bm.free()
    mesh.materials.append(material)
    obj = bpy.data.objects.new(name, mesh)
    collection.objects.link(obj)
    return obj


def add_curved_tube(
    name: str,
    p0: Vector,
    p1: Vector,
    p2: Vector,
    p3: Vector,
    radius_start: float,
    radius_end: float,
    collection: bpy.types.Collection,
    material: bpy.types.Material,
    steps: int = 32,
    ring_segments: int = 18,
) -> bpy.types.Object:
    pts = []
    for i in range(steps + 1):
        t = i / steps
        mt = 1.0 - t
        pt = (mt**3) * p0 + 3 * (mt**2) * t * p1 + 3 * mt * (t**2) * p2 + (t**3) * p3
        pts.append(pt)

    bm = bmesh.new()
    rings = []
    tang0 = (pts[1] - pts[0]).normalized()
    ref = Vector((0.0, 1.0, 0.0)) if abs(tang0.y) < 0.9 else Vector((1.0, 0.0, 0.0))
    side = tang0.cross(ref).normalized()
    prev_tang = tang0
    for i, pt in enumerate(pts):
        t = i / steps
        rad = radius_start * (1.0 - t) + radius_end * t
        tang = (pts[min(i + 1, steps)] - pts[max(i - 1, 0)]).normalized()
        if i > 0:
            rot_q = prev_tang.rotation_difference(tang)
            side = (rot_q @ side).normalized()
            prev_tang = tang
        binorm = tang.cross(side).normalized()
        ring = []
        for s in range(ring_segments):
            ang = 2.0 * math.pi * s / ring_segments
            ring.append(bm.verts.new(pt + (side * math.cos(ang) + binorm * math.sin(ang)) * rad))
        rings.append(ring)

    for i in range(steps):
        r0, r1 = rings[i], rings[i + 1]
        for s in range(ring_segments):
            sn = (s + 1) % ring_segments
            bm.faces.new((r0[s], r0[sn], r1[sn], r1[s]))
    bm.faces.new(list(reversed(rings[0])))
    bm.faces.new(rings[-1])
    bmesh.ops.recalc_face_normals(bm, faces=bm.faces[:])

    mesh = bpy.data.meshes.new(name + "_mesh")
    bm.to_mesh(mesh)
    bm.free()
    mesh.materials.append(material)
    obj = bpy.data.objects.new(name, mesh)
    collection.objects.link(obj)
    return obj


def add_box_bar(
    name: str,
    p_start: Vector,
    p_end: Vector,
    width_mm: float,
    height_mm: float,
    collection: bpy.types.Collection,
    material: bpy.types.Material,
) -> bpy.types.Object:
    delta = Vector((p_end.x - p_start.x, p_end.y - p_start.y, 0.0))
    length = delta.length
    bm = bmesh.new()
    bmesh.ops.create_cube(bm, size=1.0)
    bmesh.ops.scale(bm, vec=(length, width_mm, height_mm), verts=bm.verts)
    angle = math.atan2(delta.y, delta.x)
    mid = Vector(((p_start.x + p_end.x) * 0.5, (p_start.y + p_end.y) * 0.5, height_mm * 0.5))
    bmesh.ops.transform(bm, matrix=Matrix.Translation(mid) @ Matrix.Rotation(angle, 4, "Z"), verts=bm.verts)
    mesh = bpy.data.meshes.new(name + "_mesh")
    bm.to_mesh(mesh)
    bm.free()
    mesh.materials.append(material)
    obj = bpy.data.objects.new(name, mesh)
    collection.objects.link(obj)
    return obj


def make_d_prism(
    name: str,
    origin: Vector,
    axis: Vector,
    radius: float,
    length: float,
    back_embed: float,
    chamfer_tip: float,
    collection: bpy.types.Collection,
    material: bpy.types.Material,
    segments: int = 24,
) -> bpy.types.Object:
    """Create a non-rotating D-profile peg or socket cutter aligned along ``axis`` starting at ``origin``.

    For horizontal/angled axes, the flat roof of the D-profile is oriented upward (+Z) to
    prevent overhang sag and ease SLS/MJF powder evacuation.
    """
    axis_n = axis.normalized()
    ref = Vector((0.0, 0.0, 1.0)) if abs(axis_n.z) < 0.85 else Vector((1.0, 0.0, 0.0))
    u_vec = axis_n.cross(ref).normalized()
    v_vec = axis_n.cross(u_vec).normalized()
    if abs(axis_n.z) < 0.85 and v_vec.z < 0.0:
        v_vec = -v_vec
        u_vec = -u_vec

    def d_ring_2d(r: float) -> list[tuple[float, float]]:
        flat_y = 0.72 * r
        pts = []
        for s in range(segments):
            ang = 2.0 * math.pi * s / segments
            x = r * math.cos(ang)
            y = min(flat_y, r * math.sin(ang))
            pts.append((x, y))
        return pts

    z_levels = [(-back_embed, radius), (0.0, radius)]
    if chamfer_tip > 0.0 and length > chamfer_tip + 0.5:
        z_levels.append((length - chamfer_tip, radius))
        z_levels.append((length, max(0.4, radius - chamfer_tip * 0.65)))
    else:
        z_levels.append((length, radius))

    bm = bmesh.new()
    rings = []
    for z_val, r_val in z_levels:
        ring_2d = d_ring_2d(r_val)
        ring_verts = []
        for lx, ly in ring_2d:
            wp = origin + axis_n * z_val + u_vec * lx + v_vec * ly
            ring_verts.append(bm.verts.new(wp))
        rings.append(ring_verts)

    for i in range(len(rings) - 1):
        r0, r1 = rings[i], rings[i + 1]
        for s in range(segments):
            sn = (s + 1) % segments
            bm.faces.new((r0[s], r0[sn], r1[sn], r1[s]))
    bm.faces.new(list(reversed(rings[0])))
    bm.faces.new(rings[-1])
    bmesh.ops.recalc_face_normals(bm, faces=bm.faces[:])

    mesh = bpy.data.meshes.new(name + "_mesh")
    bm.to_mesh(mesh)
    bm.free()
    mesh.materials.append(material)
    obj = bpy.data.objects.new(name, mesh)
    collection.objects.link(obj)
    return obj


def nearest_vertex_in_objects(objects: list[bpy.types.Object], target: Vector, xy_only: bool = False) -> Vector:
    best_pt = None
    best_d2 = float("inf")
    for obj in objects:
        verts = obj.data.vertices
        step = max(1, len(verts) // 2500)
        for i in range(0, len(verts), step):
            co = verts[i].co
            d2 = ((co.x - target.x) ** 2 + (co.y - target.y) ** 2) if xy_only else (co - target).length_squared
            if d2 < best_d2:
                best_d2 = d2
                best_pt = co.copy()
    return best_pt if best_pt is not None else target.copy()


def seat_trna_atop_ribosome(upper_objs: list[bpy.types.Object]) -> dict | None:
    """Seat standalone tRNA on the front-right shoulder of the 40S subunit, leaving top-center clear for the spire."""
    trna_objs = [o for o in upper_objs if "standalone trna" in o.name.lower()]
    ribo_objs = [o for o in upper_objs if "ribosome small subunit" in o.name.lower()]
    if not trna_objs or not ribo_objs:
        return None
    tmin, tmax = world_bounds(trna_objs)
    rmin, rmax = world_bounds(ribo_objs)
    rcenter = (rmin + rmax) * 0.5
    tcenter = (tmin + tmax) * 0.5
    target_xy = Vector((rcenter.x + 5.8, rcenter.y + 5.2, 0.0))
    shift = Vector((target_xy.x - tcenter.x, target_xy.y - tcenter.y, (rmax.z - 3.2) - tmin.z))
    for obj in trna_objs:
        bm = bmesh.new()
        bm.from_mesh(obj.data)
        bmesh.ops.translate(bm, vec=shift, verts=bm.verts)
        bm.to_mesh(obj.data)
        bm.free()
        obj.data.update()
    bpy.context.view_layer.update()
    return {"action": "direct_embedded_on_40S_shoulder", "shift_mm": [round(shift.x, 2), round(shift.y, 2), round(shift.z, 2)]}


def duplicate_object(obj: bpy.types.Object, name: str, collection: bpy.types.Collection) -> bpy.types.Object:
    dup = obj.copy()
    dup.data = obj.data.copy()
    dup.name = name
    collection.objects.link(dup)
    return dup


def join_and_remesh_module(
    objs: list[bpy.types.Object],
    name: str,
    voxel_mm: float,
    collection: bpy.types.Collection,
) -> bpy.types.Object:
    """Duplicate, join, voxel-remesh, and strip enclosed internal voids for one watertight module."""
    dups = [duplicate_object(o, f"{name}_part_{i}", collection) for i, o in enumerate(objs)]
    bpy.ops.object.select_all(action="DESELECT")
    for d in dups:
        d.select_set(True)
    bpy.context.view_layer.objects.active = dups[0]
    if len(dups) > 1:
        bpy.ops.object.join()
    joined = bpy.context.active_object
    joined.name = name
    joined.modifiers.clear()

    rm = joined.modifiers.new("Module_Remesh", "REMESH")
    rm.mode = "VOXEL"
    rm.voxel_size = voxel_mm
    rm.use_smooth_shade = False
    bpy.ops.object.modifier_apply(modifier=rm.name)

    # Strip tiny enclosed internal voids (< 1% of vertices) while keeping real disconnected bodies visible.
    bm = bmesh.new()
    bm.from_mesh(joined.data)
    bm.verts.ensure_lookup_table()
    visited = [False] * len(bm.verts)
    islands: list[list[bmesh.types.BMVert]] = []
    for idx_v, v in enumerate(bm.verts):
        if visited[idx_v]:
            continue
        isl: list[bmesh.types.BMVert] = []
        q = deque([v])
        visited[idx_v] = True
        while q:
            cur = q.popleft()
            isl.append(cur)
            for e in cur.link_edges:
                other = e.other_vert(cur)
                if not visited[other.index]:
                    visited[other.index] = True
                    q.append(other)
        islands.append(isl)
    islands.sort(key=len, reverse=True)
    if len(islands) > 1:
        thresh = max(60, int(len(bm.verts) * 0.01))
        drop = [v for isl in islands[1:] if len(isl) < thresh for v in isl]
        if drop:
            bmesh.ops.delete(bm, geom=drop, context="VERTS")
            bm.to_mesh(joined.data)
            joined.data.update()
    bm.free()
    return joined


def apply_boolean(target: bpy.types.Object, cutter: bpy.types.Object, operation: str) -> None:
    """Apply exact Blender boolean (UNION or DIFFERENCE) and remove the cutter object."""
    bpy.ops.object.select_all(action="DESELECT")
    target.select_set(True)
    bpy.context.view_layer.objects.active = target
    mod = target.modifiers.new(f"Bool_{operation}", "BOOLEAN")
    mod.operation = operation
    mod.solver = "EXACT"
    mod.object = cutter
    bpy.ops.object.modifier_apply(modifier=mod.name)
    bpy.data.objects.remove(cutter, do_unlink=True)


def bisect_mesh_x(obj: bpy.types.Object, x_plane: float, keep_positive: bool) -> None:
    """Cleanly split a watertight mesh at x = x_plane using an exact boolean half-space box."""
    bm = bmesh.new()
    bmesh.ops.create_cube(bm, size=1.0)
    bmesh.ops.scale(bm, vec=(600.0, 600.0, 600.0), verts=bm.verts)
    cx = (x_plane + 300.0) if keep_positive else (x_plane - 300.0)
    bmesh.ops.translate(bm, vec=Vector((cx, 0.0, 0.0)), verts=bm.verts)
    mesh = bpy.data.meshes.new("halfspace_box_mesh")
    bm.to_mesh(mesh)
    bm.free()
    box = bpy.data.objects.new("halfspace_box", mesh)
    bpy.context.scene.collection.objects.link(box)
    apply_boolean(obj, box, "INTERSECT")


def keep_largest_island(obj: bpy.types.Object) -> None:
    """Keep only the largest connected mesh island (removes orphaned cut fragments)."""
    bm = bmesh.new()
    bm.from_mesh(obj.data)
    bm.verts.ensure_lookup_table()
    visited = [False] * len(bm.verts)
    islands: list[list[bmesh.types.BMVert]] = []
    for idx_v, v in enumerate(bm.verts):
        if visited[idx_v]:
            continue
        isl: list[bmesh.types.BMVert] = []
        q = deque([v])
        visited[idx_v] = True
        while q:
            cur = q.popleft()
            isl.append(cur)
            for e in cur.link_edges:
                other = e.other_vert(cur)
                if not visited[other.index]:
                    visited[other.index] = True
                    q.append(other)
        islands.append(isl)
    if len(islands) > 1:
        islands.sort(key=len, reverse=True)
        drop = [v for isl in islands[1:] for v in isl]
        bmesh.ops.delete(bm, geom=drop, context="VERTS")
        bm.to_mesh(obj.data)
        obj.data.update()
    bm.free()


def orient_module_flat(obj: bpy.types.Object, use_pca: bool = True) -> dict:
    """Orient a module flat on z = 0 (PCA minimum-thickness axis -> +Z) and center XY at origin."""
    verts = obj.data.vertices
    coords = np.array([[v.co.x, v.co.y, v.co.z] for v in verts], dtype=np.float64)
    mean = coords.mean(axis=0)
    if use_pca and len(coords) >= 10:
        centered = coords - mean
        cov = (centered.T @ centered) / max(1, len(coords) - 1)
        eigvals, eigvecs = np.linalg.eigh(cov)
        # eigvecs columns sorted ascending: col 0 = thinnest axis (-> +Z), col 2 = longest (-> +X).
        z_ax = eigvecs[:, 0]
        y_ax = eigvecs[:, 1]
        x_ax = eigvecs[:, 2]
        if np.dot(np.cross(x_ax, y_ax), z_ax) < 0:
            y_ax = -y_ax
        rot3 = np.vstack([x_ax, y_ax, z_ax])  # rows map world -> local principal axes
        rot4 = Matrix((
            (rot3[0, 0], rot3[0, 1], rot3[0, 2], 0.0),
            (rot3[1, 0], rot3[1, 1], rot3[1, 2], 0.0),
            (rot3[2, 0], rot3[2, 1], rot3[2, 2], 0.0),
            (0.0, 0.0, 0.0, 1.0),
        ))
        bm = bmesh.new()
        bm.from_mesh(obj.data)
        bmesh.ops.transform(bm, matrix=rot4 @ Matrix.Translation(Vector((-mean[0], -mean[1], -mean[2]))), verts=bm.verts)
        bm.to_mesh(obj.data)
        bm.free()
        obj.data.update()

    bmin, bmax = world_bounds([obj])
    shift = Vector((-(bmin.x + bmax.x) * 0.5, -(bmin.y + bmax.y) * 0.5, -bmin.z))
    bm = bmesh.new()
    bm.from_mesh(obj.data)
    bmesh.ops.translate(bm, vec=shift, verts=bm.verts)
    bm.to_mesh(obj.data)
    bm.free()
    obj.data.update()
    bpy.context.view_layer.update()
    fmin, fmax = world_bounds([obj])
    sz = fmax - fmin
    return {
        "print_bbox_mm": [round(sz.x, 2), round(sz.y, 2), round(sz.z, 2)],
        "print_height_z_mm": round(sz.z, 2),
        "sinterbox_cm3": round((sz.x * sz.y * sz.z) / 1000.0, 1),
    }


def pack_modules_true_shape(
    objs: list[bpy.types.Object],
    clearance_mm: float = 4.5,
    grid_mm: float = 2.0,
) -> tuple[list[float], float]:
    """Pack flat-oriented modules tightly in XY using 2D true-shape occupancy nesting (0/90/180/270 deg).

    Small modules (Ribosome, Compact mRNA, Actin, Arch) nest directly inside the concave pockets
    of the curved mRNA arcs and alongside the DNA base halves while maintaining >= clearance_mm gap.
    """
    # Compute 2D vertex footprints for each object (centered at local origin, min_z = 0).
    footprints = []
    for obj in objs:
        verts = np.array([[v.co.x, v.co.y, v.co.z] for v in obj.data.vertices], dtype=np.float64)
        vmin = verts.min(axis=0)
        vmax = verts.max(axis=0)
        area = (vmax[0] - vmin[0]) * (vmax[1] - vmin[1])
        footprints.append((area, obj, verts))

    # Place largest bounding-area parts first so smaller parts tuck into concave pockets.
    footprints.sort(key=lambda t: t[0], reverse=True)

    # Canvas size: 520 x 520 mm at grid_mm resolution
    canvas_n = int(math.ceil(520.0 / grid_mm))
    occ_global = np.zeros((canvas_n, canvas_n), dtype=bool)
    pad_cells = max(1, int(math.ceil(clearance_mm / grid_mm)))
    # Circular dilation kernel for clearance_mm
    ky, kx = np.ogrid[-pad_cells : pad_cells + 1, -pad_cells : pad_cells + 1]
    kernel = (kx * kx + ky * ky) <= (pad_cells * pad_cells)

    def rasterize_rot(verts: np.ndarray, angle_deg: int) -> tuple[np.ndarray, np.ndarray, float, float]:
        rad = math.radians(angle_deg)
        c, s = math.cos(rad), math.sin(rad)
        rx = verts[:, 0] * c - verts[:, 1] * s
        ry = verts[:, 0] * s + verts[:, 1] * c
        rx_min, ry_min = float(rx.min()), float(ry.min())
        rx_s = rx - rx_min
        ry_s = ry - ry_min
        gw = max(1, int(math.ceil(rx_s.max() / grid_mm)) + 1)
        gh = max(1, int(math.ceil(ry_s.max() / grid_mm)) + 1)
        mask = np.zeros((gw, gh), dtype=bool)
        ix = np.clip(np.floor(rx_s / grid_mm).astype(int), 0, gw - 1)
        iy = np.clip(np.floor(ry_s / grid_mm).astype(int), 0, gh - 1)
        mask[ix, iy] = True
        # Dilate by 1 cell so edges/triangles between sparse vertices are solid
        mask_dil = np.zeros((gw + 2 * pad_cells, gh + 2 * pad_cells), dtype=bool)
        # Fast binary dilation via offset OR
        for dx in range(-pad_cells, pad_cells + 1):
            for dy in range(-pad_cells, pad_cells + 1):
                if kernel[dx + pad_cells, dy + pad_cells]:
                    mask_dil[pad_cells + dx : pad_cells + dx + gw, pad_cells + dy : pad_cells + dy + gh] |= mask
        return mask, mask_dil, rx_min, ry_min

    cur_max_x = 0
    cur_max_y = 0
    for idx_p, (_, obj, verts) in enumerate(footprints):
        best_choice = None
        best_score = float("inf")
        # For the two DNA base halves, restrict to 0/180 so they sit cleanly aligned; all others test 4 angles.
        angles = (0, 180) if "dna_base" in obj.name else (0, 90, 180, 270)
        for ang in angles:
            mask, mask_dil, rx_min, ry_min = rasterize_rot(verts, ang)
            gw, gh = mask.shape
            if idx_p == 0:
                best_choice = (ang, 0, 0, mask, mask_dil, rx_min, ry_min)
                break
            # Search grid with stride=2 cells (4 mm) for speed, starting from origin to fill concave pockets first.
            max_sx = min(canvas_n - gw - 2 * pad_cells - 1, cur_max_x + 2)
            max_sy = min(canvas_n - gh - 2 * pad_cells - 1, cur_max_y + 2)
            step_c = 2
            for sx in range(0, max(1, max_sx + 1), step_c):
                for sy in range(0, max(1, max_sy + 1), step_c):
                    # Check collision of raw mask against already-dilated global occupancy
                    if np.any(occ_global[sx : sx + gw, sy : sy + gh] & mask):
                        continue
                    new_mx = max(cur_max_x, sx + gw)
                    new_my = max(cur_max_y, sy + gh)
                    # Minimize bounding box area + mild aspect-ratio penalty + slight origin preference
                    score = (new_mx * new_my) + 0.08 * abs(new_mx - new_my) * max(new_mx, new_my) + 0.001 * (sx + sy)
                    if score < best_score:
                        best_score = score
                        best_choice = (ang, sx, sy, mask, mask_dil, rx_min, ry_min)

        if best_choice is None:
            continue
        ang, sx, sy, mask, mask_dil, rx_min, ry_min = best_choice
        gw, gh = mask.shape
        # Stamp dilated mask into global occupancy so future parts keep >= clearance_mm gap
        x0 = max(0, sx - pad_cells)
        y0 = max(0, sy - pad_cells)
        dx0 = x0 - (sx - pad_cells)
        dy0 = y0 - (sy - pad_cells)
        x1 = min(canvas_n, sx - pad_cells + mask_dil.shape[0])
        y1 = min(canvas_n, sy - pad_cells + mask_dil.shape[1])
        occ_global[x0:x1, y0:y1] |= mask_dil[dx0 : dx0 + (x1 - x0), dy0 : dy0 + (y1 - y0)]
        cur_max_x = max(cur_max_x, sx + gw)
        cur_max_y = max(cur_max_y, sy + gh)

        # Apply exact rotation & translation to the Blender mesh
        bm = bmesh.new()
        bm.from_mesh(obj.data)
        if ang != 0:
            bmesh.ops.rotate(bm, cent=Vector((0.0, 0.0, 0.0)), matrix=Matrix.Rotation(math.radians(ang), 3, "Z"), verts=bm.verts)
        bmin_z = min(v.co.z for v in bm.verts)
        shift = Vector((sx * grid_mm - rx_min, sy * grid_mm - ry_min, -bmin_z))
        bmesh.ops.translate(bm, vec=shift, verts=bm.verts)
        bm.to_mesh(obj.data)
        bm.free()
        obj.data.update()

    bpy.context.view_layer.update()
    pmin, pmax = world_bounds(objs)
    psz = pmax - pmin
    return [round(psz.x, 2), round(psz.y, 2), round(psz.z, 2)], round((psz.x * psz.y * psz.z) / 1000.0, 1)


def audit_mesh_basic(obj: bpy.types.Object) -> dict:
    bm = bmesh.new()
    bm.from_mesh(obj.data)
    bm.verts.ensure_lookup_table()
    visited = [False] * len(bm.verts)
    components = 0
    for i, v in enumerate(bm.verts):
        if visited[i]:
            continue
        components += 1
        q = deque([v])
        visited[i] = True
        while q:
            cur = q.popleft()
            for e in cur.link_edges:
                other = e.other_vert(cur)
                if not visited[other.index]:
                    visited[other.index] = True
                    q.append(other)
    non_manifold = sum(1 for e in bm.edges if not e.is_manifold)
    bmesh.ops.triangulate(bm, faces=bm.faces[:])
    vol = sum(f.verts[0].co.dot(f.verts[1].co.cross(f.verts[2].co)) / 6.0 for f in bm.faces if len(f.verts) == 3)
    bm.free()
    return {
        "volume_cm3": round(abs(vol) / 1000.0, 2),
        "watertight_non_manifold_edges": non_manifold,
        "watertight": non_manifold == 0,
        "connected_components": components,
        "single_connected_body": components == 1,
    }


def render_scene_preview(
    objs: list[bpy.types.Object],
    preview_path: Path,
    cam_offset_factor: tuple[float, float, float] = (0.85, -1.85, 0.72),
) -> None:
    scene = bpy.context.scene
    # Hide everything except target objs during render.
    prev_hide = {o: o.hide_render for o in bpy.data.objects}
    target_set = set(objs)
    for o in bpy.data.objects:
        if o.type == "MESH":
            o.hide_render = o not in target_set

    fmin, fmax = world_bounds(objs)
    size = fmax - fmin
    center = (fmin + fmax) * 0.5
    span = max(size.x, size.y, size.z)

    cam_data = bpy.data.cameras.new("Print_Preview_Camera")
    cam_data.lens = 50.0
    cam_data.clip_start = 1.0
    cam_data.clip_end = 5000.0
    cam_obj = bpy.data.objects.new("Print_Preview_Camera", cam_data)
    scene.collection.objects.link(cam_obj)
    cam_obj.location = center + Vector((span * cam_offset_factor[0], span * cam_offset_factor[1], span * cam_offset_factor[2]))
    cam_obj.rotation_euler = (center - cam_obj.location).to_track_quat("-Z", "Y").to_euler()
    scene.camera = cam_obj

    key_data = bpy.data.lights.new("Print_Key", type="AREA")
    key_data.energy = 160000.0
    key_data.size = span * 0.9
    key_obj = bpy.data.objects.new("Print_Key", key_data)
    key_obj.location = center + Vector((span * 1.1, -span * 1.1, span * 1.5))
    key_obj.rotation_euler = (center - key_obj.location).to_track_quat("-Z", "Y").to_euler()
    scene.collection.objects.link(key_obj)

    fill_data = bpy.data.lights.new("Print_Fill", type="AREA")
    fill_data.energy = 60000.0
    fill_data.size = span * 1.2
    fill_obj = bpy.data.objects.new("Print_Fill", fill_data)
    fill_obj.location = center + Vector((-span * 1.2, -span * 0.8, span * 0.8))
    fill_obj.rotation_euler = (center - fill_obj.location).to_track_quat("-Z", "Y").to_euler()
    scene.collection.objects.link(fill_obj)

    if scene.world and scene.world.node_tree:
        bg = scene.world.node_tree.nodes.get("Background")
        if bg:
            bg.inputs["Color"].default_value = (0.94, 0.95, 0.97, 1.0)
            bg.inputs["Strength"].default_value = 0.78
    scene.render.engine = "CYCLES"
    scene.cycles.samples = 32
    scene.cycles.use_denoising = True
    scene.render.resolution_x = 1024
    scene.render.resolution_y = 768
    scene.render.image_settings.file_format = "PNG"
    scene.render.filepath = str(preview_path)
    bpy.ops.render.render(write_still=True)

    for tmp in (cam_obj, key_obj, fill_obj):
        bpy.data.objects.remove(tmp, do_unlink=True)
    for o, h in prev_hide.items():
        if o.name in bpy.data.objects:
            o.hide_render = h


def main() -> None:
    args = parse_args()
    out_dir = args.output_dir.resolve()
    mod_dir = out_dir / "modules"
    mod_dir.mkdir(parents=True, exist_ok=True)
    cl_v = args.joint_clearance_mm
    cl_h = args.horizontal_clearance_mm

    molecular = keep_molecular_meshes()
    # Remove splicing-break dots (continuous Pol II exit in print mode).
    for o in list(molecular):
        if "splicing_break_dot" in o.name.lower():
            molecular.remove(o)
            bpy.data.objects.remove(o, do_unlink=True)

    bake_world_transforms(molecular)
    dna_objs = [o for o in molecular if is_dna_base_object(o)]
    upper_objs = [o for o in molecular if not is_dna_base_object(o)]

    # 1. Rigidly rotate upper mRNA + translation assembly around Pol II to balance over DNA base.
    chosen_deg, _ = optimize_and_rotate_upper_assembly(dna_objs, upper_objs, args.upper_rotation_deg)

    # 2. Scale & ground DNA serpentine flush onto z = 0, and lift/tighten mRNA spiral cleanly over DNA base.
    apply_scale_and_ground(molecular, dna_objs, args.scale, args.flat_cut_mm)
    apply_mrna_z_compaction(upper_objs, dna_objs, args.mrna_z_scale)

    # 3. Reinforce strands AND apply morphological closing/smoothing to PDB protein surfaces
    # so zero <0.8 mm red crevices appear in Materialise Magics.
    for obj in molecular:
        if obj.name.startswith("actin mRNA elongated"):
            inflate_mesh_along_normals(obj, args.mrna_inflate_mm)
        elif obj.name.startswith("actin mRNA compact"):
            inflate_mesh_along_normals(obj, 0.55)
        elif "Nascent actin" in obj.name:
            inflate_mesh_along_normals(obj, 0.48)
        elif obj.name.startswith("DNA B-form"):
            inflate_mesh_along_normals(obj, args.dna_inflate_mm, clamp_z_min=0.0)
        elif "ribosome" in obj.name.lower():
            # Cryo-EM 4UG0 has lacy porous channels; apply stronger closing so Module 03 is solid.
            smooth_protein_crevices(obj, dilate_mm=1.65, erode_mm=1.15, voxel_mm=0.65, smooth_iters=6)
        elif is_pdb_protein_object(obj):
            smooth_protein_crevices(obj, clamp_z_min=0.0 if is_dna_base_object(obj) else None)

    trna_info = seat_trna_atop_ribosome(upper_objs)

    support_col = bpy.data.collections.new("Print_Supports")
    bpy.context.scene.collection.children.link(support_col)
    support_mat = make_support_material("print_column_slate", (0.34, 0.38, 0.44, 1.0))

    # --- Build structural connectors (full-width, zero pinch necks) ---
    dna_only = [o for o in dna_objs if "dna b-form" in o.name.lower()]
    dna_min, dna_max = world_bounds(dna_only)

    # 3 DNA cross-ties: outer bars (idx 0, 2) have 1.95 mm flush-cutter breakaway necks beside each DNA strand;
    # center bar (idx 1 at x=0) stays solid and carries the two low-profile underside DNA split alignment tabs.
    dna_ties_left: list[bpy.types.Object] = []
    dna_ties_right: list[bpy.types.Object] = []
    dna_tie_center = None
    dna_all_verts = [v.co.copy() for o in dna_only for v in o.data.vertices]
    for idx, tx in enumerate((dna_min.x + (dna_max.x - dna_min.x) * 0.22, 0.0, dna_min.x + (dna_max.x - dna_min.x) * 0.78)):
        p_front = nearest_vertex_in_objects(dna_only, Vector((tx, dna_min.y + 2.0, 0.0)), xy_only=True)
        p_back = nearest_vertex_in_objects(dna_only, Vector((tx, dna_max.y - 2.0, 0.0)), xy_only=True)
        if idx == 1:
            dna_tie_center = add_box_bar(
                "Print_DNA_CrossTie_1",
                Vector((tx, min(p_front.y, p_back.y) + 1.2, 0.0)),
                Vector((tx, max(p_front.y, p_back.y) - 1.2, 0.0)),
                width_mm=3.4,
                height_mm=3.2,
                collection=support_col,
                material=support_mat,
            )
            continue

        # Detect DNA strand Y-crossings along x = tx to place 1.95 mm safe breakaway necks beside each strand.
        ys_near = sorted(co.y for co in dna_all_verts if abs(co.x - tx) < 3.0)
        crossings: list[float] = []
        if ys_near:
            cluster = [ys_near[0]]
            for yv in ys_near[1:]:
                if yv - cluster[-1] > 10.0:
                    crossings.append(sum(cluster) / len(cluster))
                    cluster = [yv]
                else:
                    cluster.append(yv)
            crossings.append(sum(cluster) / len(cluster))

        target_list = dna_ties_left if idx == 0 else dna_ties_right
        if len(crossings) >= 2:
            for s_idx in range(len(crossings) - 1):
                ya, yb = crossings[s_idx], crossings[s_idx + 1]
                span_y = yb - ya
                if span_y < 10.0:
                    target_list.append(add_box_bar(f"Print_DNA_CrossTie_{idx}_{s_idx}", Vector((tx, ya, 0.0)), Vector((tx, yb, 0.0)), 2.0, 2.0, support_col, support_mat))
                    continue
                neck_len = 4.2
                # Safe 1.95 mm x 2.0 mm breakaway necks (above Magics' 1.5 mm safe threshold) + 3.2 mm main span.
                target_list.append(add_box_bar(f"Print_DNA_CrossTie_{idx}_{s_idx}_n0", Vector((tx, ya, 0.0)), Vector((tx, ya + neck_len, 0.0)), 1.95, 2.05, support_col, support_mat))
                target_list.append(add_box_bar(f"Print_DNA_CrossTie_{idx}_{s_idx}_mid", Vector((tx, ya + neck_len - 0.5, 0.0)), Vector((tx, yb - neck_len + 0.5, 0.0)), 3.2, 3.2, support_col, support_mat))
                target_list.append(add_box_bar(f"Print_DNA_CrossTie_{idx}_{s_idx}_n1", Vector((tx, yb - neck_len, 0.0)), Vector((tx, yb, 0.0)), 1.95, 2.05, support_col, support_mat))
        else:
            target_list.append(
                add_box_bar(
                    f"Print_DNA_CrossTie_{idx}",
                    Vector((tx, min(p_front.y, p_back.y) + 1.2, 0.0)),
                    Vector((tx, max(p_front.y, p_back.y) - 1.2, 0.0)),
                    width_mm=3.2,
                    height_mm=3.2,
                    collection=support_col,
                    material=support_mat,
                )
            )

    # Two low-profile flat underside alignment tabs at x = 0 (6.8 mm wide x 5.6 mm tall, flush on z = 0).
    split_bosses: list[bpy.types.Object] = []
    split_joint_ys = (-48.0, 36.0)
    for j_idx, jy in enumerate(split_joint_ys):
        tab = add_box_bar(
            f"Print_DNA_Split_Tab_{j_idx}",
            Vector((-5.2, jy, 0.0)),
            Vector((5.2, jy, 0.0)),
            width_mm=6.8,
            height_mm=5.6,
            collection=support_col,
            material=support_mat,
        )
        split_bosses.append(tab)

    # Continuous curved Pol II mRNA exit tube (part of Module 02_mrna_with_rbps, plugs into Pol II top D-socket).
    pol_objs = [o for o in dna_objs if "polymerase" in o.name.lower()]
    mrna_3utr = [o for o in upper_objs if "actin mrna elongated" in o.name.lower() and "3' utr" in o.name.lower()]
    pol_min, pol_max = world_bounds(pol_objs)
    pol_c = (pol_min + pol_max) * 0.5
    m3_obj = mrna_3utr[0]
    ring_center = None
    ring_radius = 0.38 + args.mrna_inflate_mm
    bm = bmesh.new()
    bm.from_mesh(m3_obj.data)
    stub_verts = [v for v in bm.verts if (v.co - pol_c).length < 28.0 and v.co.z < 12.0]
    if stub_verts and len(stub_verts) < len(bm.verts) - 20:
        bmesh.ops.delete(bm, geom=stub_verts, context="VERTS")
        boundary_edges = [e for e in bm.edges if e.is_boundary]
        if boundary_edges:
            b_verts = list({v for e in boundary_edges for v in e.verts})
            ring_center = sum((v.co.copy() for v in b_verts), Vector()) / len(b_verts)
            ring_radius = max(1.25, sum((v.co - ring_center).length for v in b_verts) / len(b_verts))
            bmesh.ops.holes_fill(bm, edges=boundary_edges, sides=64)
        bm.to_mesh(m3_obj.data)
        m3_obj.data.update()
    bm.free()
    bpy.context.view_layer.update()

    m3_verts = [v.co.copy() for v in m3_obj.data.vertices]
    if ring_center is None:
        m3_verts.sort(key=lambda p: (p - pol_c).length)
        ring_center = sum(m3_verts[:12], Vector()) / max(1, min(12, len(m3_verts)))
    ahead_ring = [p for p in m3_verts if 3.0 < (p - ring_center).length < 6.5]
    ahead_center = sum(ahead_ring, Vector()) / len(ahead_ring) if ahead_ring else ring_center + Vector((0, 4, 2))
    mrna_tang = (ahead_center - ring_center).normalized()

    pol_joint_origin = Vector((pol_c.x, pol_c.y + 1.0, pol_max.z - 0.8))
    pol_joint_axis = Vector((0.0, 0.0, -1.0))  # Peg points straight DOWN into Pol II top!
    span_len = max(12.0, (ring_center - pol_joint_origin).length)
    c1 = pol_joint_origin + Vector((-0.05, 0.55, 0.83)).normalized() * (span_len * 0.42)
    mrna_join = ring_center + mrna_tang * 1.2
    c2 = mrna_join - mrna_tang * (span_len * 0.36)
    mrna_mat = m3_obj.data.materials[0] if m3_obj.data.materials else support_mat
    pol_exit_tube = add_curved_tube(
        "Print_PolII_Continuous_mRNA_Exit",
        pol_joint_origin + Vector((0.0, 0.0, 0.2)),
        c1,
        c2,
        mrna_join,
        radius_start=max(1.45, ring_radius),
        radius_end=ring_radius,
        collection=support_col,
        material=mrna_mat,
        steps=28,
    )

    # Identify Ribosome complex objects & mRNA-to-Ribosome joint point.
    ribo_objs = [o for o in upper_objs if any(k in o.name.lower() for k in ("ribosome", "standalone trna", "nascent actin", "5' utr")) and "compact" not in o.name.lower()]
    ribo_core = [o for o in upper_objs if "ribosome" in o.name.lower()]
    rmin, rmax = world_bounds(ribo_core)
    rcenter = (rmin + rmax) * 0.5

    # Split coding sequence at the 80S ribosome cleft:
    # - 3'-side island terminates at a D-peg on Module 02b entering the ribosome;
    # - 5'-side exiting island stays fused directly to the 80S ribosome (connecting seamlessly into 5' UTR!).
    cds_obj = next(o for o in upper_objs if "actin mrna elongated" in o.name.lower() and "coding sequence" in o.name.lower())
    bm = bmesh.new()
    bm.from_mesh(cds_obj.data)
    inside_ribo = [v for v in bm.verts if (v.co - rcenter).length < 11.2]
    if inside_ribo and len(inside_ribo) < len(bm.verts) - 20:
        bmesh.ops.delete(bm, geom=inside_ribo, context="VERTS")
        # Cap each open cut loop individually so entering and exiting strands are never bridged across the gap!
        b_edges_all = [e for e in bm.edges if e.is_boundary]
        vis_e: set[int] = set()
        for e0 in b_edges_all:
            if e0.index in vis_e:
                continue
            loop_edges = []
            qe = deque([e0])
            vis_e.add(e0.index)
            while qe:
                ce = qe.popleft()
                loop_edges.append(ce)
                for vv in ce.verts:
                    for ne_edge in vv.link_edges:
                        if ne_edge.is_boundary and ne_edge.index not in vis_e:
                            vis_e.add(ne_edge.index)
                            qe.append(ne_edge)
            bmesh.ops.holes_fill(bm, edges=loop_edges, sides=64)
        bm.to_mesh(cds_obj.data)
        cds_obj.data.update()
    bm.free()

    # Separate 3'-entering CDS (Module 02b) from 5'-exiting CDS (fused directly into Module 03 Ribosome!)
    bm_c = bmesh.new()
    bm_c.from_mesh(cds_obj.data)
    bm_c.verts.ensure_lookup_table()
    vis_c = [False] * len(bm_c.verts)
    cds_islands: list[list[int]] = []
    for iv, v in enumerate(bm_c.verts):
        if vis_c[iv]:
            continue
        isl_c = []
        qc = deque([v])
        vis_c[iv] = True
        while qc:
            cur = qc.popleft()
            isl_c.append(cur.index)
            for e in cur.link_edges:
                other = e.other_vert(cur)
                if not vis_c[other.index]:
                    vis_c[other.index] = True
                    qc.append(other)
        cds_islands.append(isl_c)
    bm_c.free()
    cds_islands.sort(key=len, reverse=True)

    if len(cds_islands) >= 2 and len(cds_islands[1]) >= 40:
        exit_keep = set(cds_islands[1])
        cds_exit_obj = duplicate_object(cds_obj, "Print_Ribosome_Direct_CDS_Exit", support_col)
        bm_ex = bmesh.new()
        bm_ex.from_mesh(cds_exit_obj.data)
        bm_ex.verts.ensure_lookup_table()
        bmesh.ops.delete(bm_ex, geom=[v for v in bm_ex.verts if v.index not in exit_keep], context="VERTS")
        bm_ex.to_mesh(cds_exit_obj.data)
        bm_ex.free()
        cds_exit_obj.data.update()

        # Root the exiting mRNA strand solidly inside the ribosome cleft so it emerges directly from the ribosome!
        exit_inner = nearest_vertex_in_objects([cds_exit_obj], rcenter)
        exit_dir = (rcenter - exit_inner).normalized()
        cds_mat = cds_obj.data.materials[0] if cds_obj.data.materials else mrna_mat
        exit_root_stub = add_cylinder_strut(
            "Print_Ribosome_Exit_Root",
            exit_inner - exit_dir * 0.6,
            exit_inner + exit_dir * 5.0,
            1.45,
            1.65,
            support_col,
            cds_mat,
        )
        ribo_objs.extend([cds_exit_obj, exit_root_stub])

    keep_largest_island(cds_obj)
    bpy.context.view_layer.update()

    # Compute exact entry point & tangent where Module 02b plugs into the 80S Ribosome
    cds_tip = nearest_vertex_in_objects([cds_obj], rcenter)
    mrna_ribo_origin = cds_tip.copy()
    mrna_ribo_axis = (rcenter - mrna_ribo_origin).normalized()

    # Curved Ribosome Support Arch (Module 04) + reinforced 7.2 mm DNA arch-foot boss on Module 01a.
    ribo_large = [o for o in upper_objs if "ribosome large subunit" in o.name.lower()]
    rl_min, rl_max = world_bounds(ribo_large)
    rl_center = (rl_min + rl_max) * 0.5
    arch_top_origin = Vector((rl_center.x - 4.0, rl_center.y, rl_min.z + 2.5))
    arch_top_axis = (rl_center - arch_top_origin).normalized()
    foot_target = Vector((max(dna_min.x + 22.0, rl_center.x - 46.0), rl_center.y, 0.0))
    p_foot_dna = nearest_vertex_in_objects(dna_only, foot_target, xy_only=True)
    arch_foot_origin = Vector((p_foot_dna.x, p_foot_dna.y, 5.4))
    arch_foot_axis = Vector((0.0, 0.0, -1.0))  # Peg points straight DOWN into the DNA foot boss!
    arch_foot_boss = add_cylinder_strut(
        "Print_DNA_Arch_Foot_Boss",
        Vector((p_foot_dna.x, p_foot_dna.y, 0.0)),
        Vector((p_foot_dna.x, p_foot_dna.y, 5.8)),
        3.8,
        3.6,
        support_col,
        support_mat,
    )
    c1_arch = arch_top_origin + Vector((-24.0, 0.0, -10.0))
    c2_arch = arch_foot_origin + Vector((-3.0, 0.0, (arch_top_origin.z - arch_foot_origin.z) * 0.45))
    arch_tube = add_curved_tube(
        "Print_Ribosome_Arch_Return",
        arch_top_origin,
        c1_arch,
        c2_arch,
        arch_foot_origin + Vector((0.0, 0.0, 0.2)),
        radius_start=1.80,
        radius_end=2.05,
        collection=support_col,
        material=support_mat,
        steps=36,
    )

    # Stack Compact mRNA (05a) and Actin Protein (05b) DIRECTLY ABOVE THE RIBOSOME on a centered vertical axis!
    compact_objs = [o for o in upper_objs if "actin mrna compact" in o.name.lower()]
    actin_objs = [o for o in upper_objs if "actin protein" in o.name.lower()]
    spire_xy = Vector((rcenter.x, rcenter.y, rmax.z))
    spire_joint_origin = Vector((spire_xy.x, spire_xy.y, rmax.z - 0.8))
    spire_joint_axis = Vector((0.0, 0.0, -1.0))  # Peg points straight DOWN into the top-center of the 80S Ribosome!

    # Flush internal crown sleeve embedded inside the top of the 40S ribosome (invisible from outside, >= 2.1 mm socket wall).
    ribo_top_crown = add_cylinder_strut(
        "Print_Ribo_Top_Crown_Core",
        Vector((spire_xy.x, spire_xy.y, rmax.z - 6.2)),
        Vector((spire_xy.x, spire_xy.y, spire_joint_origin.z + 0.3)),
        3.50,
        3.40,
        support_col,
        support_mat,
    )

    cmin, cmax = world_bounds(compact_objs)
    ccenter = (cmin + cmax) * 0.5
    c_shift = Vector((spire_xy.x - ccenter.x, spire_xy.y - ccenter.y, spire_joint_origin.z + 7.5 - cmin.z))
    for obj in compact_objs:
        bm = bmesh.new()
        bm.from_mesh(obj.data)
        bmesh.ops.translate(bm, vec=c_shift, verts=bm.verts)
        bm.to_mesh(obj.data)
        bm.free()
        obj.data.update()
    bpy.context.view_layer.update()
    cmin2, cmax2 = world_bounds(compact_objs)

    actin_joint_origin = Vector((spire_xy.x, spire_xy.y, cmax2.z + 0.3))
    actin_joint_axis = Vector((0.0, 0.0, -1.0))  # Actin male pin points straight DOWN into Compact mRNA top socket!

    amin, amax = world_bounds(actin_objs)
    acenter = (amin + amax) * 0.5
    a_shift = Vector((spire_xy.x - acenter.x, spire_xy.y - acenter.y, actin_joint_origin.z + 5.0 - amin.z))
    for obj in actin_objs:
        bm = bmesh.new()
        bm.from_mesh(obj.data)
        bmesh.ops.translate(bm, vec=a_shift, verts=bm.verts)
        bm.to_mesh(obj.data)
        bm.free()
        obj.data.update()
    bpy.context.view_layer.update()

    amin2, _ = world_bounds(actin_objs)
    compact_bottom_stem = add_cylinder_strut(
        "Compact_mRNA_Bottom_Stem",
        spire_joint_origin + Vector((0.0, 0.0, 0.2)),
        Vector((spire_xy.x, spire_xy.y, cmin2.z + 2.8)),
        1.40,
        1.50,
        support_col,
        support_mat,
    )
    compact_top_hub = add_cylinder_strut(
        "Compact_mRNA_Actin_Socket_Hub",
        Vector((spire_xy.x, spire_xy.y, cmin2.z + 1.4)),
        Vector((spire_xy.x, spire_xy.y, actin_joint_origin.z + 0.2)),
        2.85,
        2.75,
        support_col,
        support_mat,
    )
    actin_stem = add_cylinder_strut(
        "Actin_Protein_Pin_Stem",
        actin_joint_origin + Vector((0.0, 0.0, 0.2)),
        Vector((spire_xy.x, spire_xy.y, amin2.z + 1.8)),
        1.15,
        1.20,
        support_col,
        support_mat,
    )

    # Flatten procedural Cycles AO links for full-color GLB & preview.
    for mat in bpy.data.materials:
        if not mat.node_tree:
            continue
        bsdf = mat.node_tree.nodes.get("Principled BSDF")
        if bsdf and "Base Color" in bsdf.inputs:
            for link in list(bsdf.inputs["Base Color"].links):
                mat.node_tree.links.remove(link)
            bsdf.inputs["Base Color"].default_value = tuple(mat.diffuse_color)

    assembled_objs = [o for o in bpy.data.objects if o.type == "MESH"]
    asm_min, asm_max = world_bounds(assembled_objs)
    asm_size = asm_max - asm_min
    asm_sinterbox_cm3 = (asm_size.x * asm_size.y * asm_size.z) / 1000.0

    # Save assembled editable .blend, colored .glb, and assembled preview PNG.
    blend_path = out_dir / "gene_expression_3d_print.blend"
    glb_path = out_dir / "gene_expression_3d_print.glb"
    preview_path = out_dir / "gene_expression_3d_print_preview.png"
    bpy.context.preferences.filepaths.save_version = 0
    bpy.ops.wm.save_as_mainfile(filepath=str(blend_path))

    if args.render_preview:
        render_scene_preview(assembled_objs, preview_path)

    bpy.ops.object.select_all(action="SELECT")
    bpy.ops.export_scene.gltf(
        filepath=str(glb_path),
        export_format="GLB",
        use_selection=True,
        export_apply=True,
        export_materials="EXPORT",
    )

    # =========================================================================
    # Build the 8 Watertight Modular STLs with Hidden Protein & Flat-Tab Joints
    # =========================================================================
    mod_col = bpy.data.collections.new("Print_Modules")
    bpy.context.scene.collection.children.link(mod_col)
    mod_mat = make_support_material("print_module_nylon", (0.28, 0.30, 0.34, 1.0))

    # --- Module 01 (full DNA base first, then bisected cleanly at x = 0 into 01a_left + 01b_right) ---
    dna_full_parts = dna_objs + dna_ties_left + dna_ties_right + ([dna_tie_center] if dna_tie_center else []) + split_bosses + [arch_foot_boss]
    dna_unified = join_and_remesh_module(dna_full_parts, "mod_01_dna_full_tmp", args.voxel_mm, mod_col)

    mod_01a = duplicate_object(dna_unified, "01a_dna_base_left", mod_col)
    mod_01b = duplicate_object(dna_unified, "01b_dna_base_right", mod_col)
    bpy.data.objects.remove(dna_unified, do_unlink=True)
    bisect_mesh_x(mod_01a, 0.0, keep_positive=False)
    bisect_mesh_x(mod_01b, 0.0, keep_positive=True)

    # DNA split D-joints at x = 0 (low-profile flat underside tabs at z = 2.8 mm, horizontal cl_h = 0.20 mm).
    for j_idx, jy in enumerate(split_joint_ys):
        j_origin = Vector((0.0, jy, 2.8))
        j_axis = Vector((1.0, 0.0, 0.0))
        peg = make_d_prism(f"dna_split_peg_{j_idx}", j_origin, j_axis, 1.30, 4.3, 1.8, 0.45, mod_col, mod_mat)
        sock = make_d_prism(f"dna_split_sock_{j_idx}", j_origin, j_axis, 1.30 + cl_h, 4.7, 0.8, 0.0, mod_col, mod_mat)
        apply_boolean(mod_01a, peg, "UNION")
        apply_boolean(mod_01b, sock, "DIFFERENCE")

    # Arch foot female D-socket (vertical Z) in 01a_dna_base_left.
    arch_foot_sock = make_d_prism("arch_foot_sock", arch_foot_origin, arch_foot_axis, 1.60 + cl_v, 4.6, 1.0, 0.0, mod_col, mod_mat)
    apply_boolean(mod_01a, arch_foot_sock, "DIFFERENCE")

    # Pol II top female D-socket (vertical Z) in 01b_dna_base_right.
    pol_sock = make_d_prism("pol_sock", pol_joint_origin, pol_joint_axis, 1.50 + cl_v, 4.8, 1.2, 0.0, mod_col, mod_mat)
    apply_boolean(mod_01b, pol_sock, "DIFFERENCE")

    # --- Module 02 split HIDDEN inside Argonaute (1U04, ~8.5 mm solid protein): 02a (Pol II -> Ago) & 02b (Ago -> Ribo) ---
    ago_obj = next(o for o in upper_objs if "argonaute" in o.name.lower())
    ago_min, ago_max = world_bounds([ago_obj])
    ago_c_raw = (ago_min + ago_max) * 0.5

    # Unite the continuous mRNA strand, find the exact strand centerline point beside Argonaute,
    # seat Argonaute symmetrically around it, and subtract a local 3.6 mm sphere to split into 2 islands.
    mrna_strand_tmp = join_and_remesh_module([m3_obj, cds_obj, pol_exit_tube], "mrna_strand_split_tmp", args.voxel_mm, mod_col)
    ago_strand_pt = nearest_vertex_in_objects([mrna_strand_tmp], ago_c_raw)
    ago_shift = ago_strand_pt - ago_c_raw
    bm_ago = bmesh.new()
    bm_ago.from_mesh(ago_obj.data)
    bmesh.ops.translate(bm_ago, vec=ago_shift, verts=bm_ago.verts)
    bm_ago.to_mesh(ago_obj.data)
    bm_ago.free()
    ago_obj.data.update()
    ago_c = ago_strand_pt.copy()

    bm_sph = bmesh.new()
    bmesh.ops.create_icosphere(bm_sph, subdivisions=3, radius=3.6)
    bmesh.ops.translate(bm_sph, vec=ago_c, verts=bm_sph.verts)
    sph_mesh = bpy.data.meshes.new("ago_split_sph_mesh")
    bm_sph.to_mesh(sph_mesh)
    bm_sph.free()
    sph_obj = bpy.data.objects.new("ago_split_sph", sph_mesh)
    mod_col.objects.link(sph_obj)
    apply_boolean(mrna_strand_tmp, sph_obj, "DIFFERENCE")

    # Extract the two major connected islands of the split mRNA strand.
    bm_sp = bmesh.new()
    bm_sp.from_mesh(mrna_strand_tmp.data)
    bm_sp.verts.ensure_lookup_table()
    vis = [False] * len(bm_sp.verts)
    strand_islands: list[list[int]] = []
    for iv, v in enumerate(bm_sp.verts):
        if vis[iv]:
            continue
        isl = []
        q = deque([v])
        vis[iv] = True
        while q:
            cur = q.popleft()
            isl.append(cur.index)
            for e in cur.link_edges:
                other = e.other_vert(cur)
                if not vis[other.index]:
                    vis[other.index] = True
                    q.append(other)
        strand_islands.append(isl)
    bm_sp.free()
    strand_islands.sort(key=len, reverse=True)
    if len(strand_islands) < 2:
        raise RuntimeError("Argonaute mRNA split did not produce 2 strand islands")

    def extract_island_obj(src_obj: bpy.types.Object, keep_indices: set[int], out_name: str) -> bpy.types.Object:
        dup = duplicate_object(src_obj, out_name, mod_col)
        bm_i = bmesh.new()
        bm_i.from_mesh(dup.data)
        bm_i.verts.ensure_lookup_table()
        drop = [v for v in bm_i.verts if v.index not in keep_indices]
        if drop:
            bmesh.ops.delete(bm_i, geom=drop, context="VERTS")
        bm_i.to_mesh(dup.data)
        bm_i.free()
        dup.data.update()
        return dup

    isl0_obj = extract_island_obj(mrna_strand_tmp, set(strand_islands[0]), "mrna_isl0_tmp")
    isl1_obj = extract_island_obj(mrna_strand_tmp, set(strand_islands[1]), "mrna_isl1_tmp")
    bpy.data.objects.remove(mrna_strand_tmp, do_unlink=True)

    d0_pol = (nearest_vertex_in_objects([isl0_obj], pol_joint_origin) - pol_joint_origin).length
    d1_pol = (nearest_vertex_in_objects([isl1_obj], pol_joint_origin) - pol_joint_origin).length
    if d0_pol <= d1_pol:
        strand_02a, strand_02b = isl0_obj, isl1_obj
    else:
        strand_02a, strand_02b = isl1_obj, isl0_obj

    ago_entry_a = nearest_vertex_in_objects([strand_02a], ago_c)
    ago_entry_b = nearest_vertex_in_objects([strand_02b], ago_c)
    ago_axis = (ago_c - ago_entry_a).normalized()  # Peg on 02a points straight into Argonaute center

    # Bridge 02b strand solidly into Argonaute and reinforce Argonaute's inner core so socket walls are >= 2.2 mm.
    ago_b_bridge = add_cylinder_strut("Print_Ago_02b_Bridge", ago_entry_b, ago_c, 1.65, 1.95, support_col, support_mat)
    ago_core_sleeve = add_cylinder_strut(
        "Print_Ago_Socket_Core",
        ago_entry_a - ago_axis * 0.2,
        ago_entry_a + ago_axis * 5.2,
        3.65,
        3.55,
        support_col,
        support_mat,
    )

    rbp_candidates = [
        o for o in upper_objs
        if o not in ribo_objs and o not in compact_objs and o not in actin_objs and o not in (m3_obj, cds_obj, ago_obj)
    ]
    mrna_02a_parts = [strand_02a]
    mrna_02b_parts = [strand_02b, ago_obj, ago_b_bridge, ago_core_sleeve]
    for rbp in rbp_candidates:
        r_min, r_max = world_bounds([rbp])
        rc = (r_min + r_max) * 0.5
        p_a = nearest_vertex_in_objects([strand_02a], rc)
        p_b = nearest_vertex_in_objects([strand_02b], rc)
        if (p_a - rc).length <= (p_b - rc).length:
            mrna_02a_parts.append(rbp)
            if (p_a - rc).length > 0.2:
                mrna_02a_parts.append(add_cylinder_strut(f"rbp_weld_{rbp.name[:12]}", rc, p_a, 1.55, 1.55, mod_col, mod_mat))
        else:
            mrna_02b_parts.append(rbp)
            if (p_b - rc).length > 0.2:
                mrna_02b_parts.append(add_cylinder_strut(f"rbp_weld_{rbp.name[:12]}", rc, p_b, 1.55, 1.55, mod_col, mod_mat))

    mod_02a = join_and_remesh_module(mrna_02a_parts, "02a_mrna_pol_to_ago", args.voxel_mm, mod_col)
    mod_02b = join_and_remesh_module(mrna_02b_parts, "02b_mrna_ago_to_ribo", args.voxel_mm, mod_col)
    # Seal any narrow kissing slots between curved RBPs (e.g. Pumilio crescent) and the mRNA tube before adding joints
    smooth_protein_crevices(mod_02a, dilate_mm=0.58, erode_mm=0.45, voxel_mm=0.36, smooth_iters=3)
    smooth_protein_crevices(mod_02b, dilate_mm=0.52, erode_mm=0.40, voxel_mm=0.36, smooth_iters=3)
    bpy.data.objects.remove(strand_02a, do_unlink=True)
    bpy.data.objects.remove(strand_02b, do_unlink=True)

    pol_peg = make_d_prism("pol_peg", pol_joint_origin, pol_joint_axis, 1.50, 4.4, 1.8, 0.5, mod_col, mod_mat)
    ago_peg = make_d_prism("ago_peg", ago_entry_a, ago_axis, 1.30, 4.0, 2.2, 0.45, mod_col, mod_mat)
    apply_boolean(mod_02a, pol_peg, "UNION")
    apply_boolean(mod_02a, ago_peg, "UNION")

    # Female D-socket hidden completely inside Argonaute (1U04), flat-up, cl_h = 0.20 mm (>= 2.1 mm walls).
    ago_sock = make_d_prism("ago_sock", ago_entry_a, ago_axis, 1.30 + cl_h, 4.4, 1.2, 0.0, mod_col, mod_mat)
    # Beefed-up 1.65 mm radius (3.3 mm dia) ribosome peg for optional arch-free testing.
    ribo_in_peg = make_d_prism("ribo_in_peg", mrna_ribo_origin, mrna_ribo_axis, 1.65, 5.0, 2.2, 0.5, mod_col, mod_mat)
    apply_boolean(mod_02b, ago_sock, "DIFFERENCE")
    apply_boolean(mod_02b, ribo_in_peg, "UNION")

    # --- Module 03: 80S Ribosome + docked tRNA + Nascent peptide + direct exiting 5' mRNA (3 female D-sockets) ---
    mod_03 = join_and_remesh_module(ribo_objs + [ribo_top_crown], "03_ribosome_80s_complex", 0.48, mod_col)
    smooth_protein_crevices(mod_03, dilate_mm=0.55, erode_mm=0.32, voxel_mm=0.42, smooth_iters=4)
    ribo_in_sock = make_d_prism("ribo_in_sock", mrna_ribo_origin, mrna_ribo_axis, 1.65 + cl_v, 5.4, 1.5, 0.0, mod_col, mod_mat)
    arch_top_sock = make_d_prism("arch_top_sock", arch_top_origin, arch_top_axis, 1.60 + cl_h, 4.8, 1.5, 0.0, mod_col, mod_mat)
    spire_sock = make_d_prism("spire_sock", spire_joint_origin, spire_joint_axis, 1.30 + cl_v, 4.6, 1.2, 0.0, mod_col, mod_mat)
    apply_boolean(mod_03, ribo_in_sock, "DIFFERENCE")
    apply_boolean(mod_03, arch_top_sock, "DIFFERENCE")
    apply_boolean(mod_03, spire_sock, "DIFFERENCE")

    # --- Module 04: Optional Curved Ribosome Support Arch (male D-pegs at both ends) ---
    mod_04 = join_and_remesh_module([arch_tube], "04_ribosome_support_arch", args.voxel_mm, mod_col)
    arch_foot_peg = make_d_prism("arch_foot_peg", arch_foot_origin, arch_foot_axis, 1.60, 4.2, 1.8, 0.5, mod_col, mod_mat)
    arch_top_peg = make_d_prism("arch_top_peg", arch_top_origin, arch_top_axis, 1.60, 4.4, 2.0, 0.5, mod_col, mod_mat)
    apply_boolean(mod_04, arch_foot_peg, "UNION")
    apply_boolean(mod_04, arch_top_peg, "UNION")

    # --- Module 05a: Compact mRNA (centered vertical pillar into top of Ribosome + top vertical D-socket for Actin) ---
    mod_05a = join_and_remesh_module(compact_objs + [compact_bottom_stem, compact_top_hub], "05a_compact_mrna", args.voxel_mm, mod_col)
    spire_peg = make_d_prism("spire_peg", spire_joint_origin, spire_joint_axis, 1.30, 4.2, 1.8, 0.45, mod_col, mod_mat)
    actin_sock = make_d_prism("actin_sock", actin_joint_origin, actin_joint_axis, 1.00 + cl_v, 4.0, 1.0, 0.0, mod_col, mod_mat)
    apply_boolean(mod_05a, spire_peg, "UNION")
    apply_boolean(mod_05a, actin_sock, "DIFFERENCE")

    # --- Module 05b: Sprued 2x Actin Protein (1J6Z) pair (>= 22 x 19 x 11 mm sieve-safe frame + 1 spare!) ---
    actin_single = join_and_remesh_module(actin_objs + [actin_stem], "actin_single_tmp", 0.28, mod_col)
    actin_peg = make_d_prism("actin_peg", actin_joint_origin, actin_joint_axis, 1.00, 3.6, 1.6, 0.4, mod_col, mod_mat)
    apply_boolean(actin_single, actin_peg, "UNION")
    orient_module_flat(actin_single, use_pca=True)

    # Identify which X-end of actin_single is the wider Actin protein crown (away from the 2.0 mm D-pin tip)
    ac_verts = [v.co.copy() for v in actin_single.data.vertices]
    ax_min = min(v.x for v in ac_verts)
    ax_max = max(v.x for v in ac_verts)
    y_span_left = max(v.y for v in ac_verts if v.x < ax_min + 3.5) - min(v.y for v in ac_verts if v.x < ax_min + 3.5)
    y_span_right = max(v.y for v in ac_verts if v.x > ax_max - 3.5) - min(v.y for v in ac_verts if v.x > ax_max - 3.5)
    crown_at_max = y_span_right >= y_span_left
    crown_x = ax_max if crown_at_max else ax_min
    out_dir_x = 1.0 if crown_at_max else -1.0

    # Place 2 identical Actin copies (primary + spare) spaced 11.6 mm in Y on a 2.6 mm sprue bar with 1.95 mm snip gates
    actin_copy_a = duplicate_object(actin_single, "actin_copy_a_tmp", mod_col)
    actin_copy_b = duplicate_object(actin_single, "actin_copy_b_tmp", mod_col)
    bpy.data.objects.remove(actin_single, do_unlink=True)
    for copy_obj, dy_off in ((actin_copy_a, -5.8), (actin_copy_b, 5.8)):
        bm_cp = bmesh.new()
        bm_cp.from_mesh(copy_obj.data)
        bmesh.ops.translate(bm_cp, vec=Vector((0.0, dy_off, 0.0)), verts=bm_cp.verts)
        bm_cp.to_mesh(copy_obj.data)
        bm_cp.free()
        copy_obj.data.update()

    runner_x = crown_x + out_dir_x * 4.4
    sprue_parts = [actin_copy_a, actin_copy_b]
    for idx_g, dy_off in enumerate((-5.8, 5.8)):
        # Find actual Actin surface point at this Y copy so gate embeds 1.5 mm solidly into Actin crown
        src_cp = actin_copy_a if idx_g == 0 else actin_copy_b
        gate_attach = nearest_vertex_in_objects([src_cp], Vector((crown_x, dy_off, 2.6)))
        gate = add_cylinder_strut(
            f"actin_sprue_gate_{idx_g}",
            gate_attach - Vector((out_dir_x * 1.4, 0.0, 0.0)),
            Vector((runner_x, dy_off, 2.2)),
            0.98,
            1.02,
            mod_col,
            mod_mat,
        )
        sprue_parts.append(gate)

    # Transverse runner bar (flush on z=0) + 11.0 mm vertical sieve-guard tab so bbox >= 22 x 19 x 11 mm
    sprue_bar = add_box_bar(
        "actin_sprue_runner",
        Vector((runner_x, -8.2, 0.0)),
        Vector((runner_x, 8.2, 0.0)),
        width_mm=3.2,
        height_mm=3.2,
        collection=mod_col,
        material=mod_mat,
    )
    sprue_tab = add_box_bar(
        "actin_sprue_sieve_guard",
        Vector((runner_x, -3.5, 0.0)),
        Vector((runner_x, 3.5, 0.0)),
        width_mm=3.2,
        height_mm=11.0,
        collection=mod_col,
        material=mod_mat,
    )
    sprue_parts.extend([sprue_bar, sprue_tab])
    mod_05b = join_and_remesh_module(sprue_parts, "05b_actin_protein", 0.26, mod_col)
    for tmp_p in (actin_copy_a, actin_copy_b, sprue_bar, sprue_tab):
        if tmp_p.name in bpy.data.objects:
            bpy.data.objects.remove(tmp_p, do_unlink=True)
    for g_obj in [o for o in list(bpy.data.objects) if o.name.startswith("actin_sprue_gate_")]:
        bpy.data.objects.remove(g_obj, do_unlink=True)

    # Orient each module flat on z = 0 for optimal printing, audit, and export individual STLs.
    module_specs = [
        (mod_01a, False),  # Already flat on z = 0
        (mod_01b, False),  # Already flat on z = 0
        (mod_02a, True),   # PCA-flat
        (mod_02b, True),   # PCA-flat
        (mod_03, True),    # PCA-flat so ribosome + direct mRNA exit tail lie flat!
        (mod_04, True),    # PCA-flat (lies flat on its arch plane!)
        (mod_05a, False),  # Compact flat rosette with vertical top socket
        (mod_05b, False),  # Already flat on z = 0 with 11 mm sieve-guard tab!
    ]
    # Remove stale legacy STL names from previous 6- and 7-piece builds.
    for stale_name in ("02_mrna_with_rbps.stl", "02a_mrna_3utr_rbps.stl", "02b_mrna_coding_rbps.stl", "05_compact_mrna_actin.stl"):
        stale_f = mod_dir / stale_name
        if stale_f.exists():
            stale_f.unlink()

    module_reports = []
    total_mod_sinterbox = 0.0
    total_mod_volume = 0.0
    for mod_obj, use_pca in module_specs:
        keep_largest_island(mod_obj)
        # Clean boolean sliver edges & quantize safely for float32 binary STL so Magics sees 0 errors.
        bm_fix = bmesh.new()
        bm_fix.from_mesh(mod_obj.data)
        bmesh.ops.remove_doubles(bm_fix, verts=bm_fix.verts[:], dist=2.5e-3)
        bmesh.ops.dissolve_degenerate(bm_fix, edges=bm_fix.edges[:], dist=2.5e-3)
        bmesh.ops.triangulate(bm_fix, faces=bm_fix.faces[:])
        bmesh.ops.recalc_face_normals(bm_fix, faces=bm_fix.faces[:])
        nm_count = sum(1 for e in bm_fix.edges if not e.is_manifold)
        bm_fix.to_mesh(mod_obj.data)
        bm_fix.free()
        mod_obj.data.update()
        if nm_count > 0:
            bpy.ops.object.select_all(action="DESELECT")
            mod_obj.select_set(True)
            bpy.context.view_layer.objects.active = mod_obj
            rm = mod_obj.modifiers.new("Final_Manifold_Fix", "REMESH")
            rm.mode = "VOXEL"
            rm.voxel_size = 0.22
            rm.use_smooth_shade = False
            bpy.ops.object.modifier_apply(modifier=rm.name)
            keep_largest_island(mod_obj)

        mod_obj.data.materials.clear()
        mod_obj.data.materials.append(mod_mat)
        orient_info = orient_module_flat(mod_obj, use_pca=use_pca)
        audit_info = audit_mesh_basic(mod_obj)
        stl_out = mod_dir / f"{mod_obj.name}.stl"
        bpy.ops.object.select_all(action="DESELECT")
        mod_obj.select_set(True)
        bpy.context.view_layer.objects.active = mod_obj
        bpy.ops.wm.stl_export(filepath=str(stl_out), export_selected_objects=True, ascii_format=False)

        total_mod_sinterbox += orient_info["sinterbox_cm3"]
        total_mod_volume += audit_info["volume_cm3"]
        module_reports.append({
            "name": mod_obj.name,
            "stl": str(stl_out),
            **orient_info,
            **audit_info,
        })

    # Pack all 8 flat modules tightly using true-shape 2D occupancy nesting (concave pockets filled, >= 6.0 mm gap).
    plate_objs = [m for m, _ in module_specs]
    plate_bbox_mm, plate_sinterbox_cm3 = pack_modules_true_shape(plate_objs, clearance_mm=6.0, grid_mm=2.0)

    plate_stl = out_dir / "modules_packed_plate.stl"
    bpy.ops.object.select_all(action="DESELECT")
    for o in plate_objs:
        o.select_set(True)
    bpy.context.view_layer.objects.active = plate_objs[0]
    bpy.ops.wm.stl_export(filepath=str(plate_stl), export_selected_objects=True, ascii_format=False)

    plate_preview = None
    if args.render_preview:
        plate_preview = out_dir / "modules_packed_preview.png"
        render_scene_preview(plate_objs, plate_preview, cam_offset_factor=(0.0, -0.02, 1.85))

    report = {
        "target_process": "SLS / HP MJF Nylon (PA12, PA11) or Tough SLA Resin (Modular 8-Piece Kit)",
        "scale_multiplier": args.scale,
        "physical_scale": f"1 nm = {0.4 * args.scale:g} mm",
        "joint_clearance_vertical_mm": cl_v,
        "joint_clearance_horizontal_mm": cl_h,
        "upper_assembly_rotation_deg": chosen_deg,
        "assembled_bounding_box_mm": [round(asm_size.x, 2), round(asm_size.y, 2), round(asm_size.z, 2)],
        "assembled_sinterbox_cm3": round(asm_sinterbox_cm3, 1),
        "modular_combined_sinterbox_cm3": round(total_mod_sinterbox, 1),
        "packed_plate_bbox_mm": plate_bbox_mm,
        "packed_plate_sinterbox_cm3": plate_sinterbox_cm3,
        "sinterbox_reduction_pct": round(100.0 * (1.0 - total_mod_sinterbox / max(asm_sinterbox_cm3, 1e-6)), 1),
        "modular_total_volume_cm3": round(total_mod_volume, 2),
        "max_module_build_height_mm": max(m["print_height_z_mm"] for m in module_reports),
        "all_modules_watertight": all(m["watertight"] for m in module_reports),
        "all_modules_single_body": all(m["single_connected_body"] for m in module_reports),
        "trna_placement": trna_info,
        "modules": module_reports,
        "outputs": {
            "blend": str(blend_path),
            "glb_multicolor": str(glb_path),
            "modules_dir": str(mod_dir),
            "packed_plate_stl": str(plate_stl),
            "assembled_preview_png": str(preview_path) if args.render_preview else None,
            "packed_plate_preview_png": str(plate_preview) if plate_preview else None,
        },
    }
    report_path = out_dir / "gene_expression_3d_print_report.json"
    report_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
