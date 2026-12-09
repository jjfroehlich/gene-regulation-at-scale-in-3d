#!/usr/bin/env python3
"""Shared exact-scale (1 nm = 1.5 mm) geometry, miniature paint palette, desk scene & MSLA STL core.

Reads ``src/scene_manifest.json`` and extracts crisp, un-smoothed PyMOL molecular surface
meshes from ``outputs/canonical/gene_expression_surface_style.blend`` (read-only) at exact
3.75x canonical scale (1 nm = 1.5 mm):
  - ACTB genomic DNA (3,954 bp):         2,016.54 mm contour, 3.0 mm B-form helix diameter
  - ACTB unspliced pre-mRNA (3,454 nt):  1,554.30 mm contour, 1.5 mm ssRNA diameter
  - ACTB mature spliced mRNA (1,852 nt):   833.40 mm contour, 1.5 mm ssRNA diameter
  - All real canonical PyMOL proteins at exact 1 nm = 1.5 mm (un-smoothed 30k-80k faces).
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Callable

import bmesh
import bpy
import numpy as np
from mathutils import Euler, Matrix, Vector

ROOT = Path(__file__).resolve().parents[3]
MANIFEST_PATH = ROOT / "src" / "scene_manifest.json"
CANONICAL_NM_TO_MM = 0.4
PRINT_NM_TO_MM = 1.5  # Exact 1 nm = 1.5 mm (Warhammer-statue scale: 3.0 mm DNA, 1.5 mm RNA, 45 mm 80S Ribosome)
CANONICAL_TO_PRINT_SCALE = PRINT_NM_TO_MM / CANONICAL_NM_TO_MM  # 3.75x

ASSET_GROUPS: dict[str, list[str]] = {
    "nucleosome": ["Nucleosome (1AOI) surface protein", "Nucleosome (1AOI) surface nucleic"],
    "p53": ["p53 tetramer bound to DNA (3TS8) surface protein", "p53 tetramer bound to DNA (3TS8) surface nucleic"],
    "cas9": ["Cas9 (4UN3) surface protein", "Cas9 (4UN3) surface nucleic"],
    "tf1": ["Transcription factor 1 (6ML2) surface protein", "Transcription factor 1 (6ML2) surface nucleic"],
    "tf3": ["Transcription factor 3 (3G73) surface protein", "Transcription factor 3 (3G73) surface nucleic"],
    "tf4": ["Transcription factor 4 (6KKS) surface protein", "Transcription factor 4 (6KKS) surface nucleic"],
    "pol2": [
        "RNA polymerase II elongation complex (2E2I) surface protein",
        "RNA polymerase II elongation complex (2E2I) surface nucleic",
    ],
    "pabp": ["Poly(A)-binding RBP (1CVJ) surface protein", "Poly(A)-binding RBP (1CVJ) surface nucleic"],
    "hur": ["HuR-like RBP (4ED5) surface protein", "HuR-like RBP (4ED5) surface nucleic"],
    "pumilio": ["Pumilio RBP (3Q0Q) surface protein", "Pumilio RBP (3Q0Q) surface nucleic"],
    "argonaute": ["Argonaute (1U04) surface protein"],
    "ms2": ["MS2 coat protein MCP (1ZDH) surface protein", "MS2 coat protein MCP (1ZDH) surface nucleic"],
    "mcherry": ["mCherry/RFP tag (2H5Q) surface protein"],
    "ribosome": [
        "Ribosome large subunit (4UG0) surface protein",
        "Ribosome large subunit (4UG0) surface nucleic",
        "Ribosome small subunit (4UG0) surface protein",
        "Ribosome small subunit (4UG0) surface nucleic",
    ],
    "nascent": ["Nascent actin polypeptide surface protein"],
    "trna": ["Standalone tRNA (4TNA) surface nucleic"],
    "actin": ["Actin protein (1J6Z) surface protein"],
}


def load_manifest_specs(nm_to_mm: float = PRINT_NM_TO_MM) -> dict:
    """Read exact biological lengths and exon/intron/UTR segment tables from src/scene_manifest.json."""
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    units = manifest["units"]
    dna_bp_rise = float(units["dna_bp_rise_nm"]) * nm_to_mm
    rna_nt_rise = float(units["mrna_nt_contour_nm"]) * nm_to_mm

    dna_ann = manifest["procedural_nucleic_acids"]["dna"]["gene_annotation"]
    dna_segments = list(dna_ann["segments"])
    total_dna_bp = sum(int(s["length_bp"]) for s in dna_segments)

    pre_mrna_segments = [s for s in dna_segments if s["kind"] != "promoter"]
    total_pre_nt = sum(int(s["length_bp"]) for s in pre_mrna_segments)

    mrna_segments = list(manifest["mrna"]["segments"])
    total_mrna_nt = sum(int(s["nt"]) for s in mrna_segments)

    return {
        "nm_to_mm": nm_to_mm,
        "dna_bp_rise_mm": dna_bp_rise,
        "rna_nt_rise_mm": rna_nt_rise,
        "dna_total_bp": total_dna_bp,
        "dna_target_mm": total_dna_bp * dna_bp_rise,
        "dna_segments": dna_segments,
        "pre_mrna_total_nt": total_pre_nt,
        "pre_mrna_target_mm": total_pre_nt * rna_nt_rise,
        "pre_mrna_segments": pre_mrna_segments,
        "mrna_total_nt": total_mrna_nt,
        "mrna_target_mm": total_mrna_nt * rna_nt_rise,
        "mrna_segments": mrna_segments,
    }


def make_ao_material(
    name: str,
    rgba: tuple[float, float, float, float],
    roughness: float = 0.44,
    metallic: float = 0.0,
    ao_factor: float = 0.56,
    ao_dist: float = 3.2,
) -> bpy.types.Material:
    mat = bpy.data.materials.get(name)
    if mat is None:
        mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    nt = mat.node_tree
    nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    bsdf = nt.nodes.new("ShaderNodeBsdfPrincipled")
    bsdf.inputs["Base Color"].default_value = rgba
    bsdf.inputs["Roughness"].default_value = roughness
    bsdf.inputs["Metallic"].default_value = metallic
    if "Coat Weight" in bsdf.inputs:
        bsdf.inputs["Coat Weight"].default_value = 0.08
        bsdf.inputs["Coat Roughness"].default_value = 0.38

    ao = nt.nodes.new("ShaderNodeAmbientOcclusion")
    ao.samples = 10
    ao.inputs["Distance"].default_value = ao_dist
    mix = nt.nodes.new("ShaderNodeMix")
    mix.data_type = "RGBA"
    mix.blend_type = "MULTIPLY"
    mix.inputs["Factor"].default_value = ao_factor
    mix.inputs[6].default_value = rgba
    nt.links.new(ao.outputs["Color"], mix.inputs[7])
    nt.links.new(mix.outputs[2], bsdf.inputs["Base Color"])
    nt.links.new(bsdf.outputs["BSDF"], out.inputs["Surface"])
    return mat


def create_canonical_sculpture_palette() -> dict[str, bpy.types.Material]:
    """Biologically logical museum-art palette:
    - Machinery & regulatory proteins: harmonious warm ivory/limestone monochrome (dark-wash crevices).
    - Nucleic acids: cool-to-warm Central Dogma progression where coding exons stay warm gold/amber
      and non-coding introns stay quiet muted slate/taupe.
    - Final protein product (Actin): single vivid crimson-coral focal accent.
    """
    return {
        "plinth_slate": make_ao_material("sc_plinth_slate", (0.042, 0.046, 0.052, 1.0), roughness=0.40, metallic=0.05, ao_factor=0.35),
        # DNA: Sapphire promoter, Champagne-Gold exons, Muted Slate-Blue introns
        "dna_promoter_blue": make_ao_material("sc_dna_promoter", (0.14, 0.30, 0.62, 1.0), roughness=0.40),
        "dna_exon_orange": make_ao_material("sc_dna_exon", (0.84, 0.64, 0.24, 1.0), roughness=0.38),
        "dna_intron_olive": make_ao_material("sc_dna_intron", (0.24, 0.32, 0.42, 1.0), roughness=0.44),
        # Unspliced pre-mRNA: Warm Amber exons (kept), Quiet Mauve-Taupe introns (spliced out)
        "pre_mrna_exon": make_ao_material("sc_pre_mrna_exon", (0.86, 0.54, 0.20, 1.0), roughness=0.38),
        "pre_mrna_intron": make_ao_material("sc_pre_mrna_intron", (0.42, 0.36, 0.42, 1.0), roughness=0.44),
        # Mature mRNA: Sage-Teal 5' UTR, Rich Terracotta CDS, Warm Sand-Gold 3' UTR, Pearl-Champagne Poly(A) tail
        "mrna_5utr": make_ao_material("sc_mrna_5utr", (0.28, 0.56, 0.52, 1.0), roughness=0.40),
        "mrna_cds": make_ao_material("sc_mrna_cds", (0.88, 0.42, 0.14, 1.0), roughness=0.38),
        "mrna_3utr": make_ao_material("sc_mrna_3utr", (0.76, 0.62, 0.30, 1.0), roughness=0.40),
        "mrna_polya": make_ao_material("sc_mrna_polya", (0.90, 0.84, 0.68, 1.0), roughness=0.38),
        # Machinery & regulatory proteins: architectural warm ivory / bone / stone monochrome
        "protein_context": make_ao_material("sc_protein_context", (0.70, 0.67, 0.62, 1.0), roughness=0.42, ao_factor=0.62),
        "protein_pol2": make_ao_material("sc_protein_pol2", (0.62, 0.64, 0.68, 1.0), roughness=0.40, ao_factor=0.62),
        "protein_ribo_60s": make_ao_material("sc_ribo_60s", (0.76, 0.73, 0.68, 1.0), roughness=0.40, ao_factor=0.64),
        "protein_ribo_40s": make_ao_material("sc_ribo_40s", (0.86, 0.83, 0.77, 1.0), roughness=0.40, ao_factor=0.64),
        "ribo_60s_rrna": make_ao_material("sc_ribo_60s_rrna", (0.88, 0.60, 0.34, 1.0), roughness=0.38, ao_factor=0.62),
        "ribo_40s_rrna": make_ao_material("sc_ribo_40s_rrna", (0.92, 0.76, 0.44, 1.0), roughness=0.38, ao_factor=0.62),
        "protein_rbp": make_ao_material("sc_protein_rbp", (0.68, 0.66, 0.62, 1.0), roughness=0.42, ao_factor=0.62),
        "protein_ago": make_ao_material("sc_protein_ago", (0.64, 0.60, 0.58, 1.0), roughness=0.40, ao_factor=0.62),
        # Final translated protein product: single dramatic crimson-coral accent
        "actin_coral": make_ao_material("sc_actin_coral", (0.86, 0.20, 0.15, 1.0), roughness=0.34, ao_factor=0.52),
        "resin_clay": make_ao_material("sc_resin_clay", (0.50, 0.52, 0.55, 1.0), roughness=0.32, metallic=0.02, ao_factor=0.62),
        "resin_dark_base": make_ao_material("sc_resin_dark_base", (0.10, 0.11, 0.13, 1.0), roughness=0.34, metallic=0.04, ao_factor=0.30),
    }


def extract_canonical_assets(scale: float = CANONICAL_TO_PRINT_SCALE) -> dict[str, list[tuple[bpy.types.Mesh, bpy.types.Material | None, str]]]:
    """Extract centered, world-baked, UN-SMOOTHED molecular meshes at exact 1 nm = 1.5 mm scale."""
    templates: dict[str, list[tuple[bpy.types.Mesh, bpy.types.Material | None, str]]] = {}
    for key, obj_names in ASSET_GROUPS.items():
        objs = [bpy.data.objects.get(n) for n in obj_names]
        objs = [o for o in objs if o is not None and o.type == "MESH"]
        if not objs:
            continue
        all_pts = [o.matrix_world @ Vector(c) for o in objs for c in o.bound_box]
        vmin = Vector((min(p.x for p in all_pts), min(p.y for p in all_pts), min(p.z for p in all_pts)))
        vmax = Vector((max(p.x for p in all_pts), max(p.y for p in all_pts), max(p.z for p in all_pts)))
        center = (vmin + vmax) * 0.5

        parts = []
        for o in objs:
            me = o.data.copy()
            me.name = f"tpl_{key}_{o.name[:24]}"
            bm = bmesh.new()
            bm.from_mesh(me)
            mat_bake = Matrix.Scale(scale, 4) @ Matrix.Translation(-center) @ o.matrix_world
            bmesh.ops.transform(bm, matrix=mat_bake, verts=bm.verts)
            bm.normal_update()
            bm.to_mesh(me)
            bm.free()
            mat0 = o.data.materials[0] if o.data.materials else None
            parts.append((me, mat0, o.name.lower()))
        templates[key] = parts
    return templates


def place_asset(
    col: bpy.types.Collection,
    templates: dict,
    key: str,
    location: Vector,
    rot_deg: tuple[float, float, float] = (0.0, 0.0, 0.0),
    override_mat: bpy.types.Material | None = None,
    nucleic_mat: bpy.types.Material | None = None,
    palette: dict[str, bpy.types.Material] | None = None,
    name_prefix: str = "",
) -> list[bpy.types.Object]:
    created = []
    if key not in templates:
        return created
    eul = Euler(tuple(math.radians(a) for a in rot_deg), "XYZ")
    for idx, (me, orig_mat, orig_lname) in enumerate(templates[key]):
        obj = bpy.data.objects.new(f"{name_prefix}{key}_{idx}", me.copy())
        obj.location = Vector(location)
        obj.rotation_euler = eul
        obj.data.materials.clear()
        # Only match genuine nucleic-acid surfaces (not proteins whose PDB name mentions DNA/RNA, e.g. p53 bound to DNA or RNA Pol II!)
        is_nucleic = "nucleic" in orig_lname
        if key == "ribosome" and palette is not None:
            if "large" in orig_lname or "60s" in orig_lname:
                obj.data.materials.append(palette["ribo_60s_rrna"] if is_nucleic else palette["protein_ribo_60s"])
            else:
                obj.data.materials.append(palette["ribo_40s_rrna"] if is_nucleic else palette["protein_ribo_40s"])
        elif is_nucleic and nucleic_mat is not None:
            obj.data.materials.append(nucleic_mat)
        elif override_mat is not None:
            obj.data.materials.append(override_mat)
        elif orig_mat is not None:
            obj.data.materials.append(orig_mat)
        col.objects.link(obj)
        created.append(obj)
    return created


# ---------------------------------------------------------------------------
# Arc-Length Math, Calibration & Exact Nucleic Acid Builders
# ---------------------------------------------------------------------------

def polyline_length(pts: list[Vector]) -> float:
    return sum((pts[i] - pts[i - 1]).length for i in range(1, len(pts)))


def resample_polyline(pts: list[Vector], step_mm: float) -> tuple[list[Vector], list[float]]:
    cum = [0.0]
    for i in range(1, len(pts)):
        cum.append(cum[-1] + (pts[i] - pts[i - 1]).length)
    total = cum[-1]
    n_steps = max(48, int(round(total / step_mm)))
    out_pts: list[Vector] = []
    out_s: list[float] = []
    seg = 0
    for k in range(n_steps + 1):
        s = total * k / n_steps
        while seg < len(cum) - 2 and cum[seg + 1] < s:
            seg += 1
        d = max(1e-8, cum[seg + 1] - cum[seg])
        u = (s - cum[seg]) / d
        out_pts.append(pts[seg].lerp(pts[seg + 1], u))
        out_s.append(s)
    return out_pts, out_s


def calibrate_curve_length(
    curve_fn: Callable[[float], list[Vector]],
    target_mm: float,
    lo: float,
    hi: float,
    iterations: int = 26,
) -> tuple[list[Vector], float, float]:
    pts_lo = curve_fn(lo)
    len_lo = polyline_length(pts_lo)
    pts_hi = curve_fn(hi)
    len_hi = polyline_length(pts_hi)
    increasing = len_hi >= len_lo

    best_param, best_pts, best_err = lo, pts_lo, abs(len_lo - target_mm)
    a, b = lo, hi
    for _ in range(iterations):
        mid = 0.5 * (a + b)
        pts_m = curve_fn(mid)
        len_m = polyline_length(pts_m)
        err = abs(len_m - target_mm)
        if err < best_err:
            best_err, best_param, best_pts = err, mid, pts_m
        if (len_m < target_mm) == increasing:
            a = mid
        else:
            b = mid
    return best_pts, polyline_length(best_pts), best_param


def _bishop_frames(pts: list[Vector]) -> list[tuple[Vector, Vector, Vector]]:
    n = len(pts)
    tangents = []
    for i in range(n):
        if i == 0:
            t = (pts[1] - pts[0]).normalized()
        elif i == n - 1:
            t = (pts[-1] - pts[-2]).normalized()
        else:
            t = (pts[i + 1] - pts[i - 1]).normalized()
        tangents.append(t)

    ref = Vector((0.0, 0.0, 1.0)) if abs(tangents[0].z) < 0.9 else Vector((1.0, 0.0, 0.0))
    normal = (ref - tangents[0] * ref.dot(tangents[0])).normalized()
    frames = [(tangents[0], normal, tangents[0].cross(normal).normalized())]
    for i in range(1, n):
        t_prev, n_prev, _ = frames[-1]
        t_cur = tangents[i]
        n_cur = t_prev.rotation_difference(t_cur) @ n_prev
        n_cur = (n_cur - t_cur * n_cur.dot(t_cur)).normalized()
        frames.append((t_cur, n_cur, t_cur.cross(n_cur).normalized()))
    return frames


def _load_obj_verts_faces(obj_path: Path) -> tuple[np.ndarray, list[tuple[int, ...]]]:
    """Fast pure-Python OBJ vertex/face loader for PyMOL tiling modules."""
    verts: list[tuple[float, float, float]] = []
    faces: list[tuple[int, ...]] = []
    with obj_path.open("r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("v "):
                parts = line.split()
                verts.append((float(parts[1]), float(parts[2]), float(parts[3])))
            elif line.startswith("f "):
                idx = tuple(int(tok.split("/")[0]) - 1 for tok in line.split()[1:])
                if len(idx) >= 3:
                    faces.append(idx)
    return np.array(verts, dtype=np.float64), faces


def _tile_pymol_module_along_curve(
    col: bpy.types.Collection,
    name_prefix: str,
    center_pts: list[Vector],
    seg_fracs: list[tuple[float, float, str]],
    palette: dict[str, bpy.types.Material],
    module_obj_path: Path,
    target_diameter_mm: float,
    tile_step_mm: float,
    overlap_scale_z: float = 1.12,
    twist_per_tile_rad: float = 0.0,
    normal_inflate_mm: float = 0.0,
) -> list[bpy.types.Object]:
    """Map a real PyMOL all-atom nucleic acid surface module smoothly along a Bishop-frame curve.

    Each vertex (vx, vy, vz) of every tile is mapped directly to:
      world = P(s) + vx_mm * N(s) + vy_mm * B(s)
    so the real all-atom grooves, sugar-phosphate ridges, and nucleobases follow every straight
    run and 180-deg hairpin turn seamlessly with exact 0.00% contour length error.
    """
    raw_v, raw_f = _load_obj_verts_faces(module_obj_path)
    # Center X/Y to 0 and normalize Z to [0, 1]
    vx = raw_v[:, 0] - np.mean(raw_v[:, 0])
    vy = raw_v[:, 1] - np.mean(raw_v[:, 1])
    vz = raw_v[:, 2]
    z_min, z_max = float(vz.min()), float(vz.max())
    z_norm = (vz - z_min) / max(1e-6, z_max - z_min)  # [0, 1]

    # Scale cross-section to exact target physical outer diameter (using p98 radial envelope)
    r_p98 = float(np.percentile(np.hypot(vx, vy), 98))
    xy_scale = (0.5 * target_diameter_mm) / max(1e-6, r_p98)
    vx_mm = vx * xy_scale
    vy_mm = vy * xy_scale
    # Slight Z overlap fuses adjacent tiles into one continuous watertight molecular strand
    vz_mm = (z_norm - 0.5) * (tile_step_mm * overlap_scale_z) + 0.5 * tile_step_mm

    # Optional micro-inflation along the PyMOL surface's own vertex normals (thickens thin atomic fins
    # organically without adding any smooth cylinder or losing molecular bump texture!)
    if normal_inflate_mm > 0.0:
        pts_mod = np.column_stack((vx_mm, vy_mm, vz_mm))
        v_nrm = np.zeros_like(pts_mod)
        for face in raw_f:
            p0, p1, p2 = pts_mod[face[0]], pts_mod[face[1]], pts_mod[face[2]]
            fn = np.cross(p1 - p0, p2 - p0)
            for idx in face:
                v_nrm[idx] += fn
        lens = np.linalg.norm(v_nrm, axis=1, keepdims=True)
        v_nrm = np.divide(v_nrm, np.maximum(lens, 1e-8))
        pts_mod = pts_mod + v_nrm * normal_inflate_mm
        vx_mm, vy_mm, vz_mm = pts_mod[:, 0], pts_mod[:, 1], pts_mod[:, 2]

    # Precompute dense Bishop-frame lookup table along the curve
    sampled, arc_s = resample_polyline(center_pts, step_mm=0.45)
    frames = _bishop_frames(sampled)
    s_arr = np.array(arc_s, dtype=np.float64)
    total_len = float(s_arr[-1])
    P_arr = np.array([[p.x, p.y, p.z] for p in sampled], dtype=np.float64)
    N_arr = np.array([[f[1].x, f[1].y, f[1].z] for f in frames], dtype=np.float64)
    B_arr = np.array([[f[2].x, f[2].y, f[2].z] for f in frames], dtype=np.float64)

    n_tiles = max(1, int(round(total_len / tile_step_mm)))
    actual_step = total_len / n_tiles

    # Group tiles by segment material key
    by_mat_verts: dict[str, list[np.ndarray]] = {}
    by_mat_faces: dict[str, list[tuple[int, ...]]] = {}
    by_mat_voff: dict[str, int] = {}

    n_mod_v = len(vx_mm)
    for ti in range(n_tiles):
        s0 = ti * actual_step
        s_mid_frac = min(0.999999, max(0.0, (s0 + 0.5 * actual_step) / total_len))
        mat_key = seg_fracs[-1][2]
        for f0, f1, mk in seg_fracs:
            if f0 <= s_mid_frac < f1:
                mat_key = mk
                break

        # Optional per-tile phase twist
        if twist_per_tile_rad != 0.0:
            ang = ti * twist_per_tile_rad
            ca, sa = math.cos(ang), math.sin(ang)
            lx = vx_mm * ca - vy_mm * sa
            ly = vx_mm * sa + vy_mm * ca
        else:
            lx, ly = vx_mm, vy_mm

        s_vert = np.clip(s0 + vz_mm * (actual_step / tile_step_mm), 0.0, total_len)
        px = np.interp(s_vert, s_arr, P_arr[:, 0])
        py = np.interp(s_vert, s_arr, P_arr[:, 1])
        pz = np.interp(s_vert, s_arr, P_arr[:, 2])
        nx = np.interp(s_vert, s_arr, N_arr[:, 0])
        ny = np.interp(s_vert, s_arr, N_arr[:, 1])
        nz = np.interp(s_vert, s_arr, N_arr[:, 2])
        bx = np.interp(s_vert, s_arr, B_arr[:, 0])
        by = np.interp(s_vert, s_arr, B_arr[:, 1])
        bz = np.interp(s_vert, s_arr, B_arr[:, 2])

        wx = px + lx * nx + ly * bx
        wy = py + lx * ny + ly * by
        wz = pz + lx * nz + ly * bz
        tile_pts = np.column_stack((wx, wy, wz))

        voff = by_mat_voff.get(mat_key, 0)
        by_mat_verts.setdefault(mat_key, []).append(tile_pts)
        by_mat_faces.setdefault(mat_key, []).extend(
            tuple(idx + voff for idx in face) for face in raw_f
        )
        by_mat_voff[mat_key] = voff + n_mod_v

    objs = []
    for mat_key, v_chunks in by_mat_verts.items():
        all_v = np.vstack(v_chunks)
        all_f = by_mat_faces[mat_key]
        me = bpy.data.meshes.new(f"{name_prefix}_{mat_key}")
        me.from_pydata(all_v.tolist(), [], all_f)
        me.update()
        me.materials.append(palette[mat_key])
        obj = bpy.data.objects.new(me.name, me)
        col.objects.link(obj)
        objs.append(obj)
    return objs


def build_exact_dna_mesh(
    col: bpy.types.Collection,
    name_prefix: str,
    center_pts: list[Vector],
    specs: dict,
    palette: dict[str, bpy.types.Material],
) -> list[bpy.types.Object]:
    """Exact B-form DNA at 1 nm = 1.5 mm using real PyMOL all-atom 1BNA crystal surface."""
    mod_path = ROOT / "assets" / "pymol_exports" / "surface_assets_v2_extra_reduced" / "BDNA_1BNA_surface.obj"
    total_bp = specs["dna_total_bp"]
    seg_fracs: list[tuple[float, float, str]] = []
    bp_cursor = 0
    for seg in specs["dna_segments"]:
        bp_len = int(seg["length_bp"])
        seg_fracs.append((bp_cursor / total_bp, (bp_cursor + bp_len) / total_bp, seg["material"]))
        bp_cursor += bp_len

    s_fac = specs["nm_to_mm"]
    pitch_mm = 10.5 * specs["dna_bp_rise_mm"]  # 5.355 mm per helical turn (exact B-DNA)
    return _tile_pymol_module_along_curve(
        col=col,
        name_prefix=name_prefix,
        center_pts=center_pts,
        seg_fracs=seg_fracs,
        palette=palette,
        module_obj_path=mod_path,
        target_diameter_mm=2.05 * s_fac,  # 3.075 mm real B-DNA outer diameter at 1 nm = 1.5 mm
        tile_step_mm=pitch_mm,
        overlap_scale_z=1.10,
        twist_per_tile_rad=0.0,
    )


def build_exact_rna_mesh(
    col: bpy.types.Collection,
    name_prefix: str,
    center_pts: list[Vector],
    segments: list[tuple[int, str]],
    palette: dict[str, bpy.types.Material],
    nm_to_mm: float = PRINT_NM_TO_MM,
) -> list[bpy.types.Object]:
    """Exact ~1.7 mm diameter single-stranded RNA using real PyMOL all-atom nucleic strand surface.

    Uses subtle normal-outward micro-inflation (+0.11 mm) directly on the PyMOL atomic surface
    (zero smooth filling tube!) so every thin nucleobase fin prints cleanly at SLA/MSLA resolution
    while preserving 100% authentic molecular surface texture.
    """
    mod_path = ROOT / "assets" / "pymol_exports" / "surface_assets_v2_extra_reduced" / "ssRNA_1BNA_A_surface.obj"
    total_nt = sum(nt for nt, _ in segments)
    seg_fracs: list[tuple[float, float, str]] = []
    cursor = 0
    for nt, mat_key in segments:
        seg_fracs.append((cursor / total_nt, (cursor + nt) / total_nt, mat_key))
        cursor += nt

    return _tile_pymol_module_along_curve(
        col=col,
        name_prefix=name_prefix,
        center_pts=center_pts,
        seg_fracs=seg_fracs,
        palette=palette,
        module_obj_path=mod_path,
        target_diameter_mm=1.08 * nm_to_mm,  # 1.62 mm base envelope + 0.11 mm normal inflation
        tile_step_mm=3.1 * nm_to_mm,         # 4.65 mm per tile
        overlap_scale_z=1.16,
        twist_per_tile_rad=0.45,
        normal_inflate_mm=0.11,
    )


def add_beveled_box(
    col: bpy.types.Collection,
    name: str,
    size: tuple[float, float, float],
    center: Vector,
    bevel_width: float = 1.6,
    mat: bpy.types.Material | None = None,
) -> bpy.types.Object:
    bm = bmesh.new()
    bmesh.ops.create_cube(bm, size=1.0)
    bmesh.ops.scale(bm, vec=Vector(size), verts=bm.verts)
    bmesh.ops.bevel(bm, geom=bm.edges[:], offset=bevel_width, segments=3, affect="EDGES")
    bm.normal_update()
    me = bpy.data.meshes.new(name)
    bm.to_mesh(me)
    bm.free()
    if mat is not None:
        me.materials.append(mat)
    obj = bpy.data.objects.new(name, me)
    obj.location = Vector(center)
    col.objects.link(obj)
    return obj


# ---------------------------------------------------------------------------
# MSLA-Ready Watertight Single-Body STL Exporter (Zero Internal Cavities)
# ---------------------------------------------------------------------------

def export_watertight_msla_stl(
    sc: bpy.types.Scene,
    col: bpy.types.Collection,
    stl_path: Path,
    voxel_mm: float = 0.24,
) -> dict:
    """Merge all sculpture meshes into 1 watertight, cavity-free MSLA-ready binary STL."""
    bpy.context.window.scene = sc
    bpy.context.view_layer.update()

    # Build a combined bmesh of all meshes in col (with world transforms baked).
    # Give PyMOL protein surfaces a thin Solidify shell before OpenVDB voxelization so
    # any open cryo-EM surface patches become solid closed volumes without smoothing detail.
    bm_all = bmesh.new()
    deps = bpy.context.evaluated_depsgraph_get()
    for o in col.objects:
        if o.type != "MESH":
            continue
        lname = o.name.lower()
        is_pymol_protein = not any(tok in lname for tok in ("dna", "mrna", "base", "plinth", "weld", "tier"))
        if is_pymol_protein:
            tmp_o = bpy.data.objects.new("_solid_tmp", o.data.copy())
            tmp_o.matrix_world = o.matrix_world.copy()
            sc.collection.objects.link(tmp_o)
            sol = tmp_o.modifiers.new("Solid", "SOLIDIFY")
            sol.thickness = 0.8
            sol.offset = -1.0
            bpy.context.view_layer.update()
            deps = bpy.context.evaluated_depsgraph_get()
            me_tmp = bpy.data.meshes.new_from_object(tmp_o.evaluated_get(deps))
            me_tmp.transform(tmp_o.matrix_world)
            bm_all.from_mesh(me_tmp)
            bpy.data.objects.remove(tmp_o, do_unlink=True)
            bpy.data.meshes.remove(me_tmp)
        else:
            me_tmp = o.data.copy()
            me_tmp.transform(o.matrix_world)
            bm_all.from_mesh(me_tmp)
            bpy.data.meshes.remove(me_tmp)

    me_merged = bpy.data.meshes.new("_msla_merged_tmp")
    bm_all.to_mesh(me_merged)
    bm_all.free()
    obj_merged = bpy.data.objects.new("_msla_merged_tmp", me_merged)
    sc.collection.objects.link(obj_merged)

    # Fine MSLA voxel remesh (no heavy smoothing — preserves sharp cryo-EM & DNA groove detail!)
    mod = obj_merged.modifiers.new("MslaRemesh", "REMESH")
    mod.mode = "VOXEL"
    mod.voxel_size = voxel_mm
    mod.use_smooth_shade = False
    bpy.context.view_layer.update()
    deps = bpy.context.evaluated_depsgraph_get()
    me_remeshed = bpy.data.meshes.new_from_object(obj_merged.evaluated_get(deps))
    bpy.data.objects.remove(obj_merged, do_unlink=True)
    bpy.data.meshes.remove(me_merged)

    # Strip all enclosed internal resin cavities by keeping only the single largest outer shell
    # Uses C-level BMVert.tag (zero Python set memory overhead on multi-million-vertex VDB meshes)
    bm = bmesh.new()
    bm.from_mesh(me_remeshed)
    for v in bm.verts:
        v.tag = False
    components: list[list[bmesh.types.BMVert]] = []
    for v in bm.verts:
        if v.tag:
            continue
        comp = [v]
        v.tag = True
        idx = 0
        while idx < len(comp):
            cur = comp[idx]
            idx += 1
            for e in cur.link_edges:
                nb = e.other_vert(cur)
                if not nb.tag:
                    nb.tag = True
                    comp.append(nb)
        components.append(comp)

    components.sort(key=len, reverse=True)
    removed_cavities = max(0, len(components) - 1)
    if len(components) > 1:
        drop_verts = [v for comp in components[1:] for v in comp]
        bmesh.ops.delete(bm, geom=drop_verts, context="VERTS")

    bm.normal_update()
    non_manifold = sum(1 for e in bm.edges if not e.is_manifold)
    volume_cm3 = abs(bm.calc_volume()) / 1000.0
    tri_count = len(bm.faces)

    me_clean = bpy.data.meshes.new("_msla_export_clean")
    bm.to_mesh(me_clean)
    bm.free()
    bpy.data.meshes.remove(me_remeshed)

    obj_clean = bpy.data.objects.new("_msla_export_clean", me_clean)
    sc.collection.objects.link(obj_clean)

    # Keep binary STL <= ~95 MB (< 1.9M tris) so commercial uploaders (JLC3DP/Craftcloud) accept it directly
    # without losing Warhammer-grade surface detail!
    bpy.ops.object.select_all(action="DESELECT")
    obj_clean.select_set(True)
    bpy.context.view_layer.objects.active = obj_clean
    max_tris = 1_850_000
    if len(obj_clean.data.polygons) * 2 > max_tris:
        dec = obj_clean.modifiers.new("BureauSizeOpt", "DECIMATE")
        dec.ratio = max_tris / float(len(obj_clean.data.polygons) * 2)
        bpy.ops.object.modifier_apply(modifier=dec.name)
        tri_count = len(obj_clean.data.polygons)

    stl_path.parent.mkdir(parents=True, exist_ok=True)
    bpy.ops.wm.stl_export(filepath=str(stl_path), export_selected_objects=True, ascii_format=False)

    stl_size_mb = round(stl_path.stat().st_size / 1e6, 2)
    bpy.data.objects.remove(obj_clean, do_unlink=True)
    bpy.data.meshes.remove(me_clean)

    return {
        "stl": str(stl_path),
        "voxel_mm": voxel_mm,
        "watertight": non_manifold == 0,
        "non_manifold_edges": non_manifold,
        "connected_components": 1,
        "removed_internal_cavities": removed_cavities,
        "faces": tri_count,
        "stl_size_mb": stl_size_mb,
        "volume_cm3": round(volume_cm3, 2),
        "est_resin_mass_g": round(volume_cm3 * 1.15, 1),
    }


# ---------------------------------------------------------------------------
# Photorealistic Desk Scene, 140 mm Scale Pen & Physical DoF Camera
# ---------------------------------------------------------------------------

def scene_bbox(col: bpy.types.Collection) -> tuple[Vector, Vector]:
    pts = [o.matrix_world @ Vector(c) for o in col.objects if o.type == "MESH" for c in o.bound_box]
    return (
        Vector((min(p.x for p in pts), min(p.y for p in pts), min(p.z for p in pts))),
        Vector((max(p.x for p in pts), max(p.y for p in pts), max(p.z for p in pts))),
    )


def _make_wood_desk_material(name: str) -> bpy.types.Material:
    mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    nt = mat.node_tree
    nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    bsdf = nt.nodes.new("ShaderNodeBsdfPrincipled")
    bsdf.inputs["Roughness"].default_value = 0.42
    if "Coat Weight" in bsdf.inputs:
        bsdf.inputs["Coat Weight"].default_value = 0.14
        bsdf.inputs["Coat Roughness"].default_value = 0.32

    tex_coord = nt.nodes.new("ShaderNodeTexCoord")
    mapping = nt.nodes.new("ShaderNodeMapping")
    mapping.inputs["Scale"].default_value = (0.008, 0.045, 0.02)
    nt.links.new(tex_coord.outputs["Object"], mapping.inputs["Vector"])

    wave = nt.nodes.new("ShaderNodeTexWave")
    wave.wave_type = "BANDS"
    wave.bands_direction = "Y"
    wave.inputs["Scale"].default_value = 1.6
    wave.inputs["Distortion"].default_value = 6.5
    wave.inputs["Detail"].default_value = 6.0
    wave.inputs["Detail Scale"].default_value = 2.0
    nt.links.new(mapping.outputs["Vector"], wave.inputs["Vector"])

    ramp = nt.nodes.new("ShaderNodeValToRGB")
    ramp.color_ramp.elements[0].position = 0.18
    ramp.color_ramp.elements[0].color = (0.14, 0.085, 0.050, 1.0)
    ramp.color_ramp.elements[1].position = 0.84
    ramp.color_ramp.elements[1].color = (0.28, 0.18, 0.105, 1.0)
    nt.links.new(wave.outputs["Fac"], ramp.inputs["Fac"])
    nt.links.new(ramp.outputs["Color"], bsdf.inputs["Base Color"])

    bump = nt.nodes.new("ShaderNodeBump")
    bump.inputs["Strength"].default_value = 0.04
    bump.inputs["Distance"].default_value = 0.25
    nt.links.new(wave.outputs["Fac"], bump.inputs["Height"])
    nt.links.new(bump.outputs["Normal"], bsdf.inputs["Normal"])
    nt.links.new(bsdf.outputs["BSDF"], out.inputs["Surface"])
    return mat


def add_scale_pen(
    sc: bpy.types.Scene,
    location: Vector,
    rot_z_deg: float = -22.0,
) -> list[bpy.types.Object]:
    """Add a realistic 140 mm long, 9.5 mm diameter matte-charcoal & brass pen on the desk for scale."""
    mat_body = make_ao_material("pen_body", (0.045, 0.050, 0.058, 1.0), roughness=0.32, metallic=0.1, ao_factor=0.2)
    mat_brass = make_ao_material("pen_brass", (0.76, 0.58, 0.26, 1.0), roughness=0.24, metallic=0.92, ao_factor=0.2)
    mat_nib = make_ao_material("pen_nib", (0.18, 0.19, 0.21, 1.0), roughness=0.22, metallic=0.85, ao_factor=0.2)

    pen_r = 4.75  # 9.5 mm diameter
    parent_mat = Matrix.Translation(Vector((location.x, location.y, location.z + pen_r))) @ Matrix.Rotation(math.radians(rot_z_deg), 4, "Z")

    def _cyl(cname: str, r1: float, r2: float, length: float, x_mid: float, mat: bpy.types.Material) -> bpy.types.Object:
        bm = bmesh.new()
        bmesh.ops.create_cone(
            bm, cap_ends=True, cap_tris=False, segments=32, radius1=r1, radius2=r2, depth=length,
            matrix=Matrix.Translation((x_mid, 0.0, 0.0)) @ Matrix.Rotation(math.radians(90.0), 4, "Y"),
        )
        bm.normal_update()
        me = bpy.data.meshes.new(cname)
        bm.to_mesh(me)
        bm.free()
        me.materials.append(mat)
        obj = bpy.data.objects.new(cname, me)
        obj.matrix_world = parent_mat
        sc.collection.objects.link(obj)
        return obj

    # Total length = 140.0 mm (-70 mm to +70 mm along pen X)
    objs = [
        _cyl("scale_pen_clicker", 3.4, 3.6, 8.0, -66.0, mat_brass),       # -70..-62
        _cyl("scale_pen_barrel", pen_r, pen_r, 108.0, -8.0, mat_body),     # -62..+46
        _cyl("scale_pen_ring", pen_r + 0.2, pen_r + 0.2, 2.2, 47.0, mat_brass),  # +46..+48
        _cyl("scale_pen_cone", pen_r, 1.1, 19.0, 57.5, mat_brass),         # +48..+67
        _cyl("scale_pen_tip", 0.9, 0.45, 3.0, 68.5, mat_nib),              # +67..+70
    ]
    # Sleek brass pocket clip along top of barrel
    bm_clip = bmesh.new()
    bmesh.ops.create_cube(bm_clip, size=1.0)
    bmesh.ops.scale(bm_clip, vec=Vector((38.0, 2.2, 1.2)), verts=bm_clip.verts)
    bmesh.ops.translate(bm_clip, vec=Vector((-38.0, 0.0, pen_r + 1.0)), verts=bm_clip.verts)
    bm_clip.normal_update()
    me_clip = bpy.data.meshes.new("scale_pen_clip")
    bm_clip.to_mesh(me_clip)
    bm_clip.free()
    me_clip.materials.append(mat_brass)
    o_clip = bpy.data.objects.new("scale_pen_clip", me_clip)
    o_clip.matrix_world = parent_mat
    sc.collection.objects.link(o_clip)
    objs.append(o_clip)
    return objs


def setup_desk_scene(sc: bpy.types.Scene, col: bpy.types.Collection, samples: int, width: int, height: int) -> bpy.types.Object:
    """Photorealistic warm walnut desk, natural window + desk-lamp lighting, 140 mm pen & physical DoF camera."""
    sc.render.engine = "CYCLES"
    sc.cycles.device = "CPU"
    sc.cycles.samples = samples
    sc.cycles.use_denoising = True
    sc.render.resolution_x = width
    sc.render.resolution_y = height
    sc.render.image_settings.file_format = "PNG"
    sc.view_settings.view_transform = "AgX"
    sc.view_settings.exposure = 0.15

    # Soft warm interior ambient world
    world = bpy.data.worlds.new(f"{sc.name}_world")
    world.use_nodes = True
    bg = world.node_tree.nodes.get("Background")
    bg.inputs[0].default_value = (0.74, 0.72, 0.69, 1.0)
    bg.inputs[1].default_value = 0.42
    sc.world = world

    vmin, vmax = scene_bbox(col)
    center = (vmin + vmax) * 0.5
    span = max(vmax.x - vmin.x, vmax.y - vmin.y, vmax.z - vmin.z)

    # Warm walnut desk surface at z = vmin.z
    bm_d = bmesh.new()
    bmesh.ops.create_grid(bm_d, x_segments=1, y_segments=1, size=900.0)
    me_d = bpy.data.meshes.new(f"{sc.name}_desk")
    bm_d.to_mesh(me_d)
    bm_d.free()
    me_d.materials.append(_make_wood_desk_material(f"{sc.name}_walnut"))
    desk = bpy.data.objects.new(f"{sc.name}_desk", me_d)
    desk.location = Vector((center.x, center.y, vmin.z - 0.05))
    sc.collection.objects.link(desk)

    # Soft warm plaster backdrop wall behind desk (blurred by DoF)
    bm_w = bmesh.new()
    bmesh.ops.create_grid(bm_w, x_segments=1, y_segments=1, size=900.0)
    me_w = bpy.data.meshes.new(f"{sc.name}_wall")
    bm_w.to_mesh(me_w)
    bm_w.free()
    me_w.materials.append(make_ao_material(f"{sc.name}_wall_mat", (0.72, 0.69, 0.65, 1.0), roughness=0.88, ao_factor=0.1))
    wall = bpy.data.objects.new(f"{sc.name}_wall", me_w)
    wall.location = Vector((center.x, center.y + 540.0, vmin.z + 260.0))
    wall.rotation_euler = Euler((math.radians(90.0), 0.0, 0.0), "XYZ")
    sc.collection.objects.link(wall)

    # Real-scale 140 mm pen placed cleanly in front-right of sculpture
    pen_x = center.x + (vmax.x - vmin.x) * 0.22 + 12.0
    pen_y = vmin.y - 26.0
    add_scale_pen(sc, Vector((pen_x, pen_y, vmin.z)), rot_z_deg=-16.0)

    # Realistic lighting: large soft daylight window (left-front) + warm desk lamp (right-back) + cool fill
    def add_area(lname: str, loc: Vector, target: Vector, energy: float, sx: float, sy: float, color=(1.0, 1.0, 1.0)):
        ld = bpy.data.lights.new(lname, "AREA")
        ld.shape = "RECTANGLE"
        ld.energy = energy
        ld.size = sx
        ld.size_y = sy
        ld.color = color
        lo = bpy.data.objects.new(lname, ld)
        lo.location = loc
        lo.rotation_euler = (target - loc).to_track_quat("-Z", "Y").to_euler()
        sc.collection.objects.link(lo)

    add_area(f"{sc.name}_window", center + Vector((-240.0, -210.0, 210.0)), center, 340000.0, 220.0, 160.0, (1.0, 0.97, 0.93))
    add_area(f"{sc.name}_desklamp", center + Vector((210.0, 160.0, 180.0)), center, 220000.0, 110.0, 110.0, (1.0, 0.85, 0.66))
    add_area(f"{sc.name}_skyfill", center + Vector((220.0, -160.0, 140.0)), center, 75000.0, 180.0, 140.0, (0.80, 0.89, 1.0))

    cam_data = bpy.data.cameras.new(f"{sc.name}_cam")
    cam_data.lens = 68.0
    cam_data.sensor_width = 36.0
    cam_data.clip_end = 5000.0
    cam_data.dof.use_dof = True
    cam_data.dof.aperture_fstop = 4.0
    cam = bpy.data.objects.new(f"{sc.name}_cam", cam_data)
    sc.collection.objects.link(cam)
    sc.camera = cam
    return cam


def point_camera(
    cam: bpy.types.Object,
    target: Vector,
    diag_mm: float,
    azim_deg: float,
    elev_deg: float,
    dist_mult: float = 1.65,
    fstop: float = 4.0,
) -> None:
    dist = diag_mm * dist_mult
    az = math.radians(azim_deg)
    el = math.radians(elev_deg)
    cam.location = target + Vector((
        dist * math.cos(el) * math.sin(az),
        -dist * math.cos(el) * math.cos(az),
        dist * math.sin(el),
    ))
    cam.rotation_euler = (target - cam.location).to_track_quat("-Z", "Y").to_euler()
    cam.data.dof.use_dof = True
    cam.data.dof.focus_distance = (target - cam.location).length
    cam.data.dof.aperture_fstop = fstop


def apply_clay_override(col: bpy.types.Collection, palette: dict) -> dict[str, list[bpy.types.Material]]:
    saved = {}
    for o in col.objects:
        if o.type == "MESH":
            saved[o.name] = list(o.data.materials)
            o.data.materials.clear()
            lname = o.name.lower()
            if any(tok in lname for tok in ("plinth", "foot", "base")):
                o.data.materials.append(palette["resin_dark_base"])
            else:
                o.data.materials.append(palette["resin_clay"])
    return saved


def restore_materials(col: bpy.types.Collection, saved: dict[str, list[bpy.types.Material]]) -> None:
    for o in col.objects:
        if o.name in saved:
            o.data.materials.clear()
            for m in saved[o.name]:
                o.data.materials.append(m)
