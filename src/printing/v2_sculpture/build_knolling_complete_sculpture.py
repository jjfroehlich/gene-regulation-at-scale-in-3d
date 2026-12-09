#!/usr/bin/env python3
"""Build Main v2 3D-Print Model (Idea f): Complete Central Dogma Square Museum Knolling Plaque.

Exact 1 nm = 1.5 mm (1 A = 0.15 mm) MSLA-ready specimen plaque (196 x 196 x 5.0 mm) with:
  - 100% IDENTICAL PyMOL all-atom solvent-excluded surfaces (solvent_radius=1.4 A) across ALL 18 complexes:
      * 15 canonical PDB complexes + tRNA from outputs/canonical/gene_expression_surface_style.blend
      * 3 additional human complexes exported via PyMOL:
          - 5YZG (Human Catalytic Spliceosome, protein + snRNA/intron nucleic)
          - 1H2V (Human 5' Cap-Binding Complex)
          - 7LUM (Human TRiC/CCT Actin Chaperonin)
  - Left Column (Bottom -> Top = Complete Central Dogma Chain):
      1. ACTB DNA (3,954 bp = 2,016.54 mm, 3.0 mm B-form helix)
      2. ACTB unspliced pre-mRNA (3,454 nt = 1,554.30 mm, 1.5 mm ssRNA)
      3. ACTB mature spliced mRNA (1,852 nt encoded + 80 nt steady-state poly(A) tail = 1,932 nt = 869.40 mm)
      4. Vivid Crimson-Coral beta-Actin (1J6Z, 375 aa) + embossed 20 nm (30.0 mm) physical scale bar
  - Right Column: Complete eukaryotic machinery paired directly beside each stage.
  - Weight-saving open waffle-recessed back (zero suction cup, ~40% less resin) + watertight MSLA STL.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import bmesh
import bpy
from mathutils import Euler, Matrix, Vector

sys.path.insert(0, str(Path(__file__).resolve().parent))
import scale_sculpture_core as core  # noqa: E402

DEFAULT_OUT = core.ROOT / "outputs" / "print" / "v2_sculpture" / "knolling_complete"
EXTRA_PYMOL_DIR = core.ROOT / "assets" / "pymol_exports" / "surface_assets_v2_extra_reduced"
POLYA_TAIL_NT = 80  # Average steady-state human ACTB cytoplasmic poly(A) tail (TAIL-seq/PAL-seq ~70-80 nt)


def parse_args() -> argparse.Namespace:
    argv = sys.argv[sys.argv.index("--") + 1 :] if "--" in sys.argv else []
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--samples", type=int, default=32)
    parser.add_argument("--width", type=int, default=960)
    parser.add_argument("--height", type=int, default=760)
    parser.add_argument("--voxel-mm", type=float, default=0.22, help="Fine MSLA STL voxel resolution (mm).")
    parser.add_argument("--skip-render", action="store_true")
    parser.add_argument("--skip-stl", action="store_true")
    return parser.parse_args(argv)


def place_extra_pymol_complex(
    col: bpy.types.Collection,
    pdb_id: str,
    location: Vector,
    rot_deg: tuple[float, float, float],
    protein_mat: bpy.types.Material,
    nucleic_mat: bpy.types.Material | None = None,
    custom_parts: list[tuple[str, Path, bpy.types.Material]] | None = None,
    angstrom_to_mm: float = 0.15,  # Exact 1 nm = 1.5 mm
) -> tuple[list[bpy.types.Object], list[float]]:
    """Import reduced PyMOL all-atom OBJ surfaces for pdb_id at exact 1 A = 0.15 mm."""
    if custom_parts is not None:
        comp_paths = [(comp, p, mat) for comp, p, mat in custom_parts if p.exists()]
    else:
        pdb_dir = EXTRA_PYMOL_DIR / pdb_id
        comp_paths = []
        for comp, mat in [("protein", protein_mat), ("nucleic", nucleic_mat or protein_mat)]:
            p = pdb_dir / f"{pdb_id}_surface_{comp}.obj"
            if p.exists():
                comp_paths.append((comp, p, mat))
    if not comp_paths:
        raise FileNotFoundError(f"No reduced PyMOL OBJ files found for {pdb_id}")

    imported: list[tuple[bpy.types.Object, bpy.types.Material]] = []
    for comp, p, mat in comp_paths:
        before = set(bpy.data.objects)
        bpy.ops.wm.obj_import(filepath=str(p))
        new_objs = [o for o in bpy.data.objects if o not in before and o.type == "MESH"]
        for o in new_objs:
            # Unlink from scene root and move to our sculpture collection
            for c in list(o.users_collection):
                c.objects.unlink(o)
            col.objects.link(o)
            o.name = f"KF_{pdb_id}_{comp}"
            imported.append((o, mat))

    # Compute combined Ångström bounding box & center so protein + nucleic stay natively docked!
    bpy.context.view_layer.update()
    all_pts = [o.matrix_world @ Vector(c) for o, _ in imported for c in o.bound_box]
    vmin = Vector((min(p.x for p in all_pts), min(p.y for p in all_pts), min(p.z for p in all_pts)))
    vmax = Vector((max(p.x for p in all_pts), max(p.y for p in all_pts), max(p.z for p in all_pts)))
    center = (vmin + vmax) * 0.5
    dims_mm = [round((vmax.x - vmin.x) * angstrom_to_mm, 1), round((vmax.y - vmin.y) * angstrom_to_mm, 1), round((vmax.z - vmin.z) * angstrom_to_mm, 1)]

    eul = Euler(tuple(math.radians(a) for a in rot_deg), "XYZ")
    created = []
    for o, mat in imported:
        bm = bmesh.new()
        bm.from_mesh(o.data)
        mat_bake = Matrix.Scale(angstrom_to_mm, 4) @ Matrix.Translation(-center) @ o.matrix_world
        bmesh.ops.transform(bm, matrix=mat_bake, verts=bm.verts)
        bm.normal_update()
        bm.to_mesh(o.data)
        bm.free()
        o.matrix_world = Matrix.Identity(4)
        o.location = Vector(location)
        o.rotation_euler = eul
        o.data.materials.clear()
        o.data.materials.append(mat)
        created.append(o)
    return created, dims_mm


def build_waffle_recessed_board(
    col: bpy.types.Collection,
    sc: bpy.types.Scene,
    size_xy: float,
    height_z: float,
    mat: bpy.types.Material,
) -> bpy.types.Object:
    """Create a 196x196x5 mm dark slate board with open recessed waffle pockets on the underside (~40% resin savings)."""
    board = core.add_beveled_box(col, "KF_specimen_board", (size_xy, size_xy, height_z), Vector((0.0, 0.0, height_z * 0.5)), bevel_width=1.4, mat=mat)
    # Carve a 4x4 grid of 2.6 mm deep open pockets on the bottom (leaving 2.4 mm solid top plate, 9 mm rim, 4.5 mm stiffening ribs)
    n_grid = 4
    rim = 9.0
    rib = 4.5
    inner = size_xy - 2.0 * rim
    cell = (inner - (n_grid - 1) * rib) / n_grid
    pocket_depth = 2.6

    bm_cut = bmesh.new()
    for gx in range(n_grid):
        for gy in range(n_grid):
            cx = -size_xy * 0.5 + rim + cell * 0.5 + gx * (cell + rib)
            cy = -size_xy * 0.5 + rim + cell * 0.5 + gy * (cell + rib)
            m = Matrix.Translation((cx, cy, pocket_depth * 0.5 - 0.4)) @ Matrix.Diagonal((cell, cell, pocket_depth + 0.8, 1.0))
            bmesh.ops.create_cube(bm_cut, size=1.0, matrix=m)
    me_cut = bpy.data.meshes.new("_waffle_cut")
    bm_cut.to_mesh(me_cut)
    bm_cut.free()
    cut_obj = bpy.data.objects.new("_waffle_cut", me_cut)
    sc.collection.objects.link(cut_obj)

    mod = board.modifiers.new("WaffleRecess", "BOOLEAN")
    mod.operation = "DIFFERENCE"
    mod.solver = "EXACT"
    mod.object = cut_obj
    bpy.context.view_layer.update()
    deps = bpy.context.evaluated_depsgraph_get()
    me_new = bpy.data.meshes.new_from_object(board.evaluated_get(deps))
    board.modifiers.clear()
    board.data = me_new
    board.data.materials.clear()
    board.data.materials.append(mat)
    bpy.data.objects.remove(cut_obj, do_unlink=True)
    bpy.data.meshes.remove(me_cut)
    return board


def _knolling_rectilinear_coil(
    n_rows: int,
    width_x: float,
    y_bottom: float,
    row_pitch: float,
    z_surface: float,
    x_center: float = 0.0,
) -> list[Vector]:
    """Serpentine knolling coil in 5' -> 3' reading direction: starts at TOP-LEFT, ends at BOTTOM."""
    turn_r = row_pitch * 0.5
    hx = max(6.0, width_x * 0.5 - turn_r)
    y_top = y_bottom + (n_rows - 1) * row_pitch
    pts: list[Vector] = []
    for r in range(n_rows):
        yc = y_top - r * row_pitch
        left_to_right = (r % 2 == 0)
        xs = x_center - hx if left_to_right else x_center + hx
        xe = x_center + hx if left_to_right else x_center - hx
        for k in range(22):
            u = k / 22.0
            pts.append(Vector((xs + (xe - xs) * u, yc, z_surface)))
        if r < n_rows - 1:
            y_mid = yc - row_pitch * 0.5
            for k in range(10):
                ang = (k / 10.0) * math.pi
                tx = xe + (turn_r * math.sin(ang) if left_to_right else -turn_r * math.sin(ang))
                ty = y_mid + turn_r * math.cos(ang)
                pts.append(Vector((tx, ty, z_surface)))
    return pts


def main() -> None:
    args = parse_args()
    out_dir = args.output_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    specs = core.load_manifest_specs(nm_to_mm=core.PRINT_NM_TO_MM)  # 1 nm = 1.5 mm
    templates = core.extract_canonical_assets(scale=core.CANONICAL_TO_PRINT_SCALE)
    palette = core.create_canonical_sculpture_palette()

    sc = bpy.data.scenes.new("v2_knolling_complete_plaque")
    col = bpy.data.collections.new("KnollingCompletePlaque")
    sc.collection.children.link(col)
    bpy.context.window.scene = sc

    # Perfectly square (196 x 196 x 5.0 mm) gallery specimen plaque with open waffle-recessed back
    # Clean uninterrupted matte obsidian slate — natural whitespace defines the two columns and DNA/RNA zones!
    S = 196.0
    board_z = 5.0
    build_waffle_recessed_board(col, sc, S, board_z, palette["plinth_slate"])

    # Dedicated subtle materials for the architectural scale bar and distinct protein/subunit families
    mat_scalebar = core.make_ao_material("sc_scalebar", (0.18, 0.20, 0.23, 1.0), roughness=0.50, ao_factor=0.30)
    mat_nucleosome = core.make_ao_material("sc_protein_nucleosome", (0.48, 0.62, 0.50, 1.0), roughness=0.40)
    mat_spliceosome = core.make_ao_material("sc_protein_spliceosome", (0.62, 0.46, 0.66, 1.0), roughness=0.40)
    mat_tric = core.make_ao_material("sc_protein_tric", (0.36, 0.62, 0.68, 1.0), roughness=0.40)
    mat_tric_b = core.make_ao_material("sc_protein_tric_b", (0.24, 0.46, 0.60, 1.0), roughness=0.40)

    # Subtle, low-profile embossed 20 nm (= 30.0 mm) scale bar tucked cleanly at bottom right
    sb_x, sb_y = 74.0, -92.5
    core.add_beveled_box(col, "KF_scalebar_20nm", (30.0, 1.0, 0.75), Vector((sb_x, sb_y, board_z + 0.28)), bevel_width=0.18, mat=mat_scalebar)
    core.add_beveled_box(col, "KF_scalebar_tick_l", (0.9, 2.8, 0.75), Vector((sb_x - 15.0, sb_y, board_z + 0.28)), bevel_width=0.15, mat=mat_scalebar)
    core.add_beveled_box(col, "KF_scalebar_tick_r", (0.9, 2.8, 0.75), Vector((sb_x + 15.0, sb_y, board_z + 0.28)), bevel_width=0.15, mat=mat_scalebar)

    left_xc = -48.0  # All three nucleic acid blocks align to ~82 mm width (x in [-89..-7]), leaving a crisp ~14 mm vertical gutter!

    # 1. Bottom-Left: Exact 2,016.54 mm B-form DNA (3,954 bp) — 24 rows x ~82 mm width (even 10.5 mm vertical rhythm)
    dna_pts, dna_len_mm, _ = core.calibrate_curve_length(
        lambda w: _knolling_rectilinear_coil(n_rows=24, width_x=w, y_bottom=-88.0, row_pitch=3.20, z_surface=board_z + 1.00, x_center=left_xc),
        target_mm=specs["dna_target_mm"],
        lo=64.0,
        hi=102.0,
    )
    core.build_exact_dna_mesh(col, "KF_DNA_3954bp", dna_pts, specs, palette)

    # 2. Mid-Left: Exact 1,554.30 mm Unspliced pre-mRNA (3,454 nt) — even 10.5 mm gap above DNA
    pre_pts, pre_len_mm, _ = core.calibrate_curve_length(
        lambda w: _knolling_rectilinear_coil(n_rows=18, width_x=w, y_bottom=-2.5, row_pitch=2.00, z_surface=board_z + 0.36, x_center=left_xc),
        target_mm=specs["pre_mrna_target_mm"],
        lo=64.0,
        hi=102.0,
    )
    pre_segments = [
        (int(s["length_bp"]), "pre_mrna_exon" if s["kind"] == "exon" else "pre_mrna_intron")
        for s in specs["pre_mrna_segments"]
    ]
    core.build_exact_rna_mesh(col, "KF_pre_mRNA_3454nt", pre_pts, pre_segments, palette)

    # 3. Upper-Left: Mature Spliced mRNA (1,932 nt incl. 80 nt poly(A)) — even 10.5 mm gap above pre-mRNA
    mat_target_with_polya = specs["mrna_target_mm"]
    mat_pts, mat_len_mm, _ = core.calibrate_curve_length(
        lambda w: _knolling_rectilinear_coil(n_rows=10, width_x=w, y_bottom=43.0, row_pitch=2.02, z_surface=board_z + 0.36, x_center=left_xc),
        target_mm=mat_target_with_polya,
        lo=64.0,
        hi=102.0,
    )
    mrna_segments = [
        (84, "mrna_5utr"),
        (1125, "mrna_cds"),
        (643, "mrna_3utr"),
        (POLYA_TAIL_NT, "mrna_polya"),
    ]
    core.build_exact_rna_mesh(col, "KF_mature_mRNA_1932nt_polya", mat_pts, mrna_segments, palette)

    # 4. Top-Left (Actin stands cleanly alone as the hero above mature mRNA!)
    core.place_asset(col, templates, "actin", Vector((left_xc, 79.5, board_z + 4.4)), (15, -15, 25), override_mat=palette["actin_coral"], name_prefix="KF_")

    # ---- Right Column (R2-A Diagonal Counterbalance S-Curve): ALL 21 PyMOL All-Atom Complexes Evenly Spaced ----
    dna_proteins = [
        ("tf1", 15.5, -80.5, 3.2, (10, 0, 15), palette["protein_context"], palette["dna_promoter_blue"]),
        ("tf3", 32.5, -78.0, 3.2, (8, 10, 30), palette["protein_context"], palette["dna_promoter_blue"]),
        ("tf4", 49.5, -81.0, 3.2, (12, -8, -20), palette["protein_context"], palette["dna_promoter_blue"]),
        ("p53", 19.5, -54.0, 4.8, (8, -10, 20), palette["protein_rbp"], palette["dna_promoter_blue"]),
        ("cas9", 48.0, -52.5, 5.4, (-8, 10, -20), mat_nucleosome, palette["mrna_cds"]),
        ("nucleosome", 77.6, -53.7, 5.2, (10, 8, 25), mat_nucleosome, palette["dna_exon_orange"]),
        ("pol2", 74.5, -23.5, 7.5, (8, -10, 110), palette["protein_pol2"], palette["dna_exon_orange"]),
    ]
    for key, x, y, z_off, rot, mat, nuc_mat in dna_proteins:
        core.place_asset(col, templates, key, Vector((x, y, board_z + z_off)), rot, override_mat=mat, nucleic_mat=nuc_mat, name_prefix="KF_")

    # Human BAF (SWI/SNF) Chromatin Remodeler bound to Nucleosome (6LTJ, 3 components: BAF + Histones + DNA!)
    _, baf_dims = place_extra_pymol_complex(
        col, "6LTJ", Vector((29.2, -23.6, board_z + 8.2)), (12, -8, 15),
        protein_mat=palette["protein_ago"],
        custom_parts=[
            ("baf", EXTRA_PYMOL_DIR / "6LTJ_surface_baf.obj", palette["protein_ago"]),
            ("histone", EXTRA_PYMOL_DIR / "6LTJ_surface_histone.obj", mat_nucleosome),
            ("nucleic", EXTRA_PYMOL_DIR / "6LTJ_surface_nucleic.obj", palette["dna_exon_orange"]),
        ],
    )

    _, ctcf_dims = place_extra_pymol_complex(
        col, "5YEL", Vector((83.5, -81.0, board_z + 4.2)), (12, -8, 20),
        protein_mat=palette["protein_rbp"],
        custom_parts=[
            ("protein", EXTRA_PYMOL_DIR / "5YEL_surface_protein.obj", palette["protein_rbp"]),
            ("nucleic", EXTRA_PYMOL_DIR / "5YEL_surface_nucleic.obj", palette["dna_promoter_blue"]),
        ],
    )
    _, tbp_dims = place_extra_pymol_complex(
        col, "1VOL", Vector((66.5, -77.0, board_z + 4.5)), (10, 12, -15),
        protein_mat=palette["protein_pol2"],
        custom_parts=[
            ("tfiib", EXTRA_PYMOL_DIR / "1VOL_surface_tfiib.obj", palette["protein_pol2"]),
            ("tbp", EXTRA_PYMOL_DIR / "1VOL_surface_tbp.obj", palette["protein_context"]),
            ("nucleic", EXTRA_PYMOL_DIR / "1VOL_surface_nucleic.obj", palette["dna_exon_orange"]),
        ],
    )

    # Continuous RNA Processing & Regulation (Spliceosome flipped right; airy 6-RBP pocket beside pre-mRNA & mRNA)
    _, splice_dims = place_extra_pymol_complex(
        col, "5YZG", Vector((70.5, 16.2, board_z + 11.5)), (10, -8, 108),
        protein_mat=mat_spliceosome, nucleic_mat=palette["pre_mrna_exon"],
    )
    _, cbc_dims = place_extra_pymol_complex(
        col, "1H2V", Vector((34.5, 1.0, board_z + 4.5)), (10, 15, -20),
        protein_mat=palette["protein_context"],
        custom_parts=[
            ("cbp80", EXTRA_PYMOL_DIR / "1H2V_surface_cbp80.obj", palette["protein_context"]),
            ("cbp20", EXTRA_PYMOL_DIR / "1H2V_surface_cbp20.obj", palette["protein_rbp"]),
        ],
    )

    rna_proteins = [
        ("pabp", 19.0, 35.0, 5.0, (15, 10, 30), palette["protein_rbp"], palette["mrna_polya"]),
        ("argonaute", 39.0, 36.5, 4.4, (10, -20, -35), palette["protein_ago"], None),
        ("hur", 14.5, 18.0, 4.0, (-10, 20, 60), palette["protein_rbp"], palette["mrna_3utr"]),
        ("pumilio", 33.0, 19.5, 3.8, (12, -15, 110), palette["protein_rbp"], palette["mrna_3utr"]),
        ("ms2", 15.5, 1.5, 4.0, (15, 10, 20), palette["protein_context"], palette["mrna_5utr"]),
        ("mcherry", 78.0, 50.5, 3.4, (-10, 15, -40), palette["protein_ago"], None),
        ("trna", 59.0, 56.5, 4.2, (15, 10, -25), palette["mrna_5utr"], palette["mrna_5utr"]),
    ]
    for key, x, y, z_off, rot, mat, nuc_mat in rna_proteins:
        core.place_asset(col, templates, key, Vector((x, y, board_z + z_off)), rot, override_mat=mat, nucleic_mat=nuc_mat, name_prefix="KF_")

    # Translation & Protein Folding (Top-Right, sitting cleanly inside the 196x196 mm board!)
    ribo_pos = Vector((29.0, 73.2, board_z + 13.5))
    core.place_asset(col, templates, "ribosome", ribo_pos, (8, -12, 24), palette=palette, name_prefix="KF_")
    _, tric_dims = place_extra_pymol_complex(
        col, "7LUM", Vector((77.0, 76.5, board_z + 8.0)), (18, 12, -15),
        protein_mat=mat_tric,
        custom_parts=[
            ("ringA", EXTRA_PYMOL_DIR / "7LUM_surface_ringA.obj", mat_tric),
            ("ringB", EXTRA_PYMOL_DIR / "7LUM_surface_ringB.obj", mat_tric_b),
        ],
    )

    # Seat EVERY protein complex by its actual world-space lowest mesh vertex so:
    #   (a) zero complexes float above z = board_z (every single one fuses solidly into the 5 mm board), AND
    #   (b) zero tall complexes poke through the recessed waffle back (back stays completely flat at z = 0.0 mm)!
    bpy.context.view_layer.update()
    complex_groups: dict[str, list[bpy.types.Object]] = {}
    for obj in col.objects:
        if obj.type != "MESH":
            continue
        if obj.name.startswith(("KF_specimen_board", "KF_DNA_", "KF_pre_mRNA_", "KF_mature_mRNA_", "KF_scalebar")):
            continue
        grp = "_".join(obj.name.split("_")[:2])
        complex_groups.setdefault(grp, []).append(obj)

    large_complexes = {"KF_ribosome", "KF_5YZG", "KF_6LTJ", "KF_7LUM", "KF_pol2"}
    for grp, objs in sorted(complex_groups.items()):
        min_z = min((o.matrix_world @ v.co).z for o in objs for v in o.data.vertices)
        target_z = (board_z - 1.8) if grp in large_complexes else (board_z - 1.2)
        dz = target_z - min_z
        for o in objs:
            o.location.z += dz

    bpy.context.view_layer.update()
    vmin, vmax = core.scene_bbox(col)
    dims = [round(vmax.x - vmin.x, 2), round(vmax.y - vmin.y, 2), round(vmax.z - vmin.z, 2)]

    stl_info = {}
    if not args.skip_stl:
        stl_info = core.export_watertight_msla_stl(sc, col, out_dir / "idea_f_knolling_complete_msla.stl", voxel_mm=args.voxel_mm)

    report = {
        "model": "Main v2 3D-Print Model — Complete Central Dogma Square Knolling Plaque (1 nm = 1.5 mm)",
        "physical_scale": "1 nm = 1.5 mm (3.75x canonical, 1 A = 0.15 mm)",
        "all_pymol_all_atom_surfaces": True,
        "waffle_recessed_back": True,
        "bbox_mm": dims,
        "scale_bar_20nm_mm": 30.0,
        "added_pymol_complexes": {
            "5YZG_human_spliceosome_mm": splice_dims,
            "1H2V_cap_binding_complex_mm": cbc_dims,
            "7LUM_tric_cct_chaperonin_mm": tric_dims,
        },
        "dna_3954bp": {"target_mm": round(specs["dna_target_mm"], 2), "measured_mm": round(dna_len_mm, 2), "error_pct": round(100.0 * abs(dna_len_mm - specs["dna_target_mm"]) / specs["dna_target_mm"], 3)},
        "pre_mrna_3454nt": {"target_mm": round(specs["pre_mrna_target_mm"], 2), "measured_mm": round(pre_len_mm, 2), "error_pct": round(100.0 * abs(pre_len_mm - specs["pre_mrna_target_mm"]) / specs["pre_mrna_target_mm"], 3)},
        "mature_mrna_1932nt_with_80nt_polya": {"target_mm": round(mat_target_with_polya, 2), "measured_mm": round(mat_len_mm, 2), "error_pct": round(100.0 * abs(mat_len_mm - mat_target_with_polya) / mat_target_with_polya, 3), "polya_tail_nt": POLYA_TAIL_NT},
        "msla_stl": stl_info,
    }
    (out_dir / "knolling_complete_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")

    cam = core.setup_desk_scene(sc, col, args.samples, args.width, args.height)
    center = (vmin + vmax) * 0.5
    diag = (vmax - vmin).length

    if not args.skip_render:
        core.point_camera(cam, center + Vector((2.0, -4.0, 0.0)), diag, azim_deg=14.0, elev_deg=46.0, dist_mult=1.50, fstop=4.8)
        sc.render.filepath = str(out_dir / "knolling_complete_color_front.png")
        bpy.ops.render.render(write_still=True)

        # Straight-down Z-axis top view showing the ENTIRE 196x196 mm square plaque with clean margin
        core.point_camera(cam, Vector((0.0, 0.0, board_z)), diag, azim_deg=0.0, elev_deg=89.9, dist_mult=1.72, fstop=11.0)
        sc.render.filepath = str(out_dir / "knolling_complete_color_top.png")
        bpy.ops.render.render(write_still=True)

        # Macro close-up showing BOTH all-atom PyMOL B-DNA/ssRNA strands AND multi-component complexes!
        core.point_camera(cam, Vector((20.0, -28.0, board_z + 6.0)), 112.0, azim_deg=16.0, elev_deg=34.0, dist_mult=1.28, fstop=3.4)
        sc.render.filepath = str(out_dir / "knolling_complete_detail_closeup.png")
        bpy.ops.render.render(write_still=True)

        saved = core.apply_clay_override(col, palette)
        core.point_camera(cam, center + Vector((2.0, -4.0, 0.0)), diag, azim_deg=14.0, elev_deg=46.0, dist_mult=1.50, fstop=4.8)
        sc.render.filepath = str(out_dir / "knolling_complete_clay_front.png")
        bpy.ops.render.render(write_still=True)
        core.restore_materials(col, saved)

    bpy.ops.wm.save_as_mainfile(filepath=str(out_dir / "knolling_complete_sculpture.blend"))
    print(f"KNOLLING_PRODUCTION_MSLA: bbox={dims} | 5YZG={splice_dims} | 7LUM={tric_dims} | 1H2V={cbc_dims} | watertight={stl_info.get('watertight')} | vol={stl_info.get('volume_cm3')}cm3")


if __name__ == "__main__":
    main()
