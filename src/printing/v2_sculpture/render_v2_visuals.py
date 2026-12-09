#!/usr/bin/env python3
"""Unified visual rendering, B&W technical legend, 4-palette reference, sheet composition, and docs export
for the v2 Complete Central Dogma Knolling Plaque.

Modes:
  Blender passes (run on outputs/print/v2_sculpture/knolling_complete/knolling_complete_sculpture.blend):
    blender --background <blend> --factory-startup --python render_v2_visuals.py -- --mode legend-blender
    blender --background <blend> --factory-startup --python render_v2_visuals.py -- --mode palettes-blender

  System Python passes (PIL + numpy):
    python render_v2_visuals.py --mode legend-compose [out_base_dir]
    python render_v2_visuals.py --mode sheet [out_base_dir]
    python render_v2_visuals.py --mode publish-docs [out_base_dir]
    python render_v2_visuals.py --mode compose-all [out_base_dir]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

_SRC_DIR = Path(__file__).resolve().parents[2]
for _p in (str(_SRC_DIR), str(_SRC_DIR / "canonical")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import common  # noqa: E402
import palette as shared_palette  # noqa: E402

ROOT = common.REPO_ROOT
DEFAULT_BASE = ROOT / "outputs" / "print" / "v2_sculpture"

# Logical grouping & clean biological labels (no PDB IDs, unified DNA/pre-mRNA/mRNA names, actual TF names)
LABEL_SPEC: list[tuple[str, str, tuple[float, float]]] = [
    ("KF_DNA_3954bp", "DNA (3,954 bp)", (0, 0)),
    ("KF_pre_mRNA_3454nt", "pre-mRNA (3,454 nt)", (0, 0)),
    ("KF_mature_mRNA_1932nt_polya", "mRNA (1,932 nt)", (0, 0)),
    ("KF_actin", "β-Actin", (0, -24)),
    ("KF_tf1", "ZBTB24", (0, 22)),
    ("KF_tf3", "FOXM1", (0, 22)),
    ("KF_tf4", "MYB", (0, 22)),
    ("KF_5YEL", "CTCF", (0, 24)),
    ("KF_p53", "p53", (0, 30)),
    ("KF_1VOL", "TBP + TFIIB", (0, 32)),
    ("KF_nucleosome", "Nucleosome", (0, 34)),
    ("KF_cas9", "Cas9", (0, -34)),
    ("KF_6LTJ", "BAF", (0, -44)),
    ("KF_pol2", "RNA Pol II", (0, -40)),
    ("KF_5YZG", "Spliceosome", (0, 62)),
    ("KF_1H2V", "CBC", (0, 26)),
    ("KF_pabp", "PABP", (0, 26)),
    ("KF_hur", "HuR", (0, 24)),
    ("KF_pumilio", "Pumilio", (0, 24)),
    ("KF_argonaute", "Argonaute", (0, 26)),
    ("KF_ms2", "MS2", (0, 24)),
    ("KF_mcherry", "mCherry", (0, 24)),
    ("KF_trna", "tRNA", (4, -22)),
    ("KF_ribosome", "80S Ribosome", (-4, -68)),
    ("KF_7LUM", "TRiC/CCT", (4, -52)),
    ("KF_scalebar_20nm", "20 nm (30 mm)", (0, 16)),
]

PALETTES: list[tuple[str, str, str, dict[str, tuple[float, float, float, float]], float]] = list(
    shared_palette.V2_PLAQUE_FINALIST_PALETTES
)


def _group_key(obj_name: str) -> str | None:
    if obj_name.startswith("KF_specimen_board"):
        return "BOARD"
    if obj_name.startswith("KF_div_"):
        return "GRID"
    if obj_name.startswith("KF_scalebar"):
        return "KF_scalebar_20nm"
    for prefix, _, _ in LABEL_SPEC:
        if obj_name.startswith(prefix):
            return prefix
    return None


def run_legend_blender(base_dir: Path) -> None:
    """Render 1-sample noiseless per-molecule RGB ID map and 2D screen coordinates in Blender."""
    import bpy
    from bpy_extras.object_utils import world_to_camera_view
    from mathutils import Vector

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import scale_sculpture_core as core  # noqa: E402

    out_dir = base_dir / "knolling_complete"
    sc = bpy.context.scene
    col = bpy.data.collections.get("KnollingCompletePlaque")
    cam = sc.camera

    for obj in bpy.data.objects:
        if obj.name not in {o.name for o in col.objects} and obj.type == "MESH":
            obj.hide_render = True

    vmin, vmax = core.scene_bbox(col)
    diag = (vmax - vmin).length
    core.point_camera(cam, Vector((0.0, 0.0, 5.0)), diag, azim_deg=0.0, elev_deg=89.9, dist_mult=1.72, fstop=11.0)
    cam.data.dof.use_dof = False

    group_ids: dict[str, int] = {"BOARD": 1, "GRID": 2}
    for idx, (prefix, _, _) in enumerate(LABEL_SPEC, start=3):
        group_ids[prefix] = idx

    def _id_to_rgb(gid: int) -> tuple[float, float, float, float]:
        r = ((gid * 37) % 230 + 10) / 255.0
        g = ((gid * 73) % 230 + 10) / 255.0
        b = ((gid * 131) % 230 + 10) / 255.0
        return (r, g, b, 1.0)

    id_mats: dict[int, bpy.types.Material] = {}
    id_to_rgb255: dict[str, list[int]] = {}
    for gname, gid in group_ids.items():
        m = bpy.data.materials.new(f"_id_{gid}")
        m.use_nodes = True
        nt = m.node_tree
        nt.nodes.clear()
        out = nt.nodes.new("ShaderNodeOutputMaterial")
        em = nt.nodes.new("ShaderNodeEmission")
        rgba = _id_to_rgb(gid)
        em.inputs["Color"].default_value = rgba
        em.inputs["Strength"].default_value = 1.0
        nt.links.new(em.outputs["Emission"], out.inputs["Surface"])
        id_mats[gid] = m
        id_to_rgb255[gname] = [int(round(rgba[0] * 255)), int(round(rgba[1] * 255)), int(round(rgba[2] * 255))]

    group_world_pts: dict[str, list[Vector]] = {}
    for obj in col.objects:
        if obj.type != "MESH":
            continue
        gk = _group_key(obj.name)
        if gk is None:
            continue
        gid = group_ids[gk]
        obj.data.materials.clear()
        obj.data.materials.append(id_mats[gid])
        if gk not in ("BOARD", "GRID"):
            pts = [obj.matrix_world @ Vector(c) for c in obj.bound_box]
            group_world_pts.setdefault(gk, []).extend(pts)

    if sc.world and sc.world.use_nodes:
        nt = sc.world.node_tree
        nt.nodes.clear()
        bg = nt.nodes.new("ShaderNodeBackground")
        bg.inputs["Color"].default_value = (1.0, 1.0, 1.0, 1.0)
        bg.inputs["Strength"].default_value = 1.0
        out = nt.nodes.new("ShaderNodeOutputWorld")
        nt.links.new(bg.outputs["Background"], out.inputs["Surface"])

    sc.view_settings.view_transform = "Standard"
    sc.view_settings.look = "None"
    sc.view_settings.exposure = 0.0
    sc.cycles.samples = 1
    sc.cycles.use_denoising = False
    sc.cycles.max_bounces = 0
    sc.render.filter_size = 0.01
    sc.render.dither_intensity = 0.0
    sc.render.resolution_x = 960
    sc.render.resolution_y = 760
    sc.render.image_settings.file_format = "PNG"
    sc.render.image_settings.color_mode = "RGB"
    sc.render.filepath = str(out_dir / "knolling_legend_idmap.png")
    bpy.ops.render.render(write_still=True)

    bpy.context.view_layer.update()
    W, H = sc.render.resolution_x, sc.render.resolution_y
    coords: dict[str, dict] = {}
    for gk, pts in group_world_pts.items():
        vmin_g = Vector((min(p.x for p in pts), min(p.y for p in pts), min(p.z for p in pts)))
        vmax_g = Vector((max(p.x for p in pts), max(p.y for p in pts), max(p.z for p in pts)))
        center = (vmin_g + vmax_g) * 0.5
        co = world_to_camera_view(sc, cam, center)
        coords[gk] = {"px": round(co.x * W, 1), "py": round((1.0 - co.y) * H, 1)}

    meta = {"id_rgb": id_to_rgb255, "coords": coords, "width": W, "height": H}
    (out_dir / "knolling_legend_coords.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(f"LEGEND_IDMAP_RENDERED -> {out_dir / 'knolling_legend_idmap.png'}")


def _enable_cycles_gpu(sc, samples: int) -> None:
    import bpy

    sc.render.engine = "CYCLES"
    prefs = bpy.context.preferences.addons["cycles"].preferences
    sc.cycles.device = "CPU"
    for backend in ("CUDA", "OPTIX", "HIP", "METAL"):
        try:
            prefs.compute_device_type = backend
            prefs.get_devices()
            devs = [d for d in prefs.devices if d.type == backend]
            if devs:
                for d in prefs.devices:
                    d.use = d.type == backend
                sc.cycles.device = "GPU"
                break
        except Exception:
            continue
    sc.render.use_persistent_data = True
    sc.cycles.samples = samples
    sc.cycles.use_adaptive_sampling = True
    sc.cycles.adaptive_threshold = 0.025
    sc.cycles.use_denoising = True


def _setup_warm_oak_desk_scene(sc, col) -> tuple:
    """Build a clean, well-lit warm-oak scientist's desk with non-overlapping scale props."""
    import math
    import bpy
    from mathutils import Vector

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import scale_sculpture_core as core  # noqa: E402

    plaque_names = {o.name for o in col.objects} if col else set()
    for obj in list(bpy.data.objects):
        if obj.type == "MESH" and obj.name not in plaque_names:
            obj.hide_render = True
        if obj.type == "LIGHT":
            obj.hide_render = True

    vmin, vmax = core.scene_bbox(col)
    center = (vmin + vmax) * 0.5
    diag = (vmax - vmin).length
    z_floor = vmin.z - 0.1
    hex_lin = shared_palette.hex_to_linear

    # Warm oak tabletop with fine natural grain and subtle satin clearcoat
    bpy.ops.mesh.primitive_plane_add(size=1600.0, location=(0.0, 0.0, z_floor))
    table = bpy.context.active_object
    table.name = "Desk_Warm_Oak"
    mat_oak = bpy.data.materials.new("Desk_Warm_Oak_Mat")
    mat_oak.use_nodes = True
    nt = mat_oak.node_tree
    nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    bsdf = nt.nodes.new("ShaderNodeBsdfPrincipled")
    nt.links.new(bsdf.outputs["BSDF"], out.inputs["Surface"])
    tc = nt.nodes.new("ShaderNodeTexCoord")
    mp = nt.nodes.new("ShaderNodeMapping")
    mp.inputs["Scale"].default_value = (0.010, 0.085, 0.02)
    nt.links.new(tc.outputs["Object"], mp.inputs["Vector"])
    ns = nt.nodes.new("ShaderNodeTexNoise")
    ns.inputs["Scale"].default_value = 3.5
    ns.inputs["Detail"].default_value = 11.0
    ns.inputs["Roughness"].default_value = 0.60
    ns.inputs["Distortion"].default_value = 1.6
    nt.links.new(mp.outputs["Vector"], ns.inputs["Vector"])
    rmp = nt.nodes.new("ShaderNodeValToRGB")
    rmp.color_ramp.elements[0].position = 0.24
    rmp.color_ramp.elements[0].color = hex_lin("#856242")
    rmp.color_ramp.elements[1].position = 0.78
    rmp.color_ramp.elements[1].color = hex_lin("#bd946a")
    nt.links.new(ns.outputs["Fac"], rmp.inputs["Fac"])
    nt.links.new(rmp.outputs["Color"], bsdf.inputs["Base Color"])
    bmp = nt.nodes.new("ShaderNodeBump")
    bmp.inputs["Strength"].default_value = 0.06
    bmp.inputs["Distance"].default_value = 0.30
    nt.links.new(ns.outputs["Fac"], bmp.inputs["Height"])
    nt.links.new(bmp.outputs["Normal"], bsdf.inputs["Normal"])
    bsdf.inputs["Roughness"].default_value = 0.44
    if "Coat Weight" in bsdf.inputs:
        bsdf.inputs["Coat Weight"].default_value = 0.10
        bsdf.inputs["Coat Roughness"].default_value = 0.38
    table.data.materials.append(mat_oak)

    def mk_mat(name: str, h: str, rough: float = 0.45, metal: float = 0.0, coat: float = 0.0, trans: float = 0.0):
        m = bpy.data.materials.new(name)
        m.use_nodes = True
        b = m.node_tree.nodes["Principled BSDF"]
        b.inputs["Base Color"].default_value = hex_lin(h)
        b.inputs["Roughness"].default_value = rough
        b.inputs["Metallic"].default_value = metal
        if "Coat Weight" in b.inputs:
            b.inputs["Coat Weight"].default_value = coat
        if trans > 0.0 and "Transmission Weight" in b.inputs:
            b.inputs["Transmission Weight"].default_value = trans
            b.inputs["IOR"].default_value = 1.48
        return m

    m_brass = mk_mat("Desk_Brass", "#d1aa5c", rough=0.22, metal=0.92)
    m_steel = mk_mat("Desk_Steel", "#cfd5dd", rough=0.28, metal=0.86)
    m_pen = mk_mat("Desk_Pen", "#232830", rough=0.34, metal=0.55)
    m_paper = mk_mat("Desk_Paper", "#f2eee4", rough=0.84)
    m_nb = mk_mat("Desk_NB_Linen", "#2c3645", rough=0.76)
    m_ribbon = mk_mat("Desk_NB_Ribbon", "#c95849", rough=0.65)
    m_cork = mk_mat("Desk_Cork", "#9c744c", rough=0.82)
    m_cer = mk_mat("Desk_Ceramic", "#ece7dc", rough=0.18, coat=0.45)
    m_cof = mk_mat("Desk_Coffee", "#24160e", rough=0.06, coat=0.60)
    m_gls = mk_mat("Desk_Glass", "#eef6fa", rough=0.05, trans=0.94)
    m_cap = mk_mat("Desk_AlumCap", "#bcc4ce", rough=0.26, metal=0.88)
    m_label = mk_mat("Desk_VialLabel", "#ebe6dc", rough=0.78)

    # 1) Exact 140 mm machined charcoal & brass pen (9.6 mm dia) — >= 21 mm clear of plaque & A5 notebook
    px, py, pr = vmin.x - 26.0, -34.0, 4.8
    rot_pen = (math.radians(90), 0.0, math.radians(-3.0))
    bpy.ops.mesh.primitive_cylinder_add(vertices=32, radius=pr, depth=112.0, location=(px, py, z_floor + pr), rotation=rot_pen)
    bpy.context.active_object.data.materials.append(m_pen)
    bpy.ops.mesh.primitive_cone_add(vertices=32, radius1=pr, radius2=0.65, depth=21.0, location=(px + 3.5, py + 66.4, z_floor + pr), rotation=(math.radians(-90), 0.0, math.radians(-3.0)))
    bpy.context.active_object.data.materials.append(m_brass)
    bpy.ops.mesh.primitive_cylinder_add(vertices=32, radius=pr * 1.04, depth=7.0, location=(px - 3.1, py - 59.5, z_floor + pr), rotation=rot_pen)
    bpy.context.active_object.data.materials.append(m_brass)
    # Slim brass pocket clip on top side of pen
    bpy.ops.mesh.primitive_cube_add(size=1.0, location=(px - 1.5, py - 32.0, z_floor + pr * 2.04), rotation=(0.0, 0.0, math.radians(-3.0)))
    clip = bpy.context.active_object
    clip.scale = (1.6, 38.0, 1.0)
    clip.data.materials.append(m_brass)

    # 2) Exact A5 hardcover linen lab notebook (148 x 210 x 15 mm) — cleanly tucked in upper-left background
    nb_loc = Vector((vmin.x - 108.0, vmax.y + 62.0, z_floor + 7.5))
    nb_rot = (0.0, 0.0, math.radians(10.0))
    bpy.ops.mesh.primitive_cube_add(size=1.0, location=nb_loc, rotation=nb_rot)
    o = bpy.context.active_object
    o.scale = (148.0, 210.0, 15.0)
    o.data.materials.append(m_nb)
    # Inset cream page block peeking out along right & bottom edges
    bpy.ops.mesh.primitive_cube_add(size=1.0, location=nb_loc + Vector((2.5, -2.0, 0.0)), rotation=nb_rot)
    o = bpy.context.active_object
    o.scale = (144.0, 204.0, 11.4)
    o.data.materials.append(m_paper)
    # Thin elastic strap across the notebook cover
    bpy.ops.mesh.primitive_cube_add(size=1.0, location=nb_loc + Vector((44.0, 0.0, 0.0)), rotation=nb_rot)
    o = bpy.context.active_object
    o.scale = (6.5, 211.5, 16.0)
    o.data.materials.append(m_ribbon)

    # 3) Exact 150 mm brushed stainless-steel ruler (155 x 16 x 1.0 mm) cleanly below the plaque
    bpy.ops.mesh.primitive_cube_add(size=1.0, location=(center.x - 16.0, vmin.y - 24.0, z_floor + 0.5), rotation=(0.0, 0.0, math.radians(1.2)))
    o = bpy.context.active_object
    o.scale = (155.0, 16.0, 1.0)
    o.data.materials.append(m_steel)

    # 4) Exact standard 300 mL ceramic coffee mug (80 mm dia x 90 mm tall) on 98 mm cork coaster in upper-right
    mx, my = vmax.x + 68.0, vmax.y + 30.0
    bpy.ops.mesh.primitive_cylinder_add(vertices=48, radius=49.0, depth=4.0, location=(mx, my, z_floor + 2.0))
    bpy.context.active_object.data.materials.append(m_cork)
    bpy.ops.mesh.primitive_cylinder_add(vertices=48, radius=40.0, depth=90.0, location=(mx, my, z_floor + 4.0 + 45.0))
    bpy.context.active_object.data.materials.append(m_cer)
    bpy.ops.mesh.primitive_cylinder_add(vertices=48, radius=36.0, depth=4.0, location=(mx, my, z_floor + 4.0 + 89.0))
    bpy.context.active_object.data.materials.append(m_cof)
    bpy.ops.mesh.primitive_torus_add(major_radius=18.0, minor_radius=4.8, location=(mx + 40.0, my - 5.0, z_floor + 52.0), rotation=(math.radians(90), 0.0, math.radians(-14)))
    bpy.context.active_object.data.materials.append(m_cer)

    # 5) Exact standard 4 mL (15 x 45 mm) & 2 mL (12 x 32 mm) borosilicate glass lab vials on lower-right
    for vx, vy, vr, vh in [(vmax.x + 28.0, vmin.y + 50.0, 7.5, 45.0), (vmax.x + 50.0, vmin.y + 24.0, 6.0, 32.0)]:
        bpy.ops.mesh.primitive_cylinder_add(vertices=32, radius=vr, depth=vh, location=(vx, vy, z_floor + vh * 0.5))
        bpy.context.active_object.data.materials.append(m_gls)
        bpy.ops.mesh.primitive_cylinder_add(vertices=32, radius=vr * 1.015, depth=vh * 0.42, location=(vx, vy, z_floor + vh * 0.48))
        bpy.context.active_object.data.materials.append(m_label)
        bpy.ops.mesh.primitive_cylinder_add(vertices=32, radius=vr * 0.84, depth=7.0, location=(vx, vy, z_floor + vh + 3.5))
        bpy.context.active_object.data.materials.append(m_cap)

    # Natural daylight window + soft sky fill + crisp rim lighting
    def make_light(name: str, loc: Vector, energy: float, size: float, color: tuple[float, float, float]):
        ld = bpy.data.lights.new(name, "AREA")
        ld.shape = "RECTANGLE"
        ld.size = size
        ld.size_y = size * 0.72
        ld.energy = energy
        ld.color = color
        lo = bpy.data.objects.new(name, ld)
        lo.location = loc
        lo.rotation_euler = (center - loc).to_track_quat("-Z", "Y").to_euler()
        sc.collection.objects.link(lo)

    make_light("Desk_Window_Key", center + Vector((-275.0, -90.0, 178.0)), 165000.0, 185.0, (1.0, 0.96, 0.91))
    make_light("Desk_Sky_Fill", center + Vector((240.0, -140.0, 210.0)), 58000.0, 290.0, (0.88, 0.94, 1.0))
    make_light("Desk_Rim", center + Vector((140.0, 240.0, 155.0)), 54000.0, 160.0, (0.92, 0.96, 1.0))

    if sc.world and sc.world.use_nodes:
        nt_w = sc.world.node_tree
        nt_w.nodes.clear()
        out_w = nt_w.nodes.new("ShaderNodeOutputWorld")
        bg_w = nt_w.nodes.new("ShaderNodeBackground")
        bg_w.inputs["Color"].default_value = hex_lin("#e2dbd0")
        bg_w.inputs["Strength"].default_value = 0.56
        nt_w.links.new(bg_w.outputs["Background"], out_w.inputs["Surface"])

    sc.view_settings.view_transform = shared_palette.CANONICAL_VIEW_TRANSFORM
    sc.view_settings.look = f"{shared_palette.CANONICAL_VIEW_TRANSFORM} - {shared_palette.CANONICAL_LOOK}"
    sc.view_settings.exposure = 0.72
    return center, diag


def _apply_plaque_materials(mapping: dict[str, tuple[float, float, float, float]], metal: float = 0.0) -> None:
    import bpy

    for mat_name, rgba in mapping.items():
        mat = bpy.data.materials.get(mat_name)
        if mat is None or not mat.use_nodes:
            continue
        for n in mat.node_tree.nodes:
            if n.type == "MIX" and n.data_type == "RGBA":
                n.inputs[6].default_value = rgba
            elif n.type == "BSDF_PRINCIPLED":
                if mat_name == "sc_plinth_slate":
                    n.inputs["Roughness"].default_value = 0.36
                    if "Coat Weight" in n.inputs:
                        n.inputs["Coat Weight"].default_value = 0.16
                elif mat_name != "sc_scalebar":
                    if "Metallic" in n.inputs:
                        n.inputs["Metallic"].default_value = metal if mat_name.startswith(("sc_protein", "sc_ribo")) else 0.0
                    n.inputs["Roughness"].default_value = 0.40


def run_palettes_blender(base_dir: Path, samples: int = 36) -> None:
    """Render the 4 Grand Finalist painting reference palettes A–D on the upgraded Warm Oak desk."""
    import bpy
    from mathutils import Vector

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import scale_sculpture_core as core  # noqa: E402

    out_dir = base_dir / "knolling_complete"
    sc = bpy.context.scene
    _enable_cycles_gpu(sc, samples=samples)
    sc.render.resolution_x = 1080
    sc.render.resolution_y = 765

    col = bpy.data.collections.get("KnollingCompletePlaque")
    cam = sc.camera
    center, diag = _setup_warm_oak_desk_scene(sc, col)
    if cam is not None:
        core.point_camera(cam, center + Vector((2.0, -4.0, 2.0)), diag, azim_deg=12.0, elev_deg=44.0, dist_mult=1.78, fstop=3.5)

    for code, _title, _sub, mapping, metal in PALETTES:
        _apply_plaque_materials(mapping, metal=metal)
        out_png = out_dir / f"color_variant_{code}.png"
        sc.render.filepath = str(out_png)
        bpy.ops.render.render(write_still=True)
        print(f"COLOR_VARIANT_RENDERED: {code} -> {out_png}")


def run_obsidian_hero_blender(base_dir: Path, samples: int = 64) -> None:
    """Render the primary Warm Oak desk hero, macro close-up, and top-down view in Finalist 1."""
    import bpy
    from mathutils import Vector

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import scale_sculpture_core as core  # noqa: E402

    out_dir = base_dir / "knolling_complete"
    sc = bpy.context.scene
    _enable_cycles_gpu(sc, samples=samples)
    col = bpy.data.collections.get("KnollingCompletePlaque")
    cam = sc.camera

    center, diag = _setup_warm_oak_desk_scene(sc, col)
    _, _, _, primary_map, primary_metal = PALETTES[0]
    _apply_plaque_materials(primary_map, metal=primary_metal)

    # 1) High-res Warm Oak Desk Hero (used for README & 4-panel sheet Tile 1)
    sc.render.resolution_x = 1440
    sc.render.resolution_y = 1020
    if cam is not None:
        core.point_camera(cam, center + Vector((2.0, -4.0, 2.0)), diag, azim_deg=12.0, elev_deg=44.0, dist_mult=1.78, fstop=3.5)
    hero_png = out_dir / "v2_plaque_obsidian_goodsell.png"
    sc.render.filepath = str(hero_png)
    bpy.ops.render.render(write_still=True)
    print(f"HERO_RENDERED -> {hero_png}")

    # Also render matching 960x760 tiles for the 4-panel sheet (desk front, macro close-up, top-down)
    sc.render.resolution_x = 960
    sc.render.resolution_y = 760
    sc.cycles.samples = max(36, samples // 2)
    sc.render.filepath = str(out_dir / "knolling_complete_color_front.png")
    bpy.ops.render.render(write_still=True)

    if cam is not None:
        core.point_camera(cam, center + Vector((14.0, -18.0, 6.0)), diag, azim_deg=18.0, elev_deg=34.0, dist_mult=0.72, fstop=3.2)
    sc.render.filepath = str(out_dir / "knolling_complete_detail_closeup.png")
    bpy.ops.render.render(write_still=True)

    if cam is not None:
        core.point_camera(cam, Vector((0.0, 0.0, 5.0)), diag, azim_deg=0.0, elev_deg=89.9, dist_mult=1.72, fstop=11.0)
        cam.data.dof.use_dof = False
    sc.render.filepath = str(out_dir / "knolling_complete_color_top.png")
    bpy.ops.render.render(write_still=True)
    print("SHEET_TILES_RENDERED")


def compose_bw_legend(base_dir: Path) -> None:
    """Convert per-molecule RGB ID map into a crisp black-and-white technical blueprint legend."""
    import numpy as np
    from PIL import Image, ImageDraw, ImageFont

    out_dir = base_dir / "knolling_complete"
    id_img = np.array(Image.open(out_dir / "knolling_legend_idmap.png").convert("RGB"), dtype=np.int32)
    meta = json.loads((out_dir / "knolling_legend_coords.json").read_text(encoding="utf-8"))
    H, W, _ = id_img.shape

    def _lin_to_srgb255(rgb: list[int]) -> np.ndarray:
        lin = np.array(rgb, dtype=np.float64) / 255.0
        srgb = np.where(lin <= 0.0031308, lin * 12.92, 1.055 * np.power(np.maximum(lin, 1e-8), 1.0 / 2.4) - 0.055)
        return np.round(srgb * 255.0).astype(np.int32)

    palette_names = ["WHITE"] + list(meta["id_rgb"].keys())
    palette_rgbs = np.vstack(
        [np.array([[255, 255, 255]], dtype=np.int32)] + [_lin_to_srgb255(meta["id_rgb"][k])[None, :] for k in meta["id_rgb"]]
    )
    flat = id_img.reshape(-1, 3)
    dists = np.sum((flat[:, None, :] - palette_rgbs[None, :, :]) ** 2, axis=2)
    cls_map = np.argmin(dists, axis=1).reshape(H, W)

    board_idx = palette_names.index("BOARD")
    grid_idx = palette_names.index("GRID")

    canvas = np.full((H, W, 3), 255, dtype=np.uint8)
    is_board_or_mol = cls_map != 0
    is_grid = cls_map == grid_idx
    is_mol = is_board_or_mol & (cls_map != board_idx) & (~is_grid)

    canvas[is_board_or_mol] = (247, 248, 250)
    canvas[is_mol] = (255, 255, 255)
    canvas[is_grid] = (205, 210, 218)

    edge_h = cls_map[:, 1:] != cls_map[:, :-1]
    edge_v = cls_map[1:, :] != cls_map[:-1, :]
    edge = np.zeros((H, W), dtype=bool)
    edge[:, 1:] |= edge_h
    edge[:, :-1] |= edge_h
    edge[1:, :] |= edge_v
    edge[:-1, :] |= edge_v

    mol_edge = edge & (
        is_mol
        | np.roll(is_mol, 1, axis=0)
        | np.roll(is_mol, -1, axis=0)
        | np.roll(is_mol, 1, axis=1)
        | np.roll(is_mol, -1, axis=1)
    )
    board_edge = edge & (~mol_edge) & (~is_grid)
    canvas[board_edge] = (145, 150, 158)
    canvas[mol_edge] = (18, 20, 24)

    img = Image.fromarray(canvas, mode="RGB")
    draw = ImageDraw.Draw(img)
    font_lg = _load_ui_font(14, bold=True)
    font_sm = _load_ui_font(12, bold=True)

    coords = meta["coords"]
    for prefix, label, (dx, dy) in LABEL_SPEC:
        if prefix not in coords:
            continue
        tx = coords[prefix]["px"] + dx
        ty = coords[prefix]["py"] + dy
        is_nucleic = prefix in ("KF_DNA_3954bp", "KF_pre_mRNA_3454nt", "KF_mature_mRNA_1932nt_polya")
        font = font_lg if is_nucleic else font_sm
        bbox = draw.textbbox((0, 0), label, font=font)
        tw, th = bbox[2] - bbox[0], bbox[3] - bbox[1]
        x0, y0 = tx - tw * 0.5, ty - th * 0.5
        pad_x, pad_y = 5, 2
        draw.rectangle(
            [x0 - pad_x, y0 - pad_y, x0 + tw + pad_x, y0 + th + pad_y],
            fill=(255, 255, 255),
            outline=(180, 184, 190) if is_nucleic else None,
        )
        draw.text((x0, y0), label, fill=(12, 14, 18), font=font)

    out_png = out_dir / "knolling_complete_legend_top.png"
    img.save(out_png)
    print(f"BW_LEGEND_COMPOSED -> {out_png}")


_load_ui_font = common.load_truetype_font


def _load_sheet_fonts():
    return _load_ui_font(26, bold=True), _load_ui_font(19, bold=True), _load_ui_font(15, bold=False)


def compose_grid(tiles: list[tuple[str, Path, str]], out_path: Path, header: str, cols: int = 2) -> None:
    from PIL import Image, ImageDraw

    imgs = [Image.open(p).convert("RGB") for _, p, _ in tiles]
    tw, th = imgs[0].size
    rows = (len(tiles) + cols - 1) // cols
    pad, header_h, label_h = 22, 64, 48
    W = cols * tw + (cols + 1) * pad
    H = header_h + rows * (th + label_h) + (rows + 1) * pad
    canvas = Image.new("RGB", (W, H), (242, 244, 248))
    draw = ImageDraw.Draw(canvas)
    font_h, font_t, font_s = _load_sheet_fonts()

    draw.rectangle([0, 0, W, header_h], fill=(24, 29, 38))
    draw.text((pad, 17), header, fill=(245, 247, 250), font=font_h)

    for idx, ((title, _, subtitle), im) in enumerate(zip(tiles, imgs)):
        r, c = divmod(idx, cols)
        x0 = pad + c * (tw + pad)
        y0 = header_h + pad + r * (th + label_h + pad)
        canvas.paste(im, (x0, y0))
        draw.rectangle([x0, y0 + th, x0 + tw, y0 + th + label_h], fill=(32, 38, 48))
        draw.text((x0 + 14, y0 + th + 6), title, fill=(245, 247, 250), font=font_t)
        draw.text((x0 + 14, y0 + th + 27), subtitle, fill=(175, 188, 204), font=font_s)

    canvas.save(out_path)


def compose_sheets(base_dir: Path) -> None:
    kf_dir = base_dir / "knolling_complete"
    rep = json.loads((kf_dir / "knolling_complete_report.json").read_text(encoding="utf-8"))
    d = rep["bbox_mm"]
    stl = rep.get("msla_stl", {})
    wt = "Watertight STL" if stl.get("watertight") else "Preview"
    vol = f" ({stl.get('volume_cm3', 0):.1f} cm³)" if stl else ""
    sub = f"Size: {d[0]:.0f}×{d[1]:.0f}×{d[2]:.0f} mm  |  1 nm = 1.5 mm (0.00% err)  |  {wt}{vol}"

    legend_png = kf_dir / "knolling_complete_legend_top.png"
    fourth_tile = (
        ("Top-Down Technical Outline Legend (All 21 Complexes + Nucleic Acids)", legend_png, "Black-and-white blueprint key for every molecule, nucleic acid stage & 20 nm scale bar")
        if legend_png.exists()
        else ("Raw MSLA Grey Resin Preview (Desk + Pen)", kf_dir / "knolling_complete_clay_front.png", "196×196 mm square board with weight-saving recessed back — zero front supports")
    )

    compose_grid(
        [
            ("Desk View (140 mm Pen) — Complete Central Dogma Plaque", kf_dir / "knolling_complete_color_front.png", sub),
            ("Macro Close-Up (All-Atom PyMOL B-DNA, ssRNA & Multi-Component Complexes)", kf_dir / "knolling_complete_detail_closeup.png", "Tube-free all-atom molecular surfaces at exact 1 nm = 1.5 mm scale"),
            ("Top-Down Architectural View (Straight Down Z-Axis)", kf_dir / "knolling_complete_color_top.png", "Equal-width ~82 mm nucleic acid blocks + 21-complex protein column (incl. BAF, TBP+TFIIB & CTCF)"),
            fourth_tile,
        ],
        base_dir / "idea_f_knolling_complete_sheet.png",
        "v2 Main 3D-Print Model — Complete Central Dogma Knolling Plaque (1 nm = 1.5 mm, MSLA-Ready)",
    )

    variant_tiles = [(title, kf_dir / f"color_variant_{code}.png", subtitle) for code, title, subtitle, _, _ in PALETTES]
    if all(p.exists() for _, p, _ in variant_tiles):
        compose_grid(
            variant_tiles,
            base_dir / "knolling_4_color_versions.png",
            "Complete Central Dogma Knolling Plaque — Painting Reference Palettes A–D (Unified Matte Black Base)",
        )
    print(f"V2_SHEETS_COMPOSED -> {base_dir}")


def publish_docs_images(base_dir: Path) -> None:
    """Export web-optimized JPEGs from v2 outputs directly into docs/images/print/."""
    from PIL import Image

    out_docs = ROOT / "docs" / "images" / "print"
    out_docs.mkdir(parents=True, exist_ok=True)
    kf_dir = base_dir / "knolling_complete"
    jobs = [
        (kf_dir / "v2_plaque_obsidian_goodsell.png", out_docs / "v2-plaque-obsidian.jpg", 1440, 92),
        (base_dir / "idea_f_knolling_complete_sheet.png", out_docs / "v2-plaque-sheet.jpg", 1800, 88),
        (base_dir / "knolling_4_color_versions.png", out_docs / "v2-plaque-palettes.jpg", 1800, 88),
        (kf_dir / "msla_dfm_heatmaps.png", out_docs / "v2-plaque-dfm-heatmaps.jpg", 1600, 90),
    ]
    for src, dst, max_w, quality in jobs:
        if not src.exists():
            continue
        img = Image.open(src).convert("RGB")
        if img.width > max_w:
            img = img.resize((max_w, int(round(img.height * (max_w / img.width)))), Image.Resampling.LANCZOS)
        img.save(dst, "JPEG", quality=quality, optimize=True)
        print(f"PUBLISHED_DOC_IMG -> {dst} ({dst.stat().st_size / 1024:.1f} KB)")


def _parse_args() -> argparse.Namespace:
    argv = sys.argv[sys.argv.index("--") + 1 :] if "--" in sys.argv else sys.argv[1:]
    p = argparse.ArgumentParser(description="Unified v2 Knolling Plaque visual renderer and sheet composer.")
    p.add_argument(
        "--mode",
        required=True,
        choices=["legend-blender", "palettes-blender", "obsidian-hero", "legend-compose", "sheet", "publish-docs", "compose-all"],
    )
    p.add_argument("base_dir", nargs="?", default=str(DEFAULT_BASE))
    p.add_argument("--samples", type=int, default=28)
    return p.parse_args(argv)


def main() -> None:
    args = _parse_args()
    base_dir = Path(args.base_dir).resolve()
    if args.mode == "legend-blender":
        run_legend_blender(base_dir)
    elif args.mode == "palettes-blender":
        run_palettes_blender(base_dir, samples=args.samples)
    elif args.mode == "obsidian-hero":
        run_obsidian_hero_blender(base_dir, samples=args.samples)
    elif args.mode == "legend-compose":
        compose_bw_legend(base_dir)
    elif args.mode == "sheet":
        compose_sheets(base_dir)
    elif args.mode == "publish-docs":
        publish_docs_images(base_dir)
    elif args.mode == "compose-all":
        compose_bw_legend(base_dir)
        compose_sheets(base_dir)


if __name__ == "__main__":
    main()
