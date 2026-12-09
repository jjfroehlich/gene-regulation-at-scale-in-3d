"""Camera-space annotations, color legend, and close-ups for canonical still renders.

Molecular meshes and transforms are read-only here; context geometry is copied.
"""

from __future__ import annotations

import math
import re

import bpy
from mathutils import Vector
from mathutils.kdtree import KDTree

DETAILS = {
    "p53_dna": ("p53 tetramer + DNA", "Structure: 3TS8"),
    "nucleosome_loop": ("Nucleosome + wrapped DNA", "Structure: 1AOI"),
    "polymerase_gene_end": (
        "RNA polymerase II at the gene end",
        "Structure: 2E2I · DNA context and nascent RNA 3′ end",
    ),
    "ribosome_trna": (
        "Human 80S ribosome + nascent peptide + tRNA",
        "Structure: 4UG0 (40S / 60S) · tRNA: 4TNA",
    ),
    "actin_product": ("Actin protein", "Structure: 1J6Z · 375 amino acids"),
    "cas9_dna": ("Cas9 + guide / target DNA", "Structure: 4UN3"),
}

OVERVIEW_MOLECULE_LABELS = {
    "label_RNA polymerase II elongation complex": "RNA Pol II",
    "label_Ribosome small subunit": "Ribosome (40S)",
    "label_Ribosome large subunit": "(60S)",
    "label_Standalone tRNA": "tRNA",
    "label_Nucleosome": "Nucleosome",
    "label_Cas9": "Cas9",
    "label_Actin protein": "Actin",
    "label_Transcription factor 1": "ZBTB24",
    "label_Transcription factor 4": "R2R3 MYB",
    "label_p53 tetramer bound to DNA": "p53 tetramer",
    "label_Transcription factor 3": "FOXM1-DBD",
    "label_Argonaute": "Argonaute",
    "label_Poly(A)-binding RBP": "PABP",
    "label_HuR-like RBP": "HuR",
    "label_Pumilio RBP": "PUM2",
    "label_MS2 coat protein MCP": "MS2",
    "label_mCherry/RFP tag": "mCherry",
}

def overlay_material(renderer, source):
    """Return an unlit emission material matching ``source.diffuse_color``."""
    name = "presentation_" + source.name
    material = bpy.data.materials.get(name)
    if material is None:
        material = bpy.data.materials.new(name)
        material.use_nodes = True
        material.node_tree.nodes.clear()
        output_node = material.node_tree.nodes.new("ShaderNodeOutputMaterial")
        emission_node = material.node_tree.nodes.new("ShaderNodeEmission")
        emission_node.inputs["Color"].default_value = source.diffuse_color
        material.node_tree.links.new(emission_node.outputs[0], output_node.inputs["Surface"])
    return material


def text(
    renderer,
    camera,
    collections,
    materials,
    name: str,
    body: str,
    x: float,
    y: float,
    pixels: float = 26,
    align: str = "LEFT",
    detail: bool = False,
    source=None,
    material: str = "black",
):
    """Place a camera-plane font object sized to a consistent cap height in pixels."""
    obj = source or renderer.base.create_text(
        name, body, (0, 0, 0), 1, materials["black"], collections["Labels"]
    )
    obj.data.body = "H"  # One cap-height reference gives every title/label a consistent type size.
    obj.data.size = 1
    obj.data.offset = 0.012  # Modest stroke weight survives downsampling to normal display size.
    obj.data.align_x = align
    obj.data.align_y = "CENTER"
    obj.rotation_euler = camera.rotation_euler
    obj.location = renderer._camera_overlay_point(camera, x, y, -1.0)
    obj.hide_render = False
    obj["presentation_overlay"] = True
    if detail:
        obj["canonical_detail_title"] = True
    obj.data.materials.clear()
    obj.data.materials.append(overlay_material(renderer, materials[material]))

    bpy.context.view_layer.update()
    box = renderer._projected_objects_bounds(camera, [obj])
    actual_px = (box[3] - box[2]) * bpy.context.scene.render.resolution_y
    ratio = pixels / max(actual_px, 1e-8)
    obj.data.size *= ratio
    obj.data.offset *= ratio
    obj.data.body = body

    bpy.context.view_layer.update()
    box = renderer._projected_objects_bounds(camera, [obj])
    _, view_height = renderer.camera_view_dimensions(camera)
    dy = (y - (box[2] + box[3]) / 2.0) * view_height
    obj.location += camera.matrix_world.to_3x3() @ Vector((0, dy, 0))
    bpy.context.view_layer.update()
    return obj


def line(
    renderer,
    camera,
    collections,
    materials,
    name: str,
    points: list[tuple[float, float]],
    detail: bool = False,
    material: str = "label_grey",
    thickness: float = 1.6,
):
    """Draw a camera-plane curve segment with pixel-calibrated stroke thickness."""
    view_width, _ = renderer.camera_view_dimensions(camera)
    radius = view_width / bpy.context.scene.render.resolution_x * thickness / 2.0
    world_points = [tuple(renderer._camera_overlay_point(camera, px, py, -1.02)) for px, py in points]
    obj = renderer.base.create_curve(
        name,
        world_points,
        radius,
        overlay_material(renderer, materials[material]),
        collections["Labels"],
        resolution=1,
    )
    obj["presentation_overlay"] = True
    obj["canonical_annotation_leader"] = True
    if detail:
        obj["canonical_detail_title"] = True
    return obj


def project_point(camera, renderer, world_point) -> tuple[float, float]:
    """Project a world coordinate into normalized [0, 1] orthographic camera space."""
    local = camera.matrix_world.inverted() @ Vector(world_point)
    view_width, view_height = renderer.camera_view_dimensions(camera)
    return local.x / view_width + 0.5, local.y / view_height + 0.5


def place_overview_labels(renderer, camera_name: str, collections, materials) -> dict:
    """Place camera-plane overview labels, scale bars, category extents, and color legend."""
    camera = bpy.data.objects[camera_name]
    camera.data.dof.use_dof = False
    renderer._remove_annotation_guides()

    preserved_names = set(renderer.PRIMARY_CALLOUTS) | {renderer.COMPACT_CALLOUT["object"]}
    for obj in list(bpy.data.objects):
        if obj.get("presentation_overlay") and not obj.get("pdb_id") and obj.name not in preserved_names:
            bpy.data.objects.remove(obj, do_unlink=True)

    # Original physical comparison bars are retained in the blend, but the overview uses camera-plane copies.
    for obj in bpy.data.objects:
        if obj.name.startswith("label_scale_") or any(c.name == "Scale bars" for c in obj.users_collection):
            obj.hide_render = True

    labels = [o for o in bpy.data.objects if o.type == "FONT" and o.get("pdb_id")]
    molecular_boxes = {o.name: renderer._projected_object_bounds(camera, o) for o in labels}
    compact_meshes = [o for o in bpy.data.objects if o.type == "MESH" and o.name.startswith("actin mRNA compact")]
    compact_bounds = renderer._projected_objects_bounds(camera, compact_meshes)
    molecular_boxes["compact"] = compact_bounds

    # Exclude nucleic-acid centerlines from candidate label rectangles as well as protein silhouettes.
    path_points: list[tuple[float, float]] = []
    paths: dict[str, list[tuple[float, float]]] = {}
    for path_name in ("Canonical_DNA_source_path", "Canonical_mRNA_source_path"):
        obj = bpy.data.objects[path_name]
        coords = [
            project_point(camera, renderer, obj.matrix_world @ point.co.xyz)
            for spline in obj.data.splines
            for point in spline.points
        ]
        paths[path_name] = coords
        path_points.extend(coords)

    occupied: list[tuple[float, float, float, float]] = []
    all_rows: list[dict] = []

    def record_fixed(obj):
        box = renderer._projected_objects_bounds(camera, [obj])
        occupied.append(box)
        return box

    # Lower-left comparison scale bars.
    view_width, _ = renderer.camera_view_dimensions(camera)
    scale_entries = [
        ("DNA 100 bp", 13.6),
        ("RNA 100 nt", 12.0),
        ("Protein 33 aa", 4.752),
        ("10 nm", 4.0),
    ]
    for index, (scale_label, length_mm) in enumerate(scale_entries):
        y_pos = 0.145 - 0.035 * index
        x_start = 0.035
        x_end = x_start + length_mm / view_width
        line(
            renderer,
            camera,
            collections,
            materials,
            f"overview_scale_{index}",
            [(x_start, y_pos), (x_end, y_pos)],
            material="scale_grey",
            thickness=6.0,
        )
        label_x = x_start + 13.6 / view_width + 0.013
        record_fixed(
            text(
                renderer,
                camera,
                collections,
                materials,
                f"overview_scale_label_{index}",
                scale_label,
                label_x,
                y_pos,
                pixels=26,
                material="scale_grey",
            )
        )
        occupied.append((x_start, x_end, y_pos - 0.005, y_pos + 0.005))

    def place_callout(obj, body: str, anchor_box, pixels: float, preferred=None) -> dict:
        text(renderer, camera, collections, materials, obj.name, body, 0.5, 0.5, pixels, "CENTER", source=obj)
        box = renderer._projected_objects_bounds(camera, [obj])
        width = box[1] - box[0]
        height = box[3] - box[2]
        anchor_x = (anchor_box[0] + anchor_box[1]) / 2.0
        anchor_y = (anchor_box[2] + anchor_box[3]) / 2.0

        if obj.name in {"label_Ribosome large subunit", "label_Ribosome small subunit"}:
            ribosome_boxes = [
                molecular_boxes["label_Ribosome large subunit"],
                molecular_boxes["label_Ribosome small subunit"],
            ]
            left_edge = min(b[0] for b in ribosome_boxes)
            top_edge = max(b[3] for b in ribosome_boxes)
            y_offset = -0.008 if obj.name == "label_Ribosome small subunit" else -0.044
            preferred = (left_edge - 0.016 - width / 2.0, top_edge + y_offset)

        candidates = [] if preferred is None else [preferred]
        for gap in (0.009, 0.024, 0.045, 0.070, 0.10):
            candidates.extend(
                [
                    (anchor_x, anchor_box[3] + gap + height / 2.0),
                    (anchor_box[1] + gap + width / 2.0, anchor_y),
                    (anchor_box[0] - gap - width / 2.0, anchor_y),
                    (anchor_x, anchor_box[2] - gap - height / 2.0),
                ]
            )
            for dx in (-0.07, -0.035, 0.035, 0.07):
                candidates.extend(
                    [
                        (anchor_x + dx, anchor_box[3] + gap + height / 2.0),
                        (anchor_x + dx, anchor_box[2] - gap - height / 2.0),
                    ]
                )

        valid = []
        for cand_x, cand_y in candidates:
            cand_box = renderer._label_box((cand_x, cand_y), width, height)
            if cand_box[0] < 0.025 or cand_box[1] > 0.812 or cand_box[2] < 0.052 or cand_box[3] > 0.976:
                continue
            if any(renderer._boxes_overlap(cand_box, other, pad=0.003) for other in occupied):
                continue
            if any(renderer._boxes_overlap(cand_box, other, pad=0.003) for other in molecular_boxes.values()):
                continue
            if any(
                cand_box[0] - 0.003 <= px <= cand_box[1] + 0.003
                and cand_box[2] - 0.004 <= py <= cand_box[3] + 0.004
                for px, py in path_points
            ):
                continue
            edge = (
                max(cand_box[0], min(anchor_x, cand_box[1])),
                max(cand_box[2], min(anchor_y, cand_box[3])),
            )
            distance = math.hypot(edge[0] - anchor_x, edge[1] - anchor_y)
            valid.append((distance, (cand_x, cand_y), cand_box, edge))

        if not valid:
            raise RuntimeError(f"No collision-free overview label position: {body}")

        distance, (placed_x, placed_y), placed_box, edge = next(
            (candidate for candidate in valid if candidate[1] == preferred),
            min(valid, key=lambda candidate: candidate[0]),
        )
        obj.location = renderer._camera_overlay_point(camera, placed_x, placed_y)
        occupied.append(placed_box)
        leader = line(
            renderer,
            camera,
            collections,
            materials,
            "leader_" + obj.name,
            [(anchor_x, anchor_y), edge],
            thickness=1.6,
        )
        row = {
            "object": obj.name,
            "text": body,
            "anchor_position": [anchor_x, anchor_y],
            "view_position": [placed_x, placed_y],
            "estimated_view_box": [width, height],
            "molecule_projected_bounds": list(anchor_box),
            "leader": leader.name,
            "displacement": distance,
            "placement_space": "camera_plane",
            "projected_height_px": pixels,
        }
        all_rows.append(row)
        return row

    # Keep the three general molecular categories in a dedicated right-hand column.
    # Parallel lines show the overlapping vertical extents of DNA and extended mRNA.
    primary_rows = []
    for name, spec in renderer.PRIMARY_CALLOUTS.items():
        obj = bpy.data.objects.get(name)
        if "DNA" in name:
            ys = [pt[1] for pt in paths["Canonical_DNA_source_path"]]
            span = (min(ys), max(ys))
            line_x = 0.835
            y_pos = sum(span) / 2.0
        elif "mRNA" in name:
            ys = [pt[1] for pt in paths["Canonical_mRNA_source_path"]]
            span = (min(ys), max(ys))
            line_x = 0.825
            y_pos = span[0] + 0.69 * (span[1] - span[0])
        else:
            actin_box = molecular_boxes["label_Actin protein"]
            y_pos = (actin_box[2] + actin_box[3]) / 2.0
            span = (y_pos - 0.016, y_pos + 0.016)
            line_x = 0.825

        obj = text(renderer, camera, collections, materials, name, spec["text"], 0.855, y_pos, 36, source=obj)
        box = record_fixed(obj)
        extent_line = line(
            renderer,
            camera,
            collections,
            materials,
            "overview_group_line_" + name,
            [(line_x, span[0]), (line_x, span[1])],
            material="scale_grey",
            thickness=3.0,
        )
        row = {
            "object": name,
            "text": spec["text"],
            "view_position": [0.855, y_pos],
            "span": list(span),
            "line": extent_line.name,
            "line_x": line_x,
            "leader": None,
            "estimated_view_box": [box[1] - box[0], box[3] - box[2]],
            "placement_space": "camera_plane",
            "projected_height_px": 36,
        }
        primary_rows.append(row)
        all_rows.append(row)

    compact_obj = bpy.data.objects[renderer.COMPACT_CALLOUT["object"]]
    compact_row = place_callout(compact_obj, "Compact mRNA conformation", compact_bounds, 26)
    compact_row.update(overlaps_molecule=False, offset=list(renderer.COMPACT_CALLOUT["offset"]))

    # Optional splicing & nuclear export callout at the intentional mRNA break near Pol II.
    splicing_mid = bpy.context.scene.get("mrna_splicing_break_midpoint_mm")
    if splicing_mid is not None:
        sx, sy = project_point(camera, renderer, Vector(splicing_mid))
        splicing_box = (sx - 0.008, sx + 0.008, sy - 0.008, sy + 0.008)
        splicing_obj = renderer.base.create_text(
            "overview_splicing_callout",
            "splicing (3,454 → 1,852 nt)\n& nuclear export",
            (0, 0, 0),
            1,
            materials["scale_grey"],
            collections["Labels"],
        )
        place_callout(
            splicing_obj,
            "splicing (3,454 → 1,852 nt) & nuclear export",
            splicing_box,
            20,
            preferred=(sx - 0.02, sy + 0.048),
        )
        splicing_obj.data.materials.clear()
        splicing_obj.data.materials.append(overlay_material(renderer, materials["scale_grey"]))

    molecule_rows = []
    for obj in sorted(labels, key=lambda item: -molecular_boxes[item.name][3]):
        fallback_body = re.sub(r"\s*\([A-Za-z0-9]{4}\)", "", obj.data.body).strip()
        body = OVERVIEW_MOLECULE_LABELS.get(obj.name, fallback_body)
        molecule_rows.append(place_callout(obj, body, molecular_boxes[obj.name], 26))

    bpy.context.view_layer.update()
    visible_text = [o for o in bpy.data.objects if o.type == "FONT" and not o.hide_render]
    actual_boxes = {o.name: renderer._projected_objects_bounds(camera, [o]) for o in visible_text}
    visible_names = list(actual_boxes)
    collisions = [
        (first, second)
        for index, first in enumerate(visible_names)
        for second in visible_names[index + 1 :]
        if renderer._boxes_overlap(actual_boxes[first], actual_boxes[second], pad=0.001)
    ]
    overlaps = [
        (text_name, mol_name)
        for text_name, box in actual_boxes.items()
        for mol_name, other in molecular_boxes.items()
        if renderer._boxes_overlap(box, other, pad=0.001)
    ]
    clipped = [
        name
        for name, box in actual_boxes.items()
        if box[0] < 0.01 or box[1] > 0.99 or box[2] < 0.005 or box[3] > 0.99
    ]

    render_height = bpy.context.scene.render.resolution_y
    for row in all_rows:
        box = actual_boxes[row["object"]]
        row["projected_height_px"] = (box[3] - box[2]) * render_height

    if actual_boxes["label_Ribosome small subunit"][2] <= actual_boxes["label_Ribosome large subunit"][3]:
        raise RuntimeError("Ribosome 40S label must appear above the 60S label")
    if collisions or overlaps or clipped:
        raise RuntimeError(
            f"Overview annotation validation: collisions={collisions}, overlaps={overlaps}, clipped={clipped}"
        )

    furthest_row = max(molecule_rows, key=lambda item: item["displacement"])
    return {
        "policy": (
            "right-side molecular categories and vertical extent lines; packed biological molecule "
            "labels; grey lower-left comparison scales"
        ),
        "camera": camera_name,
        "placed_label_count": len(all_rows),
        "primary_callouts": primary_rows,
        "compact_callout": compact_row,
        "rows": molecule_rows,
        "collision_pairs": collisions,
        "molecule_overlap_pairs": overlaps,
        "measured_text_boxes": {name: list(box) for name, box in actual_boxes.items()},
        "maximum_displacement": furthest_row["displacement"],
        "maximum_displacement_object": furthest_row["object"],
    }


def add_polymerase_dna_context(renderer, collections) -> None:
    """Extract the final 18 mm of the DNA mesh so the helix exits cleanly off-frame in the Pol II close-up."""
    source = bpy.data.objects.get("DNA B-form direct fused PyMOL-like surface")
    path_obj = bpy.data.objects["Canonical_DNA_source_path"]
    points = [
        path_obj.matrix_world @ pt.co.xyz - Vector((0, 0, 0.16))
        for spline in path_obj.data.splines
        for pt in spline.points
    ]
    tail = [points[-1]]
    accumulated = 0.0
    for index in range(len(points) - 2, -1, -1):
        accumulated += (points[index + 1] - points[index]).length
        if accumulated > 18.0:
            break
        tail.append(points[index])

    kd_tree = KDTree(len(tail))
    for index, point in enumerate(tail):
        kd_tree.insert(point, index)
    kd_tree.balance()

    selected = {
        vertex.index
        for vertex in source.data.vertices
        if kd_tree.find(source.matrix_world @ vertex.co)[2] < 0.8
    }
    faces = [poly for poly in source.data.polygons if all(v in selected for v in poly.vertices)]
    if not faces:
        raise RuntimeError("Polymerase DNA context is empty")

    used_vertices = sorted({v for poly in faces for v in poly.vertices})
    remap = {old_idx: new_idx for new_idx, old_idx in enumerate(used_vertices)}
    mesh = bpy.data.meshes.new("detail_polymerase_dna_context_mesh")
    mesh.from_pydata(
        [tuple(source.matrix_world @ source.data.vertices[idx].co) for idx in used_vertices],
        [],
        [[remap[v] for v in poly.vertices] for poly in faces],
    )
    for material in source.data.materials:
        mesh.materials.append(material)
    for dst_poly, src_poly in zip(mesh.polygons, faces):
        dst_poly.material_index = src_poly.material_index
        dst_poly.use_smooth = src_poly.use_smooth

    obj = bpy.data.objects.new("detail_polymerase_dna_context", mesh)
    collections["Detail context"].objects.link(obj)
    obj.hide_render = True
    obj.hide_viewport = True
    obj["presentation_context_copy"] = True


def _extract_mesh_near_path(
    name: str,
    sources: list[bpy.types.Object],
    sample_points: list[Vector],
    radius_mm: float,
    collection,
) -> bpy.types.Object | None:
    """Copy faces from ``sources`` within ``radius_mm`` of ``sample_points`` into a hidden context mesh."""
    if not sources or not sample_points:
        return None
    kd_tree = KDTree(len(sample_points))
    for index, pt in enumerate(sample_points):
        kd_tree.insert(pt, index)
    kd_tree.balance()

    all_verts: list[tuple[float, float, float]] = []
    all_faces: list[list[int]] = []
    face_materials: list[int] = []
    face_smooth: list[bool] = []
    materials_list: list[bpy.types.Material] = []
    material_index_map: dict[str, int] = {}

    for source in sources:
        selected = {
            vertex.index
            for vertex in source.data.vertices
            if kd_tree.find(source.matrix_world @ vertex.co)[2] < radius_mm
        }
        faces = [poly for poly in source.data.polygons if all(v in selected for v in poly.vertices)]
        if not faces:
            continue
        used = sorted({v for poly in faces for v in poly.vertices})
        base_offset = len(all_verts)
        remap = {old_idx: base_offset + idx for idx, old_idx in enumerate(used)}
        all_verts.extend(tuple(source.matrix_world @ source.data.vertices[idx].co) for idx in used)
        for poly in faces:
            all_faces.append([remap[v] for v in poly.vertices])
            mat = source.data.materials[poly.material_index] if poly.material_index < len(source.data.materials) else None
            if mat is not None:
                if mat.name not in material_index_map:
                    material_index_map[mat.name] = len(materials_list)
                    materials_list.append(mat)
                face_materials.append(material_index_map[mat.name])
            else:
                face_materials.append(0)
            face_smooth.append(bool(poly.use_smooth))

    if not all_faces:
        return None

    mesh = bpy.data.meshes.new(name + "_mesh")
    mesh.from_pydata(all_verts, [], all_faces)
    for mat in materials_list:
        mesh.materials.append(mat)
    for dst_poly, mat_idx, smooth in zip(mesh.polygons, face_materials, face_smooth):
        dst_poly.material_index = mat_idx
        dst_poly.use_smooth = smooth

    obj = bpy.data.objects.new(name, mesh)
    collection.objects.link(obj)
    obj.hide_render = True
    obj.hide_viewport = True
    obj["presentation_context_copy"] = True
    return obj


def _polyline_slice_by_length(points: list[Vector], start_frac: float, end_frac: float) -> list[Vector]:
    """Return points along ``points`` whose cumulative arc-length lies in [start_frac, end_frac]."""
    if len(points) < 2:
        return list(points)
    cumulative = [0.0]
    for index in range(1, len(points)):
        cumulative.append(cumulative[-1] + (points[index] - points[index - 1]).length)
    total = cumulative[-1]
    if total <= 1e-9:
        return list(points)
    lo = total * start_frac
    hi = total * end_frac
    return [pt for pt, dist in zip(points, cumulative) if lo <= dist <= hi]


def add_mrna_detail_context(renderer, collections) -> None:
    """Copy sculpted elongated mRNA mesh segments for Pol II and Ribosome close-ups."""
    mrna_meshes = [
        obj
        for obj in bpy.data.objects
        if obj.type == "MESH" and obj.name.startswith("actin mRNA elongated")
    ]
    path_obj = bpy.data.objects.get("Canonical_mRNA_source_path")
    if not mrna_meshes or path_obj is None:
        return
    points = [
        path_obj.matrix_world @ pt.co.xyz - Vector((0, 0, 0.16))
        for spline in path_obj.data.splines
        for pt in spline.points
    ]
    if len(points) < 4:
        return
    pol_points = _polyline_slice_by_length(points, 0.0, 0.042)
    ribo_points = _polyline_slice_by_length(points, 0.855, 0.945)
    _extract_mesh_near_path(
        "presentation_context_polymerase_mrna", mrna_meshes, pol_points, 0.85, collections["Detail context"]
    )
    _extract_mesh_near_path(
        "presentation_context_ribosome_mrna", mrna_meshes, ribo_points, 0.85, collections["Detail context"]
    )


def _choose_scale_bar(required_scale: float, units: dict) -> tuple[float, float, float]:
    """Select the tightest orthographic scale and 1-2-5 nm scale bar satisfying [0.15, 0.25] width."""
    candidates = []
    for power in range(-3, 6):
        for mantissa in (1, 2, 5):
            nm = mantissa * (10.0**power)
            mm = nm * units["nm_to_mm"]
            scale = max(required_scale, mm / 0.25)
            if 0.15 - 1e-8 <= mm / scale <= 0.25 + 1e-8:
                candidates.append((scale, nm, mm))
    return min(candidates)


def compute_shared_closeup_scale(
    renderer,
    camera_names: dict[str, str],
    keys: list[str],
    overview_visibility: dict[str, bool],
    units: dict,
) -> tuple[float, float, float]:
    """Compute a single shared orthographic scale across all detail close-ups for direct size comparison."""
    aspect = bpy.context.scene.render.resolution_x / bpy.context.scene.render.resolution_y
    max_required = 0.0
    for key in keys:
        renderer.restore_render_visibility(overview_visibility)
        renderer.apply_focus_visibility(key)
        bounds = renderer.camera_space_renderable_bounds(camera_names[key])
        required = max(bounds["width"] / 0.82, bounds["height"] * aspect / 0.76)
        max_required = max(max_required, required)
    renderer.restore_render_visibility(overview_visibility)
    return _choose_scale_bar(max_required, units)


def render_closeup(
    renderer,
    key: str,
    shared_camera,
    collections,
    materials,
    units,
    shared_scale: tuple[float, float, float] | None = None,
) -> dict:
    """Render a detail panel with title, PDB caption, and a 1-2-5 nm scale bar.

    When ``shared_scale`` is supplied, all detail panels share the exact same
    orthographic magnification and scale bar so molecules can be compared directly.
    """
    for obj in list(bpy.data.objects):
        if obj.get("canonical_detail_title"):
            bpy.data.objects.remove(obj, do_unlink=True)

    renderer.apply_focus_visibility(key)

    camera = shared_camera.copy()
    camera.data = shared_camera.data.copy()
    camera.name = shared_camera.name + "_closeup"
    bpy.context.scene.collection.objects.link(camera)
    camera.data.dof.use_dof = False
    bpy.context.scene.camera = camera

    # Compute framing bounds on the primary subject before unhiding extended off-frame context strands.
    bounds = renderer.camera_space_renderable_bounds(camera.name)
    if shared_scale is not None:
        scale, nm, mm = shared_scale
    else:
        aspect = bpy.context.scene.render.resolution_x / bpy.context.scene.render.resolution_y
        required_scale = max(bounds["width"] / 0.80, bounds["height"] * aspect / 0.70)
        scale, nm, mm = _choose_scale_bar(required_scale, units)

    center = Vector(
        (
            (bounds["min_x"] + bounds["max_x"]) / 2.0,
            (bounds["min_y"] + bounds["max_y"]) / 2.0 + (1.4 if key == "ribosome_trna" else 0.0),
            0.0,
        )
    )
    camera.location += camera.matrix_world.to_3x3() @ center
    camera.data.ortho_scale = scale

    # Unhide sculpted nucleic context extensions after framing so strands exit cleanly off-frame.
    if key == "polymerase_gene_end":
        dna_ctx = bpy.data.objects.get("detail_polymerase_dna_context")
        if dna_ctx:
            dna_ctx.hide_render = False
        mrna_ctx = bpy.data.objects.get("presentation_context_polymerase_mrna")
        if mrna_ctx:
            mrna_ctx.hide_render = False
            fallback_curve = bpy.data.objects.get("detail_polymerase_gene_end_rna")
            if fallback_curve:
                fallback_curve.hide_render = True
    elif key == "ribosome_trna":
        mrna_ctx = bpy.data.objects.get("presentation_context_ribosome_mrna")
        if mrna_ctx:
            mrna_ctx.hide_render = False
            fallback_curve = bpy.data.objects.get("detail_ribosome_mrna")
            if fallback_curve:
                fallback_curve.hide_render = True

    bpy.context.view_layer.update()

    environment = renderer.add_canonical_beauty_environment(camera.name, collections)
    title, caption = DETAILS[key]
    detail_font_px = 56
    # Titles and PDB IDs are carried in Markdown captions; keep only the 20 nm scale bar inside each detail still.
    scale_x_start = (0.94 - mm / scale) if key == "polymerase_gene_end" else 0.06
    scale_align = "RIGHT" if key == "polymerase_gene_end" else "LEFT"
    scale_label_x = 0.94 if key == "polymerase_gene_end" else 0.06
    bar = line(
        renderer,
        camera,
        collections,
        materials,
        "closeup_scale_" + key,
        [(scale_x_start, 0.065), (scale_x_start + mm / scale, 0.065)],
        detail=True,
        material="scale_grey",
        thickness=8.0,
    )
    text(
        renderer,
        camera,
        collections,
        materials,
        "closeup_scale_label_" + key,
        f"{nm:g} nm",
        scale_label_x,
        0.125,
        detail_font_px,
        align=scale_align,
        detail=True,
        material="scale_grey",
    )

    output = renderer.DETAIL_PREVIEWS[key].with_name(renderer.DETAIL_PREVIEWS[key].stem + "_closeup.png")
    bpy.context.scene.render.filepath = str(output)
    bpy.ops.render.render(write_still=True)

    endpoints = [bar.matrix_world @ pt.co.xyz for pt in bar.data.splines[0].points]
    measured_mm = (endpoints[1] - endpoints[0]).length
    if not math.isclose(measured_mm, mm, rel_tol=1e-5):
        raise RuntimeError("Incorrect close-up scale bar")

    subjects = [
        obj
        for obj in bpy.data.objects
        if obj.type in {"MESH", "CURVE"}
        and not obj.hide_render
        and not obj.get("presentation_overlay")
        and not obj.get("canonical_beauty_object")
        and not obj.get("presentation_context_copy")
    ]
    projected = renderer._projected_objects_bounds(camera, subjects)
    if (
        projected[0] < 0.09 - 1e-5
        or projected[1] > 0.91 + 1e-5
        or projected[2] < 0.05 - 1e-5
        or projected[3] > 0.88 + 1e-5
    ):
        raise RuntimeError(f"Close-up subject outside reserved frame: {projected}")

    return {
        "camera": camera.name,
        "output": str(output),
        "title": title,
        "caption": caption,
        "subject_projected_bounds": list(projected),
        "ortho_scale_mm": scale,
        "environment": environment,
        "scale_bar": {
            "length_nm": nm,
            "length_mm": mm,
            "measured_mm": measured_mm,
            "fraction_of_width": mm / scale,
            "camera_plane": True,
        },
    }


def refresh_documentation(renderer, closeups: dict) -> None:
    """Export documentation JPEGs via Blender's native image I/O (no Pillow dependency)."""
    mapping = {
        "full_overview": "overview",
        "p53_dna": "p53-dna",
        "nucleosome_loop": "nucleosome-loop",
        "polymerase_gene_end": "transcription-end",
        "ribosome_trna": "translation",
        "actin_product": "actin",
        "cas9_dna": "cas9-dna",
    }
    settings = bpy.context.scene.render.image_settings
    previous = (settings.file_format, settings.color_mode, settings.quality)
    try:
        settings.file_format = "JPEG"
        settings.color_mode = "RGB"
        settings.quality = 95
        for key, filename in mapping.items():
            source = renderer.DETAIL_PREVIEWS[key] if key == "full_overview" else closeups[key]["output"]
            image = bpy.data.images.load(str(source), check_existing=False)
            try:
                # Force pixel buffer load before changing format/path to avoid reloading stale files.
                _ = image.pixels[0]
                image.file_format = "JPEG"
                dest = renderer.ROOT / "docs" / "images" / "canonical" / f"{filename}.jpg"
                dest.parent.mkdir(parents=True, exist_ok=True)
                image.save(filepath=str(dest), quality=95, save_copy=True)
            finally:
                bpy.data.images.remove(image)
    finally:
        settings.file_format, settings.color_mode, settings.quality = previous
