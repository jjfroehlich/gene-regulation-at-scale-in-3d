"""Dark presentation of the saved flythrough, preserving its evaluated camera route."""

from __future__ import annotations

import array
import hashlib
import json
import math
import sys
from pathlib import Path

import bpy
from mathutils import Quaternion, Vector

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT / "src" / "canonical") not in sys.path:
    sys.path.insert(0, str(ROOT / "src" / "canonical"))

import canonical_scene_renderer as canonical  # noqa: E402

IGNORED_SNAPSHOT_COLLECTIONS = {
    "Beauty",
    "Labels",
    "Scale bars",
    "Detail context",
    "Dark presentation",
}


def curves(action) -> list:
    """Return all F-curves for an Action (supporting Blender 4.x/5.x layered actions)."""
    result = list(getattr(action, "fcurves", []))
    for layer in getattr(action, "layers", []):
        for strip in layer.strips:
            for slot in action.slots:
                channelbag = strip.channelbag(slot)
                if channelbag:
                    result.extend(channelbag.fcurves)
    return result


def snapshot() -> dict:
    """Hash all molecular mesh/curve/empty geometry and transforms for invariance checks."""
    data = {}
    for obj in bpy.data.objects:
        if obj.type not in {"MESH", "CURVE", "EMPTY"}:
            continue
        if any(
            col.name in IGNORED_SNAPSHOT_COLLECTIONS or col.name.startswith("Animation")
            for col in obj.users_collection
        ):
            continue
        digest = hashlib.sha256()
        if obj.type == "MESH":
            for sequence, attr, count, kind in [
                (obj.data.vertices, "co", 3, "f"),
                (obj.data.loops, "vertex_index", 1, "i"),
                (obj.data.polygons, "loop_total", 1, "i"),
            ]:
                buf = array.array(kind, [0]) * (len(sequence) * count)
                sequence.foreach_get(attr, buf)
                digest.update(buf.tobytes())
        elif obj.type == "CURVE":
            spline_repr = [
                (
                    spline.type,
                    [tuple(pt.co) for pt in spline.points],
                    [(tuple(pt.co), tuple(pt.handle_left), tuple(pt.handle_right)) for pt in spline.bezier_points],
                )
                for spline in obj.data.splines
            ]
            digest.update(repr(spline_repr).encode())
        data[obj.name] = {
            "matrix": [list(row) for row in obj.matrix_world],
            "hash": digest.hexdigest(),
        }
    return data


def smooth(value: float) -> float:
    clamped = max(0.0, min(1.0, value))
    return clamped * clamped * (3.0 - 2.0 * clamped)


def presentation_seconds(story: float) -> float:
    """Keep 66 seconds; smoothly redistribute two seconds from the ribosome pass."""
    if story <= 46.0:
        return story + 2.0 * smooth(story / 46.0)
    if story < 54.0:
        return story + 2.0 * (1.0 - smooth((story - 46.0) / 8.0))
    return story


def source_seconds(presentation: float) -> float:
    low, high = 0.0, 66.0
    for _ in range(52):
        mid = (low + high) / 2.0
        if presentation_seconds(mid) < presentation:
            low = mid
        else:
            high = mid
    return (low + high) / 2.0


def look_at(obj, point: Vector) -> None:
    obj.rotation_euler = (point - obj.location).to_track_quat("-Z", "Y").to_euler()


def configure(profile: str, width: int, height: int) -> str:
    settings = canonical.configure_canonical_beauty_render()
    scene = bpy.context.scene
    assert scene.render.engine == "CYCLES", "Cycles is required for the approved treatment"
    scene.render.resolution_x = width
    scene.render.resolution_y = height
    scene.render.resolution_percentage = 100
    scene.cycles.samples = {"smoke": 16, "review": 64, "final": 64}[profile]
    scene.cycles.adaptive_threshold = 0.035
    scene.cycles.use_denoising = True
    scene.cycles.seed = 73
    scene.cycles.use_animated_seed = False
    scene.render.use_motion_blur = False
    scene.render.use_persistent_data = True
    scene.render.image_settings.file_format = "PNG"
    scene.render.image_settings.color_mode = "RGB"
    scene.render.image_settings.color_depth = "8"
    scene.view_settings.exposure = 0.46
    scene.render.use_compositing = False
    scene.render.use_sequencer = False
    return settings["cycles"]["device_backend"]


def build(args) -> None:
    """Apply dark presentation to a saved baseline blend (legacy two-stage entry point)."""
    bpy.ops.wm.open_mainfile(filepath=str(args.baseline_blend))
    old_report = json.loads(Path(args.baseline_report).read_text(encoding="utf-8"))
    apply_in_memory(args, old_report)


def apply_in_memory(args, old_report: dict) -> None:
    """Apply dark presentation, retiming, AO shading, and validation directly in the active Blender session."""
    args.output_dir = args.output_dir.resolve()
    import build_flythrough_animation as original

    scene = bpy.context.scene
    cam = scene.camera
    target = bpy.data.objects["Animation_Flythrough_Target"]

    source_fps = scene.render.fps / scene.render.fps_base
    source_duration = (scene.frame_end - 1) / source_fps
    duration = args.duration_seconds
    fps = args.fps
    end_frame = round(duration * fps) + 1

    scene.frame_set(round(27 * source_fps) + 1)
    bpy.context.view_layer.update()
    ref_width = (
        (cam.matrix_world.translation - target.matrix_world.translation).length
        * cam.data.sensor_width
        / cam.data.lens
    )

    baseline = []
    fonts = [obj for obj in bpy.data.objects if obj.type == "FONT"]
    for frame in range(1, end_frame + 1):
        source_frame = 1.0 + source_seconds((frame - 1) / (duration * fps) * 66.0) * source_fps
        scene.frame_set(math.floor(source_frame), subframe=source_frame - math.floor(source_frame))
        bpy.context.view_layer.update()
        baseline.append(
            {
                "source_frame": source_frame,
                "offset_factor": cam.constraints["Follow Path"].offset_factor,
                "target_local": list(target.location),
                "matrix": [list(row) for row in cam.matrix_world],
                "lens": cam.data.lens,
                "sensor": cam.data.sensor_width,
                "target": list(target.matrix_world.translation),
                "labels": {obj.name: not obj.hide_render for obj in fonts},
            }
        )

    scene.frame_set(1)
    geometry_snapshot = snapshot()

    # Sample original channels at the same monotonic time map as the camera audit.
    # Baking at output frames preserves the evaluated route even across smooth retiming.
    for action in bpy.data.actions:
        for fcurve in curves(action):
            values = [fcurve.evaluate(row["source_frame"]) for row in baseline]
            if action == cam.animation_data.action and fcurve.data_path.endswith("offset_factor"):
                values = [row["offset_factor"] for row in baseline]
            if action == target.animation_data.action and fcurve.data_path == "location":
                values = [row["target_local"][fcurve.array_index] for row in baseline]
            if action == cam.data.animation_data.action and fcurve.data_path == "lens":
                values = [row["lens"] for row in baseline]
            fcurve.keyframe_points.clear()
            fcurve.keyframe_points.add(end_frame)
            fcurve.keyframe_points.foreach_set(
                "co", [val for idx, value in enumerate(values, 1) for val in (idx, value)]
            )
            for keyframe in fcurve.keyframe_points:
                keyframe.interpolation = "LINEAR"
            fcurve.update()

    scene.render.fps = fps
    scene.render.fps_base = 1
    scene.frame_start = 1
    scene.frame_end = end_frame

    # Confirm timing alone before touching the optical gate or presentation.
    matrix_error = 0.0
    label_errors = []
    for frame, row in enumerate(baseline, 1):
        scene.frame_set(frame)
        bpy.context.view_layer.update()
        matrix_error = max(
            matrix_error,
            max(abs(a - b) for ra, rb in zip(row["matrix"], cam.matrix_world) for a, b in zip(ra, rb)),
        )
        if row["labels"] != {obj.name: not obj.hide_render for obj in fonts}:
            label_errors.append(frame)
    assert matrix_error < 1e-6, (matrix_error, "Retiming changed the camera route")
    assert not label_errors, label_errors

    for obj in bpy.data.objects:
        if obj.type == "LIGHT" or any(col.name == "Animation Atmosphere" for col in obj.users_collection):
            obj.hide_render = True

    blue_centerline = bpy.data.objects.get("Animation_highlight_DNA_3954bp_path")
    if blue_centerline:
        blue_centerline.hide_render = True
        blue_centerline.hide_viewport = True

    dark_mrna_colors = {
        "olive": (0.14, 0.56, 0.50, 1.0),
        "mrna_5utr": (0.14, 0.56, 0.50, 1.0),
        "orange": (0.84, 0.42, 0.14, 1.0),
        "mrna_cds": (0.84, 0.42, 0.14, 1.0),
        "yellow_olive": (0.74, 0.60, 0.22, 1.0),
        "mrna_3utr": (0.74, 0.60, 0.22, 1.0),
    }

    def dark_surface_color(obj_name: str, src_mat_name: str, current_color):
        base_mat = src_mat_name.split(".")[0]
        if base_mat in canonical.Canonical_MATERIAL_COLORS:
            return canonical.Canonical_MATERIAL_COLORS[base_mat]
        return tuple(current_color)

    # Shared camera-relative atmospheric depth haze node group (0 during wide overview, active during close-up flight)
    haze_group = bpy.data.node_groups.get("Cinema_Depth_Haze")
    if haze_group is not None:
        bpy.data.node_groups.remove(haze_group)
    haze_group = bpy.data.node_groups.new("Cinema_Depth_Haze", "ShaderNodeTree")
    haze_group.interface.new_socket(name="Shader", in_out="INPUT", socket_type="NodeSocketShader")
    haze_group.interface.new_socket(name="Shader", in_out="OUTPUT", socket_type="NodeSocketShader")
    hg_in = haze_group.nodes.new("NodeGroupInput")
    hg_out = haze_group.nodes.new("NodeGroupOutput")
    hg_cd = haze_group.nodes.new("ShaderNodeCameraData")
    hg_start = haze_group.nodes.new("ShaderNodeValue")
    hg_start.name = "Fog_Start"
    hg_start.outputs[0].default_value = 30.0
    hg_end = haze_group.nodes.new("ShaderNodeValue")
    hg_end.name = "Fog_End"
    hg_end.outputs[0].default_value = 120.0
    hg_max = haze_group.nodes.new("ShaderNodeValue")
    hg_max.name = "Fog_Max"
    hg_max.outputs[0].default_value = 0.0
    hg_mr = haze_group.nodes.new("ShaderNodeMapRange")
    hg_mr.clamp = True
    hg_mr.interpolation_type = "SMOOTHSTEP"
    hg_mr.inputs["To Min"].default_value = 0.0
    haze_group.links.new(hg_cd.outputs["View Z Depth"], hg_mr.inputs["Value"])
    haze_group.links.new(hg_start.outputs[0], hg_mr.inputs["From Min"])
    haze_group.links.new(hg_end.outputs[0], hg_mr.inputs["From Max"])
    haze_group.links.new(hg_max.outputs[0], hg_mr.inputs["To Max"])
    hg_emit = haze_group.nodes.new("ShaderNodeEmission")
    hg_emit.inputs["Color"].default_value = canonical.shared_palette.hex_to_linear("#1b283a")
    hg_emit.inputs["Strength"].default_value = 1.0
    hg_mix = haze_group.nodes.new("ShaderNodeMixShader")
    haze_group.links.new(hg_mr.outputs["Result"], hg_mix.inputs["Fac"])
    haze_group.links.new(hg_in.outputs["Shader"], hg_mix.inputs[1])
    haze_group.links.new(hg_emit.outputs["Emission"], hg_mix.inputs[2])
    haze_group.links.new(hg_mix.outputs["Shader"], hg_out.inputs["Shader"])

    copied_materials = {}
    for obj in bpy.data.objects:
        if obj.type != "MESH" or ("surface" not in obj.name and not obj.name.startswith("actin mRNA")):
            continue
        for slot in obj.material_slots:
            src_mat = slot.material
            if src_mat is None:
                continue
            cache_key = (
                src_mat.name,
                "actin" if ("actin" in obj.name.lower() or src_mat.name.split(".")[0] in {"protein_product_coral", "actin_blue"})
                else "protein" if "protein" in obj.name
                else "dna" if obj.name.startswith("DNA B-form")
                else "mrna" if obj.name.startswith("actin mRNA")
                else "nucleic",
            )
            if cache_key not in copied_materials:
                mat = src_mat.copy()
                mat.animation_data_clear()
                if mat.node_tree:
                    mat.node_tree.animation_data_clear()
                bsdf = mat.node_tree.nodes.get("Principled BSDF") if mat.use_nodes else None
                out_mat = mat.node_tree.nodes.get("Material Output") if mat.use_nodes else None
                if bsdf:
                    target_color = dark_surface_color(obj.name, src_mat.name, bsdf.inputs["Base Color"].default_value)
                    bsdf.inputs["Base Color"].default_value = target_color
                    canonical.wire_cavity_ao(mat.node_tree, bsdf, target_color, strength=0.62, distance=0.68)
                    bsdf.inputs["Roughness"].default_value = 0.36
                    bsdf.inputs["Metallic"].default_value = 0.0
                    bsdf.inputs["Emission Strength"].default_value = 0.0
                    canonical.set_bsdf_input(bsdf, ("Coat Weight", "Coat"), 0.16)
                    canonical.set_bsdf_input(bsdf, ("Coat Roughness",), 0.32)
                    canonical.set_bsdf_input(bsdf, ("Subsurface Weight",), 0.10)
                    canonical.set_bsdf_input(bsdf, ("Subsurface Scale",), 0.16)
                    if out_mat:
                        hg_node = mat.node_tree.nodes.new("ShaderNodeGroup")
                        hg_node.node_tree = haze_group
                        mat.node_tree.links.new(bsdf.outputs["BSDF"], hg_node.inputs["Shader"])
                        mat.node_tree.links.new(hg_node.outputs["Shader"], out_mat.inputs["Surface"])
                copied_materials[cache_key] = mat
            slot.material = copied_materials[cache_key]

    scene.world = scene.world.copy()
    nodes = scene.world.node_tree.nodes
    links = scene.world.node_tree.links
    nodes.clear()
    out_node = nodes.new("ShaderNodeOutputWorld")
    ambient = nodes.new("ShaderNodeBackground")
    ambient.inputs["Color"].default_value = (0.88, 0.93, 1.0, 1.0)
    ambient.inputs["Strength"].default_value = 0.08
    tc_w = nodes.new("ShaderNodeTexCoord")
    dist_w = nodes.new("ShaderNodeVectorMath")
    dist_w.operation = "DISTANCE"
    dist_w.inputs[1].default_value = (0.5, 0.5, 0.0)
    links.new(tc_w.outputs["Window"], dist_w.inputs[0])
    mr_w = nodes.new("ShaderNodeMapRange")
    mr_w.interpolation_type = "SMOOTHSTEP"
    mr_w.inputs["From Min"].default_value = 0.02
    mr_w.inputs["From Max"].default_value = 0.78
    mr_w.inputs["To Min"].default_value = 0.0
    mr_w.inputs["To Max"].default_value = 1.0
    links.new(dist_w.outputs["Value"], mr_w.inputs["Value"])
    vig_mix = nodes.new("ShaderNodeMix")
    vig_mix.data_type = "RGBA"
    vig_mix.inputs["A"].default_value = canonical.shared_palette.hex_to_linear("#263447")
    vig_mix.inputs["B"].default_value = canonical.shared_palette.hex_to_linear("#0c121b")
    links.new(mr_w.outputs["Result"], vig_mix.inputs["Factor"])
    bg = nodes.new("ShaderNodeBackground")
    bg.inputs["Strength"].default_value = 1.0
    links.new(vig_mix.outputs["Result"], bg.inputs["Color"])
    ray = nodes.new("ShaderNodeLightPath")
    mix = nodes.new("ShaderNodeMixShader")
    links.new(ray.outputs["Is Camera Ray"], mix.inputs[0])
    links.new(ambient.outputs[0], mix.inputs[1])
    links.new(bg.outputs[0], mix.inputs[2])
    links.new(mix.outputs[0], out_node.inputs["Surface"])

    dark_collection = bpy.data.collections.new("Dark presentation")
    scene.collection.children.link(dark_collection)
    lights = []
    light_specs = [
        ("Key", 3300, 0.42, (1.0, 0.94, 0.85), (-0.95, 0.75, 0.35)),
        ("Fill", 340, 1.15, (0.74, 0.86, 1.0), (1.10, -0.25, 0.60)),
        ("Rim", 7200, 0.65, (0.68, 0.86, 1.0), (0.60, 0.65, -0.90)),
    ]
    for name, energy, size, color, offset in light_specs:
        light_data = bpy.data.lights.new("Dark " + name, "AREA")
        light_data.shape = "DISK"
        light_data.color = color
        light_obj = bpy.data.objects.new("Dark " + name, light_data)
        dark_collection.objects.link(light_obj)
        lights.append((light_obj, energy, size, Vector(offset)))

    focus_windows = [
        (11.7, 13.2, 14.7, "p53"),
        (16.5, 18.0, 19.5, "Nucleosome"),
        (25.0, 27.0, 29.5, "RNA polymerase II"),
        (47.0, 50.5, 54.0, "Ribosome"),
    ]
    centers = {}
    for _, _, _, name in focus_windows:
        matching = [
            obj
            for obj in bpy.data.objects
            if name.lower() in obj.name.lower() and obj.type == "MESH" and "surface protein" in obj.name
        ]
        corners = [obj.matrix_world @ Vector(corner) for obj in matching for corner in obj.bound_box]
        assert corners, name
        centers[name] = Vector(
            tuple((min(pt[axis] for pt in corners) + max(pt[axis] for pt in corners)) / 2.0 for axis in range(3))
        )

    cam.data.dof.focus_object = None
    cam.data.sensor_width = baseline[0]["sensor"] * 10.0

    # Replace only optical channels; leave camera, path and look-target actions intact.
    for action in [cam.data.animation_data.action] if cam.data.animation_data else []:
        for fcurve in curves(action):
            if fcurve.data_path == "lens":
                for keyframe in fcurve.keyframe_points:
                    keyframe.co.y *= 10.0
                    keyframe.handle_left.y *= 10.0
                    keyframe.handle_right.y *= 10.0

    focus_rows = []
    for frame, row in enumerate(baseline, 1):
        scene.frame_set(frame)
        bpy.context.view_layer.update()
        story = (row["source_frame"] - 1.0) / source_fps
        quat = cam.matrix_world.to_quaternion()
        anchor = target.matrix_world.translation.copy()
        view_width = (cam.matrix_world.translation - anchor).length * row["sensor"] / row["lens"]
        span = max(8.0, min(240.0, 20.0 * view_width / ref_width))

        weight = 0.0
        focus_point = anchor.copy()
        sweep = 0.0
        for start_s, mid_s, end_s, name in focus_windows:
            if start_s <= story <= end_s:
                if story <= mid_s:
                    weight = smooth((story - start_s) / (mid_s - start_s))
                else:
                    weight = 1.0 - smooth((story - mid_s) / (end_s - mid_s))
                focus_point = anchor.lerp(centers[name], weight)
                # Return to neutral after each passage; no abrupt light reset.
                sweep = math.radians(10.0) * math.sin(2.0 * math.pi * (story - start_s) / (end_s - start_s)) * weight

        use_dof = 8.0 <= story < 57.0
        cam.data.dof.use_dof = use_dof
        cam.data.dof.aperture_fstop = 2.6 - 1.1 * weight
        focus_d = max(
            0.1, (cam.matrix_world.translation - focus_point).dot(quat @ Vector((0, 0, 1)))
        )
        cam.data.dof.focus_distance = focus_d
        for prop in ("use_dof", "aperture_fstop", "focus_distance"):
            cam.data.dof.keyframe_insert(data_path=prop)

        # Smoothly enable camera-relative atmospheric depth haze during close-up flight (0 on wide overview)
        if story < 7.0 or story > 60.0:
            haze_w = 0.0
        elif story < 9.0:
            haze_w = smooth((story - 7.0) / 2.0)
        elif story > 58.0:
            haze_w = 1.0 - smooth((story - 58.0) / 2.0)
        else:
            haze_w = 1.0
        hg_start.outputs[0].default_value = focus_d + 0.22 * span
        hg_end.outputs[0].default_value = focus_d + 2.8 * span
        hg_max.outputs[0].default_value = 0.70 * haze_w
        for node_v in (hg_start, hg_end, hg_max):
            node_v.outputs[0].keyframe_insert(data_path="default_value")

        for light_obj, energy, size, offset in lights:
            delta = Quaternion((0, 1, 0), sweep) @ offset if light_obj == lights[0][0] else offset
            light_obj.location = anchor + quat @ (delta * span)
            look_at(light_obj, anchor)
            light_obj.data.energy = energy * (span / 20.0) ** 2
            light_obj.data.size = size * span
            for prop in ("location", "rotation_euler"):
                light_obj.keyframe_insert(data_path=prop)
            for prop in ("energy", "size"):
                light_obj.data.keyframe_insert(data_path=prop)

        focus_rows.append(
            {
                "frame": frame,
                "story_seconds": story,
                "focus_weight": weight,
                "light_span": span,
                "dof": use_dof,
                "sweep_degrees": math.degrees(sweep),
                "aperture_fstop": cam.data.dof.aperture_fstop,
            }
        )

    fov_error = 0.0
    for frame, row in enumerate(baseline, 1):
        scene.frame_set(frame)
        bpy.context.view_layer.update()
        matrix_error = max(
            matrix_error,
            max(abs(a - b) for ra, rb in zip(row["matrix"], cam.matrix_world) for a, b in zip(ra, rb)),
        )
        fov_error = max(
            fov_error,
            abs(cam.data.lens / cam.data.sensor_width - row["lens"] / row["sensor"]),
        )
        assert blue_centerline is None or blue_centerline.hide_render
    assert matrix_error < 1e-6 and fov_error < 1e-6, (matrix_error, fov_error)

    scene.frame_set(1)
    assert snapshot() == geometry_snapshot, "Molecular geometry changed"

    backend = configure("final", args.resolution_x, args.resolution_y)
    continuity = original.camera_motion_continuity(
        cam, target, 1, end_frame, duration, fps, moving_end_frame=round(62 / 66 * duration * fps) + 1
    )
    assert not continuity["failures"], continuity

    def retime(value):
        if isinstance(value, list):
            return [retime(item) for item in value]
        if isinstance(value, dict):
            remapped = {}
            for key, item in value.items():
                if key in {"frame", "start_frame", "end_frame"} and isinstance(item, (int, float)):
                    remapped[key] = 1.0 + presentation_seconds((item - 1.0) / source_fps) / 66.0 * duration * fps
                elif key == "timeline_seconds" and isinstance(item, (int, float)):
                    remapped[key] = presentation_seconds(item) / 66.0 * duration
                else:
                    remapped[key] = retime(item)
            return remapped
        return value

    report = retime(dict(old_report))
    pointer_row = report["overview_labels"][0]
    canonical_report = json.loads(
        (ROOT / "outputs" / "canonical" / "gene_expression_surface_scene_report.json").read_text(encoding="utf-8")
    )
    actin_loc = Vector(
        next(asset["location_mm"] for asset in canonical_report["pdb_assets"] if asset["name"] == "Actin protein")
    )
    pointer_check = original.camera_pointer_projection_validation(
        bpy.data.objects[pointer_row["pointer"]], cam, actin_loc, 1, int(pointer_row["end_frame"])
    )
    assert pointer_check["passed"], pointer_check

    report["overview_actin_pointer_validation"] = pointer_check
    report.update(
        duration_seconds=duration,
        fps=fps,
        frame_start=1,
        frame_end=end_frame,
        actin_hold_seconds=4 * duration / 66,
        rendered=False,
        rendered_frames=0,
        resolution=[args.resolution_x, args.resolution_y],
        camera_motion_continuity=continuity,
    )
    report["dark_treatment"] = {
        "backend": backend,
        "camera_matrix_max_error": matrix_error,
        "fov_ratio_max_error": fov_error,
        "label_timing_errors": label_errors,
        "geometry_preserved": True,
        "molecular_objects": len(geometry_snapshot),
        "source_duration": source_duration,
        "speed_multiplier": source_duration / duration,
        "dna_centerline_hidden": True,
        "frame_settings": focus_rows,
        "world_strength": 0.09,
        "roughness": 0.44,
        "exposure": 0.25,
        "optical_gate_scale": 10,
        "timing_map": {
            "kind": "smooth monotonic redistribution",
            "source_ribosome_seconds": [46, 54],
            "delivery_ribosome_seconds": [48 * duration / 66, 54 * duration / 66],
            "final_hold_seconds": 4 * duration / 66,
            "route_sampling": "Original animation channels evaluated at mapped source times, baked at every output frame",
        },
    }
    report["lighting_objects"] = [light_obj.name for light_obj, _, _, _ in lights]
    report["atmosphere_density"] = 0
    report["compositor_nodes"] = []
    report["render_profile"] = "final"
    report["smoke_test"] = False

    args.output_dir.mkdir(parents=True, exist_ok=True)
    output_blend = args.output_dir / "flythrough_animation.blend"
    report["experiment_blend"] = str(output_blend)
    report["mp4"] = str(args.output_dir / "flythrough_animation_720p.mp4")
    report["frames_dir"] = str(args.output_dir / "frames")

    scene.frame_set(1)
    scene.render.filepath = str(args.output_dir / "frames" / "frame_")
    bpy.context.preferences.filepaths.save_version = 0
    bpy.ops.wm.save_as_mainfile(filepath=str(output_blend))
    (args.output_dir / "baseline_snapshot.json").write_text(
        json.dumps({"molecules": geometry_snapshot, "camera_frames": baseline, "source_report": old_report}, indent=2),
        encoding="utf-8",
    )
    (args.output_dir / "flythrough_animation_report.json").write_text(
        json.dumps(report, indent=2), encoding="utf-8"
    )
    print(f"DARK_BUILD_VALIDATED {output_blend}", flush=True)


def render(args) -> None:
    bpy.ops.wm.open_mainfile(filepath=str(args.render_staged))
    scene = bpy.context.scene
    configure(args.render_profile, args.resolution_x, args.resolution_y)
    directory = args.frames_dir.resolve()
    directory.mkdir(parents=True, exist_ok=True)
    report = json.loads((args.render_staged.parent / "flythrough_animation_report.json").read_text(encoding="utf-8"))

    if args.finalize_staged:
        for obj in bpy.data.objects:
            if (obj.type == "LIGHT" and obj.hide_render) or any(
                col.name == "Animation Atmosphere" for col in obj.users_collection
            ):
                obj.hide_viewport = True
        scene.frame_set(1)
        scene.render.filepath = str(directory / "frame_")
        bpy.context.preferences.filepaths.save_version = 0
        bpy.ops.wm.save_as_mainfile(filepath=str(args.render_staged.resolve()))
        assert scene.camera.name == report["camera"] and scene.frame_current == 1
        print("FINAL_SCENE_VERIFIED", flush=True)
        return

    frames = range(scene.frame_start, scene.frame_end + 1)
    if args.checkpoints:
        frames = sorted({int(round(row["frame"])) for row in report["storyboard"]})
    if args.sample_check:
        frames = [
            round(presentation_seconds(t) / 66.0 * report["duration_seconds"] * scene.render.fps) + 1
            for t in (13.2, 18.0, 27.0, 50.5)
        ]

    for frame in frames:
        path = directory / f"frame_{frame:04d}.png"
        if path.exists() and path.stat().st_size > 1000:
            with path.open("rb") as stream:
                stream.seek(-12, 2)
                if stream.read() == b"\x00\x00\x00\x00IEND\xaeB`\x82":
                    continue
        scene.frame_set(frame)
        scene.render.filepath = str(path)
        bpy.ops.render.render(write_still=True)

    print(f"DARK_RENDER_COMPLETE {directory}", flush=True)
