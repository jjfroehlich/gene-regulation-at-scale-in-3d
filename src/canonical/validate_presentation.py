"""Validate saved still and animation scenes in background Blender without saving them.

Run:
    blender --background --factory-startup --python-exit-code 1 \
        --python src/canonical/validate_presentation.py -- --kind all
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import bpy
from bpy_extras.object_utils import world_to_camera_view
from mathutils import Vector

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "src" / "canonical"), str(ROOT / "src" / "animation")]


def load_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def validate_still() -> dict:
    import canonical_scene_renderer as builder

    directory = ROOT / "outputs" / "canonical"
    report = load_json(directory / "gene_expression_surface_scene_report.json")
    bpy.ops.wm.open_mainfile(filepath=str(directory / "gene_expression_surface_style.blend"))

    scene = bpy.context.scene
    assert scene.camera.name == "Camera_canonical_full_overview"
    builder.validate_canonical_report(report)

    scales = []
    for name, row in report["closeup_rendering"].items():
        camera = bpy.data.objects[row["camera"]]
        # Close-up overlays are temporary; their measured lengths are recorded at render time.
        length_mm = row["scale_bar"]["measured_mm"]
        expected_mm = row["scale_bar"]["length_nm"] * report["units"]["nm_to_mm"]
        assert abs(length_mm - expected_mm) < 1e-5, (name, length_mm, expected_mm)
        fraction = length_mm / camera.data.ortho_scale
        assert abs(fraction - row["scale_bar"]["fraction_of_width"]) < 1e-5
        assert 0.15 - 1e-5 <= fraction <= 0.25 + 1e-5, (name, fraction)
        assert row["scale_bar"]["camera_plane"]
        scales.append({"subject": name, "length_mm": length_mm, "width_fraction": fraction})

    return {
        "camera": scene.camera.name,
        "canonical_checks_passed": True,
        "closeup_scale_bars": scales,
    }


def validate_animation(directory: Path) -> dict:
    import build_flythrough_animation as builder
    from dark_presentation import snapshot

    report = load_json(directory / "flythrough_animation_report.json")
    staging_snapshot = directory / "staging" / "baseline_snapshot.json"
    source = load_json(staging_snapshot if staging_snapshot.exists() else directory / "baseline_snapshot.json")
    bpy.ops.wm.open_mainfile(filepath=str(directory / "flythrough_animation.blend"))

    scene = bpy.context.scene
    camera = scene.camera
    assert scene.frame_current == 1 and camera.name == report["camera"]
    assert [scene.frame_start, scene.frame_end] == [report["frame_start"], report["frame_end"]]
    assert scene.frame_end == round(report["duration_seconds"] * report["fps"]) + 1
    assert [scene.render.resolution_x, scene.render.resolution_y] == report["resolution"]
    assert scene.render.engine == "CYCLES" and scene.cycles.samples in {64, 256}
    assert scene.cycles.use_denoising and not scene.render.use_motion_blur
    assert snapshot() == source["molecules"], "Molecular geometry or transforms changed"

    labels = report["individual_asset_label_coverage"]
    assert labels["passed"] and labels["actual_count"] == labels["expected_count"]

    fonts = [obj for obj in bpy.data.objects if obj.type == "FONT"]
    hold_start = round((report["duration_seconds"] - report["actin_hold_seconds"]) * report["fps"]) + 1
    hold_matrix = None
    previous_progress = -1.0
    matrix_error = 0.0
    fov_error = 0.0
    assert len(source["camera_frames"]) == scene.frame_end

    for frame, row in enumerate(source["camera_frames"], 1):
        scene.frame_set(frame)
        bpy.context.view_layer.update()
        matrix = [list(vec) for vec in camera.matrix_world]
        matrix_error = max(
            matrix_error,
            max(abs(a - b) for ra, rb in zip(matrix, row["matrix"]) for a, b in zip(ra, rb)),
        )
        fov_error = max(
            fov_error,
            abs(camera.data.lens / camera.data.sensor_width - row["lens"] / row["sensor"]),
        )
        assert row["labels"] == {obj.name: not obj.hide_render for obj in fonts}, ("Label visibility", frame)
        assert bpy.data.objects["Animation_highlight_DNA_3954bp_path"].hide_render

        progress = camera.constraints["Follow Path"].offset_factor
        assert progress >= previous_progress, ("Path reverses", frame)
        previous_progress = progress

        assert camera.data.dof.aperture_fstop >= 0.99999
        if frame == 1 or frame >= hold_start:
            assert not camera.data.dof.use_dof
        if frame == hold_start:
            hold_matrix = matrix
        if frame >= hold_start:
            assert matrix == hold_matrix, ("Final hold moves", frame)

    assert matrix_error < 1e-6 and fov_error < 1e-6

    canonical_report = load_json(ROOT / "outputs" / "canonical" / "gene_expression_surface_scene_report.json")
    actin_loc = Vector(
        next(asset["location_mm"] for asset in canonical_report["pdb_assets"] if asset["name"] == "Actin protein")
    )
    pointer_row = report["overview_labels"][0]
    pointer_check = builder.camera_pointer_projection_validation(
        bpy.data.objects[pointer_row["pointer"]],
        camera,
        actin_loc,
        1,
        int(pointer_row["end_frame"]),
    )
    assert pointer_check["passed"]

    # Verify visible animation labels stay inside a safe screen margin at storyboard checkpoints.
    checkpoint_frames = sorted({max(1, min(scene.frame_end, int(round(row["frame"])))) for row in report["storyboard"]})
    clipped_labels = []
    for frame in checkpoint_frames:
        scene.frame_set(frame)
        bpy.context.view_layer.update()
        for font_obj in fonts:
            if font_obj.hide_render or not font_obj.name.startswith("Animation_"):
                continue
            if font_obj.name.startswith("Animation_label_scale_"):
                continue
            corners = [world_to_camera_view(scene, camera, font_obj.matrix_world @ Vector(c)) for c in font_obj.bound_box]
            xs = [pt.x for pt in corners]
            ys = [pt.y for pt in corners]
            # Ignore labels that are completely off-screen before the camera arrives or after it passes.
            if max(xs) <= 0.0 or min(xs) >= 1.0 or max(ys) <= 0.0 or min(ys) >= 1.0:
                continue
            if min(xs) < 0.01 or max(xs) > 0.99 or min(ys) < 0.02 or max(ys) > 0.98:
                clipped_labels.append(
                    {
                        "frame": frame,
                        "label": font_obj.name,
                        "x_range": [round(min(xs), 4), round(max(xs), 4)],
                        "y_range": [round(min(ys), 4), round(max(ys), 4)],
                    }
                )
    assert not clipped_labels, f"Clipped animation labels at storyboard checkpoints: {clipped_labels}"

    return {
        "frames": scene.frame_end,
        "camera_matrix_max_error": matrix_error,
        "fov_ratio_max_error": fov_error,
        "geometry_preserved": True,
        "labels_passed": True,
        "checkpoint_label_safe_margin_passed": True,
        "path_progress_passed": True,
        "hold_frames": scene.frame_end - hold_start + 1,
        "pointer": pointer_check,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kind", choices=["all", "still", "animation"], default="all")
    parser.add_argument("--animation-dir", type=Path, default=ROOT / "outputs" / "animation")
    parser.add_argument("--output", type=Path, default=ROOT / "outputs" / "validation" / "presentation.json")
    cli_args = sys.argv[sys.argv.index("--") + 1 :] if "--" in sys.argv else []
    args = parser.parse_args(cli_args)

    result: dict = {}
    if args.kind in ("all", "still"):
        result["still"] = validate_still()
    if args.kind in ("all", "animation"):
        result["animation"] = validate_animation(args.animation_dir.resolve())

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(f"PRESENTATION_VALIDATION_PASSED {args.output}")


if __name__ == "__main__":
    main()
