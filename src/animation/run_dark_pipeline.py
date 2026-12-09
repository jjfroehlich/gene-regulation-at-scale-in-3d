"""Staged, resumable delivery for the existing flythrough runner (standard library only)."""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
SRC_DIR = SCRIPT_DIR.parent
for _p in (str(SCRIPT_DIR), str(SRC_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import common  # noqa: E402
import flythrough_gallery  # noqa: E402

ROOT = common.REPO_ROOT
BASE = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "animation"
STAGE = OUT / "staging"
ROLLBACK = OUT / "rollback" / "before_dark"
BUILDER = Path(__file__).with_name("build_flythrough_animation.py")
DARK = Path(__file__).with_name("dark_presentation.py")


def digest(path: Path) -> str:
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def run(command: list) -> None:
    print("RUN " + str(command[0]), flush=True)
    subprocess.run(list(map(str, command)), cwd=ROOT, check=True)


def protect() -> dict[str, str]:
    protected_paths = (
        ROOT / "outputs" / "canonical" / "gene_expression_surface_style.blend",
        ROOT / "outputs" / "canonical" / "gene_expression_surface_scene_report.json",
    )
    return {str(path): digest(path) for path in protected_paths}


def preserve(args) -> None:
    """Keep the original route when present; bootstrap it without reusing a treated film."""
    names = ("flythrough_animation.blend", "flythrough_animation_report.json")
    if all((ROLLBACK / name).is_file() for name in names):
        return

    canonical_blend = ROOT / "outputs" / "canonical" / "gene_expression_surface_style.blend"
    canonical_report = ROOT / "outputs" / "canonical" / "gene_expression_surface_scene_report.json"
    if not canonical_blend.is_file() or not canonical_report.is_file():
        run(
            [
                args.blender_exe,
                "--background",
                "--factory-startup",
                "--python-exit-code",
                "1",
                "--python",
                ROOT / "src" / "canonical" / "canonical_scene_renderer.py",
            ]
        )

    build_dir = ROLLBACK.parent / "baseline_build"
    blender(
        args,
        [
            "--build-baseline",
            "--source-blend",
            canonical_blend,
            "--source-report",
            canonical_report,
            "--output-dir",
            build_dir,
            "--duration-seconds",
            66,
            "--fps",
            24,
            "--skip-video-render",
        ],
    )
    report = json.loads((build_dir / names[1]).read_text(encoding="utf-8"))
    assert report["duration_seconds"] == 66 and report["frame_end"] == 1585
    assert not report.get("dark_treatment"), "Baseline must be the original untreated route"
    assert not report["camera_motion_continuity"]["failures"]

    ROLLBACK.mkdir(parents=True, exist_ok=True)
    for name in names:
        source = build_dir / name
        pending = ROLLBACK / (name + ".pending")
        shutil.copy2(source, pending)
        assert digest(source) == digest(pending)
        pending.replace(ROLLBACK / name)
    print(f"ORIGINAL_CAMERA_BASELINE_READY {ROLLBACK}", flush=True)


def signature(duration: float, fps: int, width: int = 1280, height: int = 720) -> str:
    canonical_blend = ROOT / "outputs" / "canonical" / "gene_expression_surface_style.blend"
    canonical_report = ROOT / "outputs" / "canonical" / "gene_expression_surface_scene_report.json"
    payload = {
        "canonical_blend": digest(canonical_blend),
        "canonical_report": digest(canonical_report),
        "builder": digest(BUILDER),
        "treatment": digest(DARK),
        "duration": float(duration),
        "fps": int(fps),
        "resolution": [int(width), int(height)],
        "mode": "single_pass_dark",
    }
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()


def blender(args, extra: list) -> None:
    run(
        [
            args.blender_exe,
            "--background",
            "--factory-startup",
            "--python-exit-code",
            "1",
            "--python",
            BUILDER,
            "--",
            *extra,
        ]
    )


def prepare(args) -> str:
    canonical_blend = ROOT / "outputs" / "canonical" / "gene_expression_surface_style.blend"
    canonical_report = ROOT / "outputs" / "canonical" / "gene_expression_surface_scene_report.json"
    if not canonical_blend.is_file() or not canonical_report.is_file():
        run(
            [
                args.blender_exe,
                "--background",
                "--factory-startup",
                "--python-exit-code",
                "1",
                "--python",
                ROOT / "src" / "canonical" / "canonical_scene_renderer.py",
            ]
        )
    sig = signature(args.duration_seconds, args.fps, args.resolution_x, args.resolution_y)
    stamp = STAGE / "generation.json"
    old = json.loads(stamp.read_text(encoding="utf-8")) if stamp.exists() else {}
    if old.get("signature") != sig:
        if STAGE.exists():
            archive = OUT / ("staging_previous_" + old.get("signature", digest(DARK))[:12])
            counter = 1
            while archive.exists():
                archive = OUT / f"staging_previous_{sig[:12]}_{counter}"
                counter += 1
            assert STAGE.resolve().parent == OUT.resolve() and archive.resolve().parent == OUT.resolve()
            STAGE.rename(archive)
        STAGE.mkdir(parents=True, exist_ok=True)
        blender(
            args,
            [
                "--single-pass-dark",
                "--source-blend",
                canonical_blend,
                "--source-report",
                canonical_report,
                "--duration-seconds",
                args.duration_seconds,
                "--fps",
                args.fps,
                "--resolution-x",
                args.resolution_x,
                "--resolution-y",
                args.resolution_y,
                "--output-dir",
                STAGE,
                "--skip-video-render",
            ],
        )
        stamp.write_text(json.dumps({"signature": sig, "protected": protect()}, indent=2), encoding="utf-8")
    return sig


def render(args, profile: str, checkpoints: bool = False, sample: bool = False) -> None:
    width, height = (
        (640, 360)
        if profile == "smoke"
        else (1280, 720)
        if profile == "review"
        else (args.resolution_x, args.resolution_y)
    )
    if sample:
        width, height = args.resolution_x, args.resolution_y
    folder_name = (
        "checkpoints"
        if checkpoints
        else f"sample_{profile}"
        if sample
        else "frames_review"
        if profile == "review"
        else "frames"
    )
    extra = [
        "--render-staged",
        STAGE / "flythrough_animation.blend",
        "--render-profile",
        profile,
        "--resolution-x",
        width,
        "--resolution-y",
        height,
        "--frames-dir",
        STAGE / folder_name,
    ]
    if checkpoints:
        extra.append("--checkpoints")
    if sample:
        extra.append("--sample-check")
    blender(args, extra)


def probe(args, path: Path) -> dict:
    raw = subprocess.check_output(
        [args.ffprobe_exe, "-v", "error", "-count_frames", "-show_streams", "-of", "json", str(path)]
    )
    data = json.loads(raw)
    stream = next(item for item in data["streams"] if item["codec_type"] == "video")
    return {
        key: stream.get(key)
        for key in ("width", "height", "duration", "nb_read_frames", "r_frame_rate", "codec_name")
    }


def encode(args, profile: str) -> dict:
    report = json.loads((STAGE / "flythrough_animation_report.json").read_text(encoding="utf-8"))
    directory = STAGE / ("frames_review" if profile == "review" else "frames")
    video = STAGE / ("flythrough_animation_review.mp4" if profile == "review" else "flythrough_animation_720p.mp4")
    count = report["frame_end"] - report["frame_start"] + 1
    assert len(list(directory.glob("frame_*.png"))) == count
    run(
        [
            args.ffmpeg_exe,
            "-hide_banner",
            "-loglevel",
            "error",
            "-y",
            "-framerate",
            args.fps,
            "-start_number",
            1,
            "-i",
            directory / "frame_%04d.png",
            "-frames:v",
            count,
            "-c:v",
            "libx264",
            "-pix_fmt",
            "yuv420p",
            "-crf",
            19,
            "-movflags",
            "+faststart",
            video,
        ]
    )
    info = probe(args, video)
    assert int(info["nb_read_frames"]) == count
    assert info["r_frame_rate"] == f"{args.fps}/1"
    assert abs(float(info["duration"]) - count / args.fps) < 0.01
    expected_res = [args.resolution_x, args.resolution_y]
    assert [info["width"], info["height"]] == expected_res
    (STAGE / f"{profile}_video_validation.json").write_text(json.dumps(info, indent=2), encoding="utf-8")
    return info


def gallery(target_dir: Path | None = None, *, sync_docs: bool = False) -> None:
    """Regenerate the interactive chapter-jump HTML5 player from the report."""
    directory = target_dir or STAGE
    report = json.loads((directory / "flythrough_animation_report.json").read_text(encoding="utf-8"))
    docs_dir = ROOT / "docs" if sync_docs else None
    flythrough_gallery.write_gallery_pages(report, local_dir=directory, docs_dir=docs_dir)
    if sync_docs:
        source_mp4 = directory / "flythrough_animation_720p.mp4"
        if not source_mp4.is_file():
            source_mp4 = directory / "flythrough_animation_review.mp4"
        if source_mp4.is_file():
            media_dir = ROOT / "docs" / "media"
            media_dir.mkdir(parents=True, exist_ok=True)
            dest = media_dir / "flythrough.mp4"
            tmp = dest.with_suffix(".pending.mp4")
            shutil.copy2(source_mp4, tmp)
            tmp.replace(dest)


def deliver(args) -> None:
    report = json.loads((STAGE / "flythrough_animation_report.json").read_text(encoding="utf-8"))
    final_mp4 = STAGE / "flythrough_animation_720p.mp4"
    review_mp4 = STAGE / "flythrough_animation_review.mp4"
    if not final_mp4.is_file() and review_mp4.is_file():
        shutil.copy2(review_mp4, final_mp4)
        review_val = STAGE / "review_video_validation.json"
        if review_val.is_file() and not (STAGE / "final_video_validation.json").is_file():
            shutil.copy2(review_val, STAGE / "final_video_validation.json")

    final_validation = json.loads((STAGE / "final_video_validation.json").read_text(encoding="utf-8"))
    validations = {"final": final_validation}
    run(
        [
            args.ffmpeg_exe,
            "-hide_banner",
            "-loglevel",
            "error",
            "-y",
            "-i",
            final_mp4,
            "-vf",
            f"fps=20/{report['duration_seconds']},scale=320:180,tile=5x4",
            "-frames:v",
            1,
            STAGE / "review_contact_sheet.png",
        ]
    )
    if not args.skip_readme_gif:
        run(
            [
                args.ffmpeg_exe,
                "-hide_banner",
                "-loglevel",
                "error",
                "-y",
                "-i",
                final_mp4,
                "-vf",
                "fps=6,scale=360:-2:flags=lanczos,split[s0][s1];[s0]palettegen=max_colors=48:stats_mode=diff[p];"
                "[s1][p]paletteuse=dither=bayer:bayer_scale=4",
                STAGE / "flythrough-preview.gif",
            ]
        )

    frames_dir = STAGE / ("frames_review" if (STAGE / "frames_review").exists() else "frames")
    report.update(
        rendered=True,
        rendered_frames=report["frame_end"],
        encoded_video_validation=validations,
        resolution=[args.resolution_x, args.resolution_y],
        render_profile="final",
        experiment_blend=str(OUT / "flythrough_animation.blend"),
        mp4=str(OUT / "flythrough_animation_720p.mp4"),
        frames_dir=str(frames_dir),
    )
    report["render_settings"] = {
        "final_samples": 64,
        "final_threshold": 0.035,
        "seed": 73,
        "denoising": True,
        "motion_blur": False,
    }
    report["delivery"] = {
        "rollback": str(ROLLBACK),
        "staging": str(STAGE),
        "gif_speed_multiplier": 1,
        "endpoint_convention": (
            f"Inclusive final endpoint retained: nominal {report['duration_seconds']} seconds "
            f"plus one frame at {args.fps} fps"
        ),
    }
    (STAGE / "flythrough_animation_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    gallery(STAGE, sync_docs=True)

    blender(
        args,
        [
            "--render-staged",
            STAGE / "flythrough_animation.blend",
            "--render-profile",
            "final",
            "--resolution-x",
            args.resolution_x,
            "--resolution-y",
            args.resolution_y,
            "--frames-dir",
            frames_dir,
            "--finalize-staged",
        ],
    )
    expected = json.loads((STAGE / "generation.json").read_text(encoding="utf-8"))["protected"]
    assert protect() == expected, "Canonical scene or report changed"

    validation = {
        "videos": validations,
        "duration_seconds": report["duration_seconds"],
        "frame_count": report["frame_end"],
        "camera_matrix_max_error": report["dark_treatment"]["camera_matrix_max_error"],
        "fov_ratio_max_error": report["dark_treatment"]["fov_ratio_max_error"],
        "geometry_preserved": report["dark_treatment"]["geometry_preserved"],
        "dna_centerline_hidden": report["dark_treatment"]["dna_centerline_hidden"],
        "timing_map": report["dark_treatment"]["timing_map"],
        "canonical_artifacts_unchanged": True,
        "scene_opening_frame": 1,
        "scene_camera": report["camera"],
    }
    if not args.skip_readme_gif:
        gif_info = probe(args, STAGE / "flythrough-preview.gif")
        assert abs(float(gif_info["duration"]) - report["frame_end"] / args.fps) < 0.05, gif_info
        validation["gif"] = gif_info
    (STAGE / "delivery_validation.json").write_text(json.dumps(validation, indent=2), encoding="utf-8")

    published_files = [
        "delivery_validation.json",
        "flythrough_animation.blend",
        "flythrough_animation_report.json",
        "flythrough_animation_720p.mp4",
        "review_contact_sheet.png",
        "index.html",
    ]
    for name in published_files:
        source = STAGE / name
        tmp = OUT / (name + ".pending")
        shutil.copy2(source, tmp)
        assert digest(source) == digest(tmp)
        tmp.replace(OUT / name)

    if not args.skip_readme_gif:
        dest = ROOT / "docs" / "images" / "flythrough" / "flythrough-preview.gif"
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.with_suffix(".pending.gif")
        shutil.copy2(STAGE / "flythrough-preview.gif", tmp)
        tmp.replace(dest)

    print(f"DARK_FLYTHROUGH_DELIVERED {OUT}", flush=True)


def _default_blender_exe() -> str:
    return common.resolve_blender(require_exists=False)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--blender-exe", default=_default_blender_exe())
    parser.add_argument("--ffmpeg-exe", default="ffmpeg")
    parser.add_argument("--ffprobe-exe", default="ffprobe")
    parser.add_argument("--duration-seconds", type=float, default=66)
    parser.add_argument("--fps", type=int, default=24)
    parser.add_argument("--resolution-x", type=int, default=1280)
    parser.add_argument("--resolution-y", type=int, default=720)
    for flag in (
        "smoke-test",
        "review-render",
        "keep-frames",
        "skip-video-render",
        "skip-readme-gif",
        "refresh-gallery",
        "publish-staged",
    ):
        parser.add_argument("--" + flag, action="store_true")
    args = parser.parse_args()

    if args.refresh_gallery:
        gallery(OUT, sync_docs=True)
        print(f"FLYTHROUGH_GALLERY_REFRESHED {OUT / 'index.html'}", flush=True)
        return

    if args.publish_staged:
        deliver(args)
        return

    assert not (args.smoke_test and args.review_render)
    prepare(args)
    if args.skip_video_render:
        return
    if args.smoke_test:
        render(args, "smoke", checkpoints=True)
        return
    render(args, "smoke", checkpoints=True)
    if args.review_render:
        render(args, "review")
        encode(args, "review")
        gallery(STAGE, sync_docs=False)
        return
    render(args, "final")
    encode(args, "final")
    deliver(args)


if __name__ == "__main__":
    main()
