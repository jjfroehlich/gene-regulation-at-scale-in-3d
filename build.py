#!/usr/bin/env python3
"""Cross-platform (Windows / macOS / Linux) CLI runner for Gene Regulation at Scale in 3D.

Examples:
    python build.py canonical --export-web
    python build.py flythrough
    python build.py print-v2 --publish-docs
    python build.py print-v1 --render-preview
    python build.py assets --step fetch --v2-extra
    python build.py test
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from common import resolve_blender, resolve_pymol  # noqa: E402


def run_step(label: str, cmd: list[str], env: dict[str, str] | None = None) -> None:
    print(f"\n== {label} ==", flush=True)
    merged_env = os.environ.copy()
    merged_env["GENE_SCENE_ROOT"] = str(ROOT)
    src_path = str(ROOT / "src")
    existing_pp = merged_env.get("PYTHONPATH", "")
    if src_path not in existing_pp.split(os.pathsep):
        merged_env["PYTHONPATH"] = f"{src_path}{os.pathsep}{existing_pp}" if existing_pp else src_path
    if env:
        merged_env.update(env)
    subprocess.run(cmd, cwd=ROOT, env=merged_env, check=True)
    optix_cache = ROOT / "optix7cache.db"
    if optix_cache.exists():
        optix_cache.unlink()


def cmd_canonical(args: argparse.Namespace) -> None:
    blender = resolve_blender(args.blender_exe)
    run_step("Validate canonical manifest", [sys.executable, str(ROOT / "src" / "common.py"), "--validate-manifest"])

    if args.full_rebuild:
        fetch_cmd = [sys.executable, str(ROOT / "src" / "canonical" / "prepare_surface_assets.py"), "--step", "fetch"]
        if args.force_download:
            fetch_cmd.append("--force")
        run_step("Fetch RCSB mmCIF assets", fetch_cmd)

        pymol = resolve_pymol(args.pymol_exe)
        prep = (ROOT / "src" / "canonical" / "prepare_surface_assets.py").as_posix()
        run_step("Export PyMOL surfaces", [pymol, "-cq", "-d", f"run {prep}"], env={"PYMOL_SURFACE_MODE": "canonical"})
        run_step(
            "Reduce surface assets in Blender",
            [blender, "--background", "--python-exit-code", "1", "--python", str(ROOT / "src" / "canonical" / "prepare_surface_assets.py"), "--", "--step", "reduce"],
        )

    env = {"CANONICAL_PREVIEW": "1"} if args.preview else {}
    run_step(
        "Build canonical Blender scene & stills",
        [blender, "--background", "--python-exit-code", "1", "--python", str(ROOT / "src" / "canonical" / "canonical_scene_renderer.py")],
        env=env,
    )

    if args.export_web:
        blend = ROOT / "outputs" / "canonical" / "gene_expression_surface_style.blend"
        run_step(
            "Export Web 3D (Draco GLB) & Sketchfab models",
            [blender, "--background", str(blend), "--python-exit-code", "1", "--python", str(ROOT / "src" / "canonical" / "export_sketchfab_models.py")],
        )


def cmd_flythrough(args: argparse.Namespace) -> None:
    blender = resolve_blender(args.blender_exe)
    cmd = [
        sys.executable,
        str(ROOT / "src" / "animation" / "run_dark_pipeline.py"),
        "--blender-exe",
        blender,
        "--duration-seconds",
        str(args.duration_seconds),
        "--fps",
        str(args.fps),
        "--resolution-x",
        str(args.resolution_x),
        "--resolution-y",
        str(args.resolution_y),
    ]
    for flag in ("smoke_test", "review_render", "keep_frames", "skip_video_render", "skip_readme_gif", "refresh_gallery", "publish_staged"):
        if getattr(args, flag):
            cmd.append("--" + flag.replace("_", "-"))
    run_step("Run dark flythrough pipeline", cmd)


def cmd_print_v2(args: argparse.Namespace) -> None:
    blender = resolve_blender(args.blender_exe)
    canonical_blend = ROOT / "outputs" / "canonical" / "gene_expression_surface_style.blend"
    out_base = ROOT / "outputs" / "print" / "v2_sculpture"
    plaque_blend = out_base / "knolling_complete" / "knolling_complete_sculpture.blend"
    plaque_stl = out_base / "knolling_complete" / "idea_f_knolling_complete_msla.stl"
    v2_dir = ROOT / "src" / "printing" / "v2_sculpture"

    if not args.skip_build:
        if not canonical_blend.is_file():
            raise FileNotFoundError(f"Canonical blend not found: {canonical_blend} (run `python build.py canonical` first)")
        build_args = ["--samples", str(args.samples), "--width", str(args.width), "--height", str(args.height), "--voxel-mm", str(args.voxel_mm)]
        if args.skip_render:
            build_args.append("--skip-render")
        if args.skip_stl:
            build_args.append("--skip-stl")
        run_step(
            "Build v2 MSLA Knolling Plaque",
            [blender, "--background", str(canonical_blend), "--factory-startup", "--python-exit-code", "1", "--python", str(v2_dir / "build_knolling_complete_sculpture.py"), "--", *build_args],
        )

    if not args.skip_visuals and not args.skip_render:
        visuals = str(v2_dir / "render_v2_visuals.py")
        run_step("Render v2 legend ID map", [blender, "--background", str(plaque_blend), "--factory-startup", "--python-exit-code", "1", "--python", visuals, "--", "--mode", "legend-blender", str(out_base)])
        run_step("Render v2 painting palettes A-D", [blender, "--background", str(plaque_blend), "--factory-startup", "--python-exit-code", "1", "--python", visuals, "--", "--mode", "palettes-blender", str(out_base)])
        run_step("Render v2 Obsidian Goodsell hero", [blender, "--background", str(plaque_blend), "--factory-startup", "--python-exit-code", "1", "--python", visuals, "--", "--mode", "obsidian-hero", "--samples", "64", str(out_base)])
        run_step("Compose v2 B&W legend & 2x2 sheets", [sys.executable, visuals, "--mode", "compose-all", str(out_base)])

    if not args.skip_dfm and not args.skip_stl and plaque_stl.is_file():
        dfm_script = str(v2_dir / "check_msla_dfm.py")
        run_step(
            "Run v2 MSLA voxel DFM audit",
            [blender, "--background", "--factory-startup", "--python-exit-code", "1", "--python", dfm_script, "--", str(plaque_stl)],
        )
        run_step(
            "Build thickness-preserving 950k MSLA STL",
            [
                blender,
                "--background",
                "--factory-startup",
                "--python-exit-code",
                "1",
                "--python",
                dfm_script,
                "--",
                "--build-950k",
                str(plaque_stl),
                str(plaque_stl.with_name(f"{plaque_stl.stem}_950k.stl")),
            ],
        )
        run_step(
            "Render v2 3D Cycles wall-thickness heatmap views",
            [blender, "--background", "--factory-startup", "--python-exit-code", "1", "--python", dfm_script, "--", "--render-3d-heatmap", str(plaque_stl)],
        )
        run_step(
            "Compose v2 3D wall-thickness heatmap sheet",
            [sys.executable, dfm_script, "--compose-3d-heatmap", str(plaque_stl.parent)],
        )

    if args.split_kits and plaque_blend.is_file():
        run_step(
            "Export v2 split kits (modular & small-printer STLs)",
            [
                blender,
                "--background",
                str(plaque_blend),
                "--factory-startup",
                "--python-exit-code",
                "1",
                "--python",
                str(v2_dir / "export_knolling_split_kits.py"),
                "--",
                "--kit",
                "all",
                "--output-base",
                str(out_base),
            ],
        )

    if args.publish_docs:
        run_step("Publish v2 web JPEGs to docs/images/print/", [sys.executable, str(v2_dir / "render_v2_visuals.py"), "--mode", "publish-docs", str(out_base)])


def cmd_print_v1(args: argparse.Namespace) -> None:
    blender = resolve_blender(args.blender_exe)
    canonical_blend = ROOT / "outputs" / "canonical" / "gene_expression_surface_style.blend"
    out_dir = ROOT / "outputs" / "print" / "v1_mjf_prototype"
    v1_dir = ROOT / "src" / "printing" / "v1_mjf_prototype"
    if not canonical_blend.is_file():
        raise FileNotFoundError(f"Canonical blend not found: {canonical_blend}")

    export_args = ["--scale", str(args.scale), "--output-dir", str(out_dir)]
    if args.render_preview:
        export_args.append("--render-preview")
    run_step("Export v1 MJF 8-piece modular kit", [blender, "--background", str(canonical_blend), "--factory-startup", "--python-exit-code", "1", "--python", str(v1_dir / "export_3d_print.py"), "--", *export_args])
    run_step(
        "Run v1 DFM wall-thickness audit",
        [
            blender,
            "--background",
            "--factory-startup",
            "--python-exit-code",
            "1",
            "--python",
            str(v1_dir / "check_3d_print_dfm.py"),
            "--",
            str(out_dir / "modules"),
            "--strict",
            "--render-heatmap",
            str(out_dir / "dfm_thickness_heatmap.png"),
        ],
    )
    run_step(
        "Run v1 3D voxel-FEA stress analysis",
        [sys.executable, str(v1_dir / "check_3d_print_physics.py"), str(out_dir / "modules")],
    )


def cmd_assets(args: argparse.Namespace) -> None:
    prep = ROOT / "src" / "canonical" / "prepare_surface_assets.py"
    if args.step == "fetch":
        cmd = [sys.executable, str(prep), "--step", "fetch"]
        if args.v2_extra:
            cmd.append("--v2-extra")
        if args.force:
            cmd.append("--force")
        for pdb in args.pdb_id:
            cmd.extend(["--pdb-id", pdb])
        run_step("Fetch RCSB mmCIF assets", cmd)
    elif args.step == "export":
        pymol = resolve_pymol(args.pymol_exe)
        mode = "v2_extra" if args.v2_extra else "canonical"
        run_step(f"Export PyMOL surfaces ({mode})", [pymol, "-cq", "-d", f"run {prep.as_posix()}"], env={"PYMOL_SURFACE_MODE": mode})
    elif args.step == "reduce":
        blender = resolve_blender(args.blender_exe)
        cmd = [blender, "--background", "--python-exit-code", "1", "--python", str(prep), "--", "--step", "reduce"]
        if args.v2_extra:
            cmd.append("--v2-extra")
        run_step("Reduce raw PyMOL OBJ surfaces in Blender", cmd)


def cmd_test(args: argparse.Namespace) -> None:
    run_step("Run unit tests", [sys.executable, "-m", "unittest", "discover", "-s", "tests", "-v"])
    if args.validate_scenes:
        blender = resolve_blender(args.blender_exe)
        run_step(
            "Validate saved Blender scene presentation",
            [blender, "--background", "--factory-startup", "--python-exit-code", "1", "--python", str(ROOT / "src" / "canonical" / "validate_presentation.py"), "--", "--kind", args.kind],
        )


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Cross-platform build CLI for Gene Regulation at Scale in 3D.")
    p.add_argument("--blender-exe", default="", help="Override path to Blender executable.")
    p.add_argument("--pymol-exe", default="", help="Override path to PyMOL executable.")
    sub = p.add_subparsers(dest="command", required=True)

    p_can = sub.add_parser("canonical", help="Build canonical Obsidian + Goodsell scene, stills, and optional Web 3D GLB.")
    p_can.add_argument("--full-rebuild", action="store_true", help="Also re-download mmCIFs and re-export/reduce PyMOL surfaces.")
    p_can.add_argument("--force-download", action="store_true", help="Force re-download when --full-rebuild is set.")
    p_can.add_argument("--preview", action="store_true", help="Use faster 64-sample Cycles preview stills.")
    p_can.add_argument("--export-web", action="store_true", help="Also export docs/media/scene.glb (Draco) and Sketchfab models.")
    p_can.set_defaults(func=cmd_canonical)

    p_fly = sub.add_parser("flythrough", help="Render 66s dark flythrough, README GIF, and interactive docs/index.html.")
    p_fly.add_argument("--duration-seconds", type=float, default=66)
    p_fly.add_argument("--fps", type=int, default=24)
    p_fly.add_argument("--resolution-x", type=int, default=1280)
    p_fly.add_argument("--resolution-y", type=int, default=720)
    for flag in ("smoke-test", "review-render", "keep-frames", "skip-video-render", "skip-readme-gif", "refresh-gallery", "publish-staged"):
        p_fly.add_argument("--" + flag, action="store_true")
    p_fly.set_defaults(func=cmd_flythrough)

    p_v2 = sub.add_parser("print-v2", help="Build flagship v2 MSLA Knolling Plaque, visuals, sheets, and DFM audit.")
    p_v2.add_argument("--samples", type=int, default=32)
    p_v2.add_argument("--width", type=int, default=960)
    p_v2.add_argument("--height", type=int, default=760)
    p_v2.add_argument("--voxel-mm", type=float, default=0.22)
    for flag in ("skip-build", "skip-render", "skip-stl", "skip-visuals", "skip-dfm", "split-kits", "publish-docs"):
        p_v2.add_argument("--" + flag, action="store_true")
    p_v2.set_defaults(func=cmd_print_v2)

    p_v1 = sub.add_parser("print-v1", help="Build archived v1 HP MJF 8-piece modular kit and DFM/FEA audits.")
    p_v1.add_argument("--scale", type=float, default=2.5)
    p_v1.add_argument("--render-preview", action="store_true")
    p_v1.set_defaults(func=cmd_print_v1)

    p_as = sub.add_parser("assets", help="Download RCSB mmCIFs, export PyMOL surfaces, or reduce OBJs.")
    p_as.add_argument("--step", required=True, choices=["fetch", "export", "reduce"])
    p_as.add_argument("--v2-extra", action="store_true")
    p_as.add_argument("--force", action="store_true")
    p_as.add_argument("--pdb-id", action="append", default=[])
    p_as.set_defaults(func=cmd_assets)

    p_t = sub.add_parser("test", help="Run unit tests (and optional Blender scene presentation validator).")
    p_t.add_argument("--validate-scenes", action="store_true")
    p_t.add_argument("--kind", choices=["still", "animation", "all"], default="still")
    p_t.set_defaults(func=cmd_test)

    return p


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()
    args.func(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
