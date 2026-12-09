"""Regression tests for shared utilities, geometry math, build.py CLI wiring, and DFM idempotency."""

from __future__ import annotations

import importlib.util
import math
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))
if str(ROOT / "src" / "canonical") not in sys.path:
    sys.path.insert(0, str(ROOT / "src" / "canonical"))

import common  # noqa: E402
import geometry_utils as geom  # noqa: E402

_BUILD_SPEC = importlib.util.spec_from_file_location("build_cli", ROOT / "build.py")
build_cli = importlib.util.module_from_spec(_BUILD_SPEC)
_BUILD_SPEC.loader.exec_module(build_cli)

_PHYS_SPEC = importlib.util.spec_from_file_location(
    "check_3d_print_physics",
    ROOT / "src" / "printing" / "v1_mjf_prototype" / "check_3d_print_physics.py",
)
check_3d_print_physics = importlib.util.module_from_spec(_PHYS_SPEC)
_PHYS_SPEC.loader.exec_module(check_3d_print_physics)


class CommonAndGeometryTests(unittest.TestCase):
    def test_repo_root_and_manifest_validation(self) -> None:
        self.assertEqual(common.REPO_ROOT, ROOT.resolve())
        manifest = common.validate_manifest()
        self.assertIn("pdb_assets", manifest)
        self.assertEqual(len(manifest["pdb_assets"]), 17)

    def test_load_truetype_font_returns_font(self) -> None:
        font = common.load_truetype_font(14, bold=True)
        self.assertIsNotNone(font)

    def test_sampled_path_and_catmull_rom(self) -> None:
        pts = [(0.0, 0.0, 0.0), (10.0, 0.0, 0.0), (10.0, 10.0, 0.0)]
        self.assertAlmostEqual(geom.polyline_length(pts), 20.0, places=6)
        sp = geom.SampledPath(pts)
        self.assertAlmostEqual(sp.length, 20.0, places=6)
        mid = sp.point_at_length(10.0)
        self.assertAlmostEqual(mid.x, 10.0, places=6)
        self.assertAlmostEqual(mid.y, 0.0, places=6)
        n, b = geom.path_frame(geom.Vec(1.0, 0.0, 0.0))
        self.assertAlmostEqual(n.dot(b), 0.0, places=6)
        curve = geom.catmull_rom(pts, samples_per_segment=8)
        self.assertEqual(curve[0], pts[0])
        self.assertEqual(curve[-1], pts[-1])
        self.assertGreater(len(curve), len(pts))

    def test_covariance_axes_orthonormal(self) -> None:
        cloud = [geom.Vec(float(x), 0.2 * float(x % 3), 0.05 * float(x % 2)) for x in range(20)]
        axes = geom.covariance_axes(cloud)
        self.assertEqual(len(axes), 3)
        self.assertGreaterEqual(axes[0][0], axes[1][0])
        self.assertGreaterEqual(axes[1][0], axes[2][0])
        self.assertAlmostEqual(abs(axes[0][1].dot(axes[1][1])), 0.0, places=5)


class BuildCliWiringTests(unittest.TestCase):
    def test_print_v1_passes_positional_args_to_dfm_and_physics(self) -> None:
        calls: list[list[str]] = []

        def fake_run(label: str, cmd: list[str], env=None) -> None:
            calls.append(cmd)

        args = SimpleNamespace(blender_exe="blender", scale=2.5, render_preview=False)
        with (
            patch.object(build_cli, "resolve_blender", return_value="blender"),
            patch.object(build_cli, "run_step", side_effect=fake_run),
            patch.object(Path, "is_file", return_value=True),
        ):
            build_cli.cmd_print_v1(args)

        self.assertEqual(len(calls), 3)
        dfm_cmd = calls[1]
        self.assertNotIn("--modules-dir", dfm_cmd)
        self.assertIn("--render-heatmap", dfm_cmd)
        hm_idx = dfm_cmd.index("--render-heatmap")
        self.assertTrue(dfm_cmd[hm_idx + 1].endswith("dfm_thickness_heatmap.png"))

        phys_cmd = calls[2]
        self.assertNotIn("--modules-dir", phys_cmd)
        self.assertNotIn("--output-dir", phys_cmd)
        self.assertTrue(phys_cmd[-1].endswith("modules"))

    def test_print_v2_runs_3d_heatmap_and_950k_stl(self) -> None:
        calls: list[list[str]] = []

        def fake_run(label: str, cmd: list[str], env=None) -> None:
            calls.append(cmd)

        args = SimpleNamespace(
            blender_exe="blender",
            samples=32,
            width=960,
            height=760,
            voxel_mm=0.22,
            skip_build=True,
            skip_render=True,
            skip_stl=False,
            skip_visuals=True,
            skip_dfm=False,
            split_kits=True,
            publish_docs=False,
        )
        with (
            patch.object(build_cli, "resolve_blender", return_value="blender"),
            patch.object(build_cli, "run_step", side_effect=fake_run),
            patch.object(Path, "is_file", return_value=True),
        ):
            build_cli.cmd_print_v2(args)

        flat = [" ".join(c) for c in calls]
        self.assertTrue(any("--build-950k" in s and "_950k.stl" in s for s in flat))
        self.assertTrue(any("--render-3d-heatmap" in s for s in flat))
        self.assertTrue(any("--compose-3d-heatmap" in s for s in flat))
        self.assertTrue(any("export_knolling_split_kits.py" in s for s in flat))
        self.assertFalse(any("--render-heatmap " in s for s in flat))


class DfmPhysicsIdempotencyTests(unittest.TestCase):
    def test_stamp_magics_legend_is_idempotent(self) -> None:
        try:
            from PIL import Image
        except ImportError:
            self.skipTest("Pillow not installed")

        with tempfile.TemporaryDirectory() as tmp:
            png = Path(tmp) / "dfm_thickness_heatmap.png"
            Image.new("RGB", (400, 300), (220, 224, 230)).save(png)

            check_3d_print_physics.stamp_magics_legend(png, "Top View", "Footer")
            with Image.open(png) as im:
                size_after_first = im.size
            self.assertEqual(size_after_first, (400 + 230, 300 + 46 + 34))

            check_3d_print_physics.stamp_magics_legend(png, "Top View", "Footer")
            with Image.open(png) as im:
                size_after_second = im.size
            self.assertEqual(size_after_second, size_after_first)


if __name__ == "__main__":
    unittest.main()
