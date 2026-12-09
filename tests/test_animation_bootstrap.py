"""First-run and recovery tests; run with ``python -m unittest discover -s tests``."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location("pipeline", ROOT / "src" / "animation" / "run_dark_pipeline.py")
pipeline = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(pipeline)


class BootstrapTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.out = self.root / "outputs" / "animation"
        self.rollback = self.out / "rollback" / "before_dark"
        for name, value in [("ROOT", self.root), ("OUT", self.out), ("ROLLBACK", self.rollback)]:
            guard = patch.object(pipeline, name, value)
            guard.start()
            self.addCleanup(guard.stop)
        self.args = SimpleNamespace(blender_exe="blender")

    def create_canonical(self) -> None:
        folder = self.root / "outputs" / "canonical"
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "gene_expression_surface_style.blend").write_bytes(b"canonical")
        (folder / "gene_expression_surface_scene_report.json").write_text("{}", encoding="utf-8")

    def baseline_build(self, args, extra) -> None:
        self.assertIn("--build-baseline", extra)
        folder = Path(extra[extra.index("--output-dir") + 1])
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "flythrough_animation.blend").write_bytes(b"original route")
        (folder / "flythrough_animation_report.json").write_text(
            json.dumps({"duration_seconds": 66, "frame_end": 1585, "camera_motion_continuity": {"failures": []}}),
            encoding="utf-8",
        )

    def test_retained_animation_geometry_matches_declared_checksum(self) -> None:
        folder = ROOT / "assets" / "animation"
        metadata = json.loads((folder / "baseline.json").read_text(encoding="utf-8"))
        actual_sha = hashlib.sha256((folder / "compact_mrna.blend").read_bytes()).hexdigest()
        self.assertEqual(actual_sha, metadata["geometry_sha256"])
        self.assertEqual(len(metadata["objects"]), 4)

    def test_fresh_workspace_builds_canonical_and_original_route(self) -> None:
        with (
            patch.object(pipeline, "run", side_effect=lambda command: self.create_canonical()) as canonical_mock,
            patch.object(pipeline, "blender", side_effect=self.baseline_build) as build_mock,
        ):
            pipeline.preserve(self.args)
            canonical_mock.assert_called_once()
            build_mock.assert_called_once()
        self.assertEqual((self.rollback / "flythrough_animation.blend").read_bytes(), b"original route")

    def test_existing_pair_is_preserved_without_building(self) -> None:
        self.rollback.mkdir(parents=True)
        for name in ("flythrough_animation.blend", "flythrough_animation_report.json"):
            (self.rollback / name).write_bytes(b"keep")
        with (
            patch.object(pipeline, "run") as canonical_mock,
            patch.object(pipeline, "blender") as build_mock,
        ):
            pipeline.preserve(self.args)
            canonical_mock.assert_not_called()
            build_mock.assert_not_called()
        self.assertEqual((self.rollback / "flythrough_animation.blend").read_bytes(), b"keep")

    def test_partial_baseline_rebuilds_without_copying_treated_delivery(self) -> None:
        self.create_canonical()
        self.rollback.mkdir(parents=True)
        (self.rollback / "flythrough_animation_report.json").write_text("{}", encoding="utf-8")
        (self.out / "flythrough_animation.blend").write_bytes(b"dark film must not become original baseline")
        with (
            patch.object(pipeline, "run") as canonical_mock,
            patch.object(pipeline, "blender", side_effect=self.baseline_build),
        ):
            pipeline.preserve(self.args)
            canonical_mock.assert_not_called()
        self.assertEqual((self.rollback / "flythrough_animation.blend").read_bytes(), b"original route")
        self.assertEqual(
            (self.out / "flythrough_animation.blend").read_bytes(),
            b"dark film must not become original baseline",
        )

    def test_failed_build_does_not_publish_a_baseline(self) -> None:
        self.create_canonical()
        with patch.object(pipeline, "blender", side_effect=RuntimeError("failed")):
            with self.assertRaises(RuntimeError):
                pipeline.preserve(self.args)
        self.assertFalse((self.rollback / "flythrough_animation.blend").exists())


if __name__ == "__main__":
    unittest.main()
