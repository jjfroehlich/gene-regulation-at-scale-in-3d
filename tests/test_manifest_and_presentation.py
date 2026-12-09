"""Blender-free unit tests for manifest integrity, label typography, and flythrough gallery."""

from __future__ import annotations

import importlib.util
import json
import math
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

_GALLERY_SPEC = importlib.util.spec_from_file_location(
    "flythrough_gallery", ROOT / "src" / "animation" / "flythrough_gallery.py"
)
flythrough_gallery = importlib.util.module_from_spec(_GALLERY_SPEC)
_GALLERY_SPEC.loader.exec_module(flythrough_gallery)


class ManifestIntegrityTests(unittest.TestCase):
    def setUp(self) -> None:
        self.manifest = json.loads((ROOT / "src" / "scene_manifest.json").read_text(encoding="utf-8"))

    def test_unit_scale_conversions(self) -> None:
        units = self.manifest["units"]
        nm_to_mm = units["nm_to_mm"]
        self.assertTrue(math.isclose(nm_to_mm, 0.4, abs_tol=1e-9))
        self.assertTrue(math.isclose(units["angstrom_to_mm"], nm_to_mm / 10.0, abs_tol=1e-9))
        self.assertTrue(math.isclose(units["dna_bp_to_mm"], units["dna_bp_rise_nm"] * nm_to_mm, abs_tol=1e-9))
        self.assertTrue(math.isclose(units["mrna_nt_to_mm"], units["mrna_nt_contour_nm"] * nm_to_mm, abs_tol=1e-9))
        self.assertTrue(
            math.isclose(units["protein_aa_to_mm"], units["protein_aa_contour_nm"] * nm_to_mm, abs_tol=1e-9)
        )

    def test_gene_and_mrna_lengths(self) -> None:
        gene_ann = self.manifest["procedural_nucleic_acids"]["dna"]["gene_annotation"]
        self.assertEqual(gene_ann["total_bp"], 3954)
        self.assertEqual(gene_ann["upstream_promoter_bp"] + gene_ann["actb_canonical_gene_bp"], 3954)

        mrna = self.manifest["mrna"]
        self.assertEqual(mrna["total_nt"], 1932)
        self.assertEqual(sum(seg["nt"] for seg in mrna["segments"]), 1932)

    def test_pdb_assets_have_unique_names_and_valid_ids(self) -> None:
        assets = self.manifest["pdb_assets"]
        self.assertEqual(len(assets), 17)
        names = [asset["name"] for asset in assets]
        self.assertEqual(len(names), len(set(names)))
        for asset in assets:
            self.assertRegex(asset["pdb_id"], r"^[A-Z0-9]{4}$")


class PresentationConsistencyTests(unittest.TestCase):
    def test_primary_callouts_use_consistent_middle_dot(self) -> None:
        source = (ROOT / "src" / "canonical" / "canonical_scene_renderer.py").read_text(encoding="utf-8")
        match = re.search(r"PRIMARY_CALLOUTS\s*=\s*\{(.*?)\n\}", source, re.DOTALL)
        self.assertIsNotNone(match, "PRIMARY_CALLOUTS not found in canonical_scene_renderer.py")
        texts = re.findall(r'"text":\s*"([^"]+)"', match.group(1))
        self.assertEqual(len(texts), 3)
        for text in texts:
            self.assertIn("·", text, f"Expected middle-dot separator in {text!r}")
            self.assertNotIn(" - ", text, f"Unexpected hyphen separator in {text!r}")

    def test_overview_molecule_labels_cover_all_manifest_assets(self) -> None:
        manifest = json.loads((ROOT / "src" / "scene_manifest.json").read_text(encoding="utf-8"))
        source = (ROOT / "src" / "canonical" / "canonical_presentation.py").read_text(encoding="utf-8")
        for asset in manifest["pdb_assets"]:
            key = f'"label_{asset["name"]}"'
            self.assertIn(key, source, f"Missing clean overview label mapping for {asset['name']}")


class FlythroughGalleryTests(unittest.TestCase):
    def test_extract_chapters_and_render_html(self) -> None:
        sample_report = {
            "duration_seconds": 66.0,
            "storyboard": [
                {"stage": "opening_overview_start", "timeline_seconds": 0.0},
                {"stage": "r2r3_myb", "timeline_seconds": 8.16},
                {"stage": "p53_slow_pass", "timeline_seconds": 13.60},
                {"stage": "nucleosome", "timeline_seconds": 18.68},
                {"stage": "rna_pol_ii_gene_end", "timeline_seconds": 28.26},
                {"stage": "pum2", "timeline_seconds": 32.50},
                {"stage": "ribosome_approach", "timeline_seconds": 48.0},
                {"stage": "compact_mrna_pass", "timeline_seconds": 57.0},
                {"stage": "actin_arrival", "timeline_seconds": 62.0},
            ],
        }
        chapters = flythrough_gallery.extract_chapters(sample_report)
        self.assertEqual(len(chapters), 9)
        self.assertEqual(chapters[0]["timecode"], "0:00")
        self.assertEqual(chapters[-1]["timecode"], "1:02")

        html_doc = flythrough_gallery.render_player_html(
            sample_report,
            video_src="media/flythrough.mp4",
            poster_src="images/overview.jpg",
        )
        self.assertIn('src="media/flythrough.mp4"', html_doc)
        self.assertIn('id="play-toggle"', html_doc)
        self.assertIn('id="pause-next-station"', html_doc)
        self.assertIn("Jump to Station", html_doc)
        self.assertNotIn("speed-btn", html_doc)
        self.assertIn("Scene Color Legend", html_doc)
        self.assertIn("ACTB Protein", html_doc)


if __name__ == "__main__":
    unittest.main()
