#!/usr/bin/env python3
"""Shared repository paths, executable discovery, font loading, Cycles GPU setup, and manifest config.

Safe to import in both system Python and Blender Python (``bpy`` is imported lazily inside
Blender-only helpers).
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
from pathlib import Path

REPO_ROOT = Path(os.environ.get("GENE_SCENE_ROOT", Path(__file__).resolve().parents[1])).resolve()
OUTPUT_DIR = REPO_ROOT / "outputs" / "canonical"
MANIFEST_PATH = REPO_ROOT / "src" / "scene_manifest.json"
SCENE_BASENAME = "gene_expression_surface_style"
REPORT_KIND = "canonical_gene_end_transcription_layout"
PROTEIN_AA_CONTOUR_NM = 0.36

BLEND_PATH = OUTPUT_DIR / f"{SCENE_BASENAME}.blend"
PREVIEW_PATH = OUTPUT_DIR / f"preview_{SCENE_BASENAME}.png"
REPORT_PATH = OUTPUT_DIR / "gene_expression_surface_scene_report.json"

DNA_STRICT_CONTACT_NAMES = {
    "RNA polymerase II elongation complex",
    "Nucleosome",
    "Cas9",
    "Transcription factor 1",
    "Transcription factor 3",
    "Transcription factor 4",
    "p53 tetramer bound to DNA",
}
RNA_STRICT_CONTACT_NAMES = {
    "Pumilio RBP",
    "MS2 coat protein MCP",
    "Argonaute",
    "HuR-like RBP",
    "Poly(A)-binding RBP",
}
RNA_BRACKET_CONTACT_NAMES = {"Ribosome large subunit", "Ribosome small subunit"}
DISPLAY_EXEMPT_NAMES = {"mCherry/RFP tag", "Actin protein", "Standalone tRNA"}


def find_executable(provided: str, names: list[str], extra_candidates: list[Path]) -> str:
    """Resolve an executable from an explicit override, PATH, or platform default candidates."""
    if provided:
        return provided
    for name in names:
        hit = shutil.which(name)
        if hit:
            return hit
    for cand in extra_candidates:
        if cand.is_file():
            return str(cand)
    return names[0]


def resolve_blender(provided: str = "", *, require_exists: bool = True) -> str:
    """Locate the Blender executable across Windows, macOS, and Linux."""
    candidates: list[Path] = []
    if sys.platform == "darwin":
        candidates.append(Path("/Applications/Blender.app/Contents/MacOS/Blender"))
    elif os.name == "nt":
        bf_root = Path(r"C:\Program Files\Blender Foundation")
        if bf_root.is_dir():
            for exe in sorted(bf_root.glob("Blender */blender.exe"), reverse=True):
                candidates.append(exe)
        candidates.append(Path(r"C:\Program Files\Blender Foundation\Blender 5.1\blender.exe"))
    exe = find_executable(provided, ["blender", "blender.exe"], candidates)
    if require_exists and not (shutil.which(exe) or Path(exe).is_file()):
        raise FileNotFoundError(f"Blender executable not found: {exe} (pass --blender-exe)")
    return exe


def resolve_pymol(provided: str = "", *, require_exists: bool = True) -> str:
    """Locate the PyMOL executable across Windows, macOS, and Linux."""
    candidates: list[Path] = []
    if sys.platform == "darwin":
        candidates.append(Path("/Applications/PyMOL.app/Contents/MacOS/PyMOL"))
    elif os.name == "nt":
        local_app = os.environ.get("LOCALAPPDATA", "")
        if local_app:
            candidates.append(Path(local_app) / "Schrodinger" / "PyMOL2" / "Scripts" / "pymol.exe")
        candidates.append(Path(r"C:\ProgramData\PyMOL\Scripts\pymol.exe"))
    exe = find_executable(provided, ["pymol", "pymol.exe"], candidates)
    if require_exists and not (shutil.which(exe) or Path(exe).is_file()):
        raise FileNotFoundError(f"PyMOL executable not found: {exe} (pass --pymol-exe)")
    return exe


def load_truetype_font(size: int, bold: bool = False):
    """Load a crisp sans-serif TrueType font across Windows, macOS, and Linux."""
    from PIL import ImageFont

    candidates = (
        [
            "C:/Windows/Fonts/segoeuib.ttf",
            "C:/Windows/Fonts/arialbd.ttf",
            "/System/Library/Fonts/Helvetica.ttc",
            "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
            "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf",
            "arialbd.ttf",
        ]
        if bold
        else [
            "C:/Windows/Fonts/segoeui.ttf",
            "C:/Windows/Fonts/arial.ttf",
            "/System/Library/Fonts/Helvetica.ttc",
            "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
            "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
            "arial.ttf",
        ]
    )
    for path in candidates:
        try:
            return ImageFont.truetype(path, size)
        except OSError:
            continue
    return ImageFont.load_default()


def configure_cycles_gpu(
    scene=None,
    *,
    samples: int | None = None,
    adaptive_threshold: float | None = None,
    use_denoising: bool = True,
    device_priority: tuple[str, ...] = ("CUDA", "OPTIX", "HIP", "ONEAPI", "METAL"),
) -> str:
    """Enable Cycles with the fastest available GPU backend (preferring CUDA over OptiX) or CPU."""
    import bpy

    target_scene = scene or bpy.context.scene
    target_scene.render.engine = "CYCLES"
    if samples is not None:
        target_scene.cycles.samples = samples
    if adaptive_threshold is not None:
        target_scene.cycles.use_adaptive_sampling = True
        target_scene.cycles.adaptive_threshold = adaptive_threshold
    target_scene.cycles.use_denoising = use_denoising

    backend = "CPU"
    try:
        prefs = bpy.context.preferences.addons["cycles"].preferences
        for dev_type in device_priority:
            try:
                prefs.compute_device_type = dev_type
                prefs.get_devices()
                gpu_devices = [d for d in prefs.devices if d.type == dev_type]
                if gpu_devices:
                    for dev in prefs.devices:
                        dev.use = dev.type == dev_type
                    target_scene.cycles.device = "GPU"
                    backend = f"GPU ({dev_type})"
                    break
            except Exception:
                continue
        else:
            target_scene.cycles.device = "CPU"
    except Exception:
        target_scene.cycles.device = "CPU"
    return backend


def asset_by_name(manifest: dict, name: str) -> dict:
    """Return a PDB asset entry from the canonical manifest by its display name."""
    for asset in manifest.get("pdb_assets", []):
        if asset.get("name") == name:
            return asset
    raise KeyError(f"Unknown PDB asset: {name}")


def validate_manifest() -> dict:
    """Load and validate the single tracked canonical manifest."""
    if not MANIFEST_PATH.exists():
        raise FileNotFoundError(f"Missing canonical manifest: {MANIFEST_PATH}")
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    expected_outputs = {
        "blend": "outputs/canonical/gene_expression_surface_style.blend",
        "preview": "outputs/canonical/preview_gene_expression_surface_style.png",
        "report": "outputs/canonical/gene_expression_surface_scene_report.json",
    }
    if manifest.get("outputs") != expected_outputs:
        raise ValueError(f"Canonical manifest outputs do not match {expected_outputs}")
    return manifest


# Backwards-compatible alias retained for callers expecting the historical name.
write_manifest = validate_manifest


def main() -> int:
    parser = argparse.ArgumentParser(description="Shared utilities and canonical manifest validator.")
    parser.add_argument("--validate-manifest", action="store_true", help="Validate src/scene_manifest.json.")
    args = parser.parse_args()
    if args.validate_manifest or len(sys.argv) == 1:
        manifest = validate_manifest()
        print(json.dumps({"manifest": str(MANIFEST_PATH), "title": manifest["title"]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
