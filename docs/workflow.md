[← Overview](../README.md)

# Workflow and build guide

All builds run on Windows, macOS, and Linux through a single root CLI (`build.py`).

## Prerequisites

- Blender 5.1 or newer (auto-detected on Windows, macOS, and Linux, or pass `--blender-exe`).
- Python 3.11 or newer (`Pillow` and `numpy` are needed only for 3D-print sheet and heatmap generation).
- FFmpeg and FFprobe on `PATH` (for animation MP4 and GIF encoding).
- PyMOL (optional, needed only when re-exporting molecular surfaces from raw RCSB mmCIF files).

## Build commands

Run all commands from the repository root.

### Canonical scene, stills, and web 3D model

```bash
# Fast rebuild reusing tracked reduced molecular surfaces
python build.py canonical --export-web

# Faster 64-sample preview stills
python build.py canonical --preview --export-web

# Full rebuild from RCSB downloads and PyMOL surface exports
python build.py canonical --full-rebuild --export-web
```

Final renders use 256 Cycles samples with denoising (`AgX`, punchy look, GPU with CPU fallback). Outputs go to `outputs/canonical/`, refreshing `docs/images/canonical/*.jpg`, `docs/media/scene.glb` (Draco-compressed for Three.js), and full-resolution Sketchfab exports under `outputs/sketchfab/`.

### Flythrough animation and interactive showcase

```bash
python build.py flythrough
```

This renders the 66-second flythrough from `outputs/canonical/gene_expression_surface_style.blend` at 1280 × 720, 64 samples, 24 fps (1,585 frames). Completed frames are reused on reruns, and the build updates `docs/media/flythrough.mp4`, `docs/images/flythrough/flythrough-preview.gif`, and `docs/index.html`. Optional flags: `--smoke-test`, `--skip-video-render`, `--skip-readme-gif`, and `--refresh-gallery`.

### 3D-printable sculptures

```bash
# Resin specimen plaque, visuals, legend, palettes, and MSLA DFM audit
python build.py print-v2 --publish-docs

# To export split kits (modular socketed board + 4 separate parts for printing on smaller printers)
python build.py print-v2 --split-kits

# Earlier eight-piece modular nylon kit, thickness audit, and voxel FEA
python build.py print-v1 --render-preview
```

Both exporters read `outputs/canonical/gene_expression_surface_style.blend` without modifying it and write meshes, renders, and audit JSON reports under `outputs/print/`.

### Molecular asset preparation

RCSB mmCIF downloads, PyMOL solvent-excluded surface exports (1.4 Å probe radius), and Blender mesh reduction run through `build.py assets` (`src/canonical/prepare_surface_assets.py`):

```bash
python build.py assets --step fetch --v2-extra
python build.py assets --step export --v2-extra
python build.py assets --step reduce --v2-extra
```

## Tests and validation

```bash
python build.py test --validate-scenes
```

This runs the unit tests (`tests/`) and checks saved canonical scene layout, scale bars, and label margins in background Blender (`outputs/validation/presentation.json`).

## Repository structure

| Path | Contents |
| :--- | :--- |
| `build.py` | Cross-platform CLI entry point for all workflows |
| `src/` | Scene manifest (`scene_manifest.json`) and Python modules for `canonical/`, `animation/`, and `printing/` |
| `assets/` | Tracked RCSB mmCIF structures, reduced PyMOL OBJ surfaces, animation baseline assets, and 2D collage source |
| `docs/` | Public Markdown pages, interactive GitHub Pages showcase, and web-sized images/media |
| `tests/` | Automated unit tests and Blender scene-presentation checks |
| `outputs/` | Git-ignored local builds (`.blend`, `.stl`, `.mp4`, full-res PNGs, and reports) |
