# Changelog

All notable features and deliverables for this repository are documented here.

## [0.1.0] - 2026-12-09

Initial public release of **Gene regulation at scale in 3D**, modeling transcriptional and post-transcriptional regulation of the human *ACTB* (β-actin) gene at a single shared physical scale from 23 experimental RCSB PDB structures.

### Canonical 3D scene and stills
- Built a scale-accurate Blender scene (1 nm = 0.4 mm) covering 3,954 bp of genomic DNA (500 bp promoter + 3,454 bp gene), transcription factors, a wrapped nucleosome, RNA polymerase II, a splicing and nuclear export break, 1,932 nt of mature mRNA (including an 80 nt poly(A) tail), RNA-binding proteins, a docked native human 80S ribosome (4UG0) with nascent polypeptide and tRNA (4TNA), a folded compact mRNA conformation, and the 375 aa β-actin protein (1J6Z).
- Authored a single shared sRGB-to-linear color pipeline (`src/canonical/palette.py`) using the "Glacier Sky to Apricot-Coral to Crimson" palette under AgX Punchy tone mapping on a Deep-Slate studio vignette, with cavity ambient occlusion and subtle subsurface scattering.
- Rendered the canonical overview and six shared-scale 20 nm orthographic detail panels (title-free images with clickable RCSB captions in `docs/canonical-scene.md`).

### Cinematic flythrough and interactive web showcase
- Built a 66-second 720p (1280 × 720, 24 fps, 64 Cycles samples) flythrough with chiaroscuro 3-point rim lighting, continuous shallow depth of field, and camera-relative blue-slate atmospheric depth haze (`docs/media/flythrough.mp4` and `docs/images/flythrough/flythrough-preview.gif`).
- Exported a Draco-compressed Three.js web model (`docs/media/scene.glb`, 7.0 MB) alongside full-resolution Sketchfab GLB/FBX packages.
- Published the GitHub Pages interactive showcase (`docs/index.html`) pairing the flythrough player (with station jumps, pause-preserving scrubbing, "Pause at next station" toggle, and color legend) with an interactive Three.js orbit viewer.

### 3D-printable molecular sculptures
- **Resin specimen plaque (v2, 1 nm = 1.5 mm, 196 × 196 × 48 mm):** Single-piece watertight MSLA/SLA relief plaque combining all-atom B-DNA, unspliced pre-mRNA, mature mRNA, and 22 protein complexes on a 4×4 waffle-recessed matte black base. Includes a full-resolution STL (1.85M triangles), a thickness-preserving 950k STL, a 3D Cycles wall-thickness heatmap audit, a technical outline legend, desk renders with 1:1 physical scale props, and four painting reference palettes.
- **Modular nylon prototype (v1, 1 nm = 1.0 mm):** Earlier eight-piece plug-together SLS/MJF PA11-HP sculpture with hidden internal joints, flat-packed build plate, wall-thickness audits, and 3D voxel finite-element stress checks.

### Cross-platform pipeline, documentation, and verification
- Unified all workflows under a single cross-platform Python CLI (`build.py`) supporting Windows, macOS, and Linux, with consolidated `src/`, `assets/`, `docs/`, `tests/`, and `outputs/` directories.
- Authored public documentation across `README.md` and four subpages (`docs/canonical-scene.md`, `docs/3d-printing.md`, `docs/workflow.md`, `docs/references.md`) with a matching dark-theme 2D origin collage.
- Added automated unit tests and background Blender scene-presentation validation (`python build.py test --validate-scenes`).
