# Flythrough Animation

The active delivery is a **66-second dark molecular flythrough** at **1280 × 720, 64 Cycles samples, 24 fps** (1,585 frames). It follows the curated camera route through the DNA promoter, transcription factors, nucleosome, RNA polymerase II, mRNA-binding proteins, the native-docked human 80S ribosome (`4UG0`), compact mRNA, and the final Actin protein product.

---

## Run

```bash
python build.py flythrough
```

Denoising is enabled (`adaptive_threshold = 0.035`), motion blur is disabled, and GPU selection is automatic (with CPU fallback). Requires Blender 5.1+, Python 3.11+, FFmpeg, and FFprobe (Windows, macOS, or Linux).

### Common Flags
- `--smoke-test`: render storyboard checkpoint frames only (fast visual check).
- `--skip-video-render`: build and validate the staged `.blend` without rendering frames.
- `--refresh-gallery`: regenerate `outputs/animation/index.html` and `docs/index.html` without re-rendering.
- `--skip-readme-gif`: omit regenerating `docs/images/flythrough/flythrough-preview.gif`.
- `--duration-seconds`, `--fps`, `--resolution-x`, `--resolution-y`: override defaults (`66`, `24`, `1280`, `720`).

---

## Single-Pass Pipeline & Resumable Staging

`src/animation/run_dark_pipeline.py` builds the dark flythrough scene in a **single pass** (`build_flythrough_animation.py --single-pass-dark`) directly from `outputs/canonical/gene_expression_surface_style.blend` into `outputs/animation/staging/`:

- Completed PNG frames in `outputs/animation/staging/frames/` resume automatically on repeated runs when the input/code signature matches.
- Changed signatures archive the previous staging folder before rebuilding.
- Once all 1,585 frames are rendered and verified with `ffprobe`, the pipeline publishes `outputs/animation/flythrough_animation.blend`, `flythrough_animation_720p.mp4`, the contact sheet, `docs/media/flythrough.mp4`, `docs/images/flythrough/flythrough-preview.gif`, and `docs/index.html`.

---

## Validation

Validate the saved scenes without re-rendering:

```bash
python build.py test --validate-scenes
```
