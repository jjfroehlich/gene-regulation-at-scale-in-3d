# v2 Complete Central Dogma Knolling Plaque (MSLA / Full-Color)

This folder builds the flagship **v2 museum-grade 3D-printable specimen plaque** at exact **`1 nm = 1.5 mm`** (`1 Å = 0.15 mm`, `0.00%` contour error) using un-smoothed **PyMOL all-atom `1.4 Å` solvent-excluded surfaces** for all **22 protein complexes** and all **3 nucleic acid stages** (`1BNA` B-DNA and ssRNA).

## Physical Print Specs
- **Dimensions:** `196.0 × 196.0 × 48.08 mm` (single-piece plaque, `5.0 mm` matte obsidian board with open `4×4` waffle-recessed back)
- **Layout:** `R2-A` Diagonal S-Curve — equal-width (`~82 mm`) nucleic acid blocks on the left (`5′ → 3′`: DNA `3,954 bp` → pre-mRNA `3,454 nt` → mature mRNA `1,932 nt` incl. `80 nt` poly(A) + hero `β-Actin`) and 21 machinery complexes on the right (adding `5YZG` Spliceosome, `6LTJ` BAF+Nucleosome, `7LUM` TRiC/CCT, `1H2V` CBC, `1VOL` TBP+TFIIB, and `5YEL` CTCF).
- **Verified DFM (`PASS_PRINT_SHOP_READY`):** `1,850,000` tris (`92.5 MB`), `155.87 cm³` (`~179.3 g`), `watertight = True`, `0` non-manifold edges, `0` trapped cavities, `p01 = 0.51 mm`, `p05 = 0.64 mm`, `median = 2.37 mm`, `77.27% >= 1.00 mm`.

## Scripts (5 Files)
- `scale_sculpture_core.py` — Shared Blender geometry, PyMOL nucleic tiling, multi-component AO materials, watertight STL export, and desk studio setup.
- `build_knolling_complete_sculpture.py` — Builds `knolling_complete_sculpture.blend`, `idea_f_knolling_complete_msla.stl`, desk/macro/top renders, and JSON report.
- `export_knolling_split_kits.py` — Splits `knolling_complete_sculpture.blend` into multi-part kits for smaller or multi-color printers (`knolling_modular_kit/` socketed board + 22-complex sprue, and `knolling_small_printer_kit/` 4 interlocking board quadrants + 2 compact sprue plates).
- `render_v2_visuals.py` — Unified CLI for B&W technical outline legend (`legend-blender` / `legend-compose`), 4 painting palettes A–D (`palettes-blender`), 2×2 showcase sheets (`sheet` / `compose-all`), and `docs/images/print/` JPEG export (`publish-docs`).
- `check_msla_dfm.py` — Automated voxel wall-thickness, cavity, overhang, and peel-force audit + 3D Cycles heatmap renderer + thickness-preserving 950k STL builder.

## Reproduce
```bash
# Full end-to-end build, visuals, sheets, and MSLA DFM audit
python build.py print-v2

# Also export split kits (modular socketed board + 4-quadrant small-printer kit)
python build.py print-v2 --split-kits

# Also publish web-optimized JPEGs to docs/images/print/
python build.py print-v2 --publish-docs
```

See [docs/3d-printing.md](../../../docs/3d-printing.md) for the full visual gallery, painting palettes, and DFM heatmaps.
