# v1 MJF Nylon Prototype (8-Piece Modular Kit)

This folder preserves the reproducible **v1 3D-printable prototype** derived directly from the canonical visualization scene (`outputs/canonical/gene_expression_surface_style.blend`, read-only) at exact **`1 nm = 1 mm`** (`2.5×` canonical scale).

## Physical Print Specs
- **Ordered & printed via:** JLC3DP — **HP MJF Nylon (`PA11-HP`)**
- **Assembled bounding box:** `278.7 × 157.1 × 149.6 mm`
- **Kit layout:** 8 watertight, cavity-free modular STLs (`outputs/print/v1_mjf_prototype/modules/`):
  - `01a_dna_base_left.stl`, `01b_dna_base_right.stl`
  - `02a_mrna_pol_to_ago.stl`, `02b_mrna_ago_to_ribo.stl`
  - `03_ribosome_80s_complex.stl`, `04_ribosome_support_arch.stl`
  - `05a_compact_mrna.stl`, `05b_actin_protein.stl` (sprued 2× pair)

## Reproduce
```bash
python build.py print-v1 --render-preview
```

## Prototype Lessons Learned (Informing v2)
- Printed cleanly on the first MJF `PA11-HP` run with zero breakage or DFM rejections.
- Aggressive morphological closing (`smooth_protein_crevices()`) + MJF powder grain softened fine molecular crevices; **v2** targets **high-detail MSLA / LCD resin** with un-smoothed PyMOL molecular surfaces.
- Artificial cross-tubes and the external ribosome support arch are visually distracting; **v2** replaces them with self-supporting sculptural geometry (layered periodic touch-points or a *2001*-style monolith/plinth).
