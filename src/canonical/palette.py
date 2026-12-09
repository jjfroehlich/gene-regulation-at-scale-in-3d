#!/usr/bin/env python3
"""Shared sRGB-to-linear color palette and color-management constants.

All colors are authored as perceptual sRGB hex codes and converted to
scene-referred linear RGBA via ``hex_to_linear()`` so Blender Cycles,
the flythrough animation, the v2 3D-print renders, and glTF/Three.js
exports share identical pigment hues without sRGB/linear drift.

Canonical palette (Winner — Finalist 1): Glacier Sky -> Apricot-Coral -> Crimson.
All four Grand Finalists are exported for the v2 plaque 4-palette reference sheet.
"""

from __future__ import annotations

CANONICAL_VIEW_TRANSFORM = "AgX"
CANONICAL_LOOK = "Punchy"
CANONICAL_EXPOSURE = 0.55
CANONICAL_FILL_STRENGTH = 0.34

# Deep-Slate studio vignette (center -> outer edges)
WORLD_VIGNETTE_CENTER_HEX = "#2a3546"
WORLD_VIGNETTE_EDGE_HEX = "#111620"
WORLD_BG_HEX = "#141a24"


def srgb_to_linear_channel(c: float) -> float:
    """Convert a single sRGB channel [0, 1] to scene-referred linear."""
    if c <= 0.04045:
        return c / 12.92
    return ((c + 0.055) / 1.055) ** 2.4


def hex_to_linear(hex_str: str, alpha: float = 1.0) -> tuple[float, float, float, float]:
    """Convert an sRGB hex color (e.g. '#74b4e3') to linear RGBA."""
    h = hex_str.lstrip("#")
    r = int(h[0:2], 16) / 255.0
    g = int(h[2:4], 16) / 255.0
    b = int(h[4:6], 16) / 255.0
    return (
        srgb_to_linear_channel(r),
        srgb_to_linear_channel(g),
        srgb_to_linear_channel(b),
        float(alpha),
    )


# Canonical Palette — Finalist 1: Glacier Sky -> Apricot-Coral -> Crimson
CANONICAL_HEX: dict[str, str] = {
    # Genomic DNA: unified glacier/sky-blue family separated by luminance
    "dna_promoter_blue": "#b2dcf7",
    "dna_exon_orange": "#74b4e3",
    "dna_intron_olive": "#3c628a",
    "dna_orange": "#74b4e3",
    "dna_dark": "#315275",
    "dna_guide_amber": "#b2dcf7",
    "guide_orange": "#f5dfa0",
    # Mature mRNA: unified warm apricot-coral family
    "mrna_5utr": "#e8c69b",
    "mrna_cds": "#f2804b",
    "mrna_3utr": "#dbb588",
    "mrna_polya": "#f7f0e1",
    "olive": "#e8c69b",
    "orange": "#f2804b",
    "yellow_olive": "#dbb588",
    "polya_pearl": "#f7f0e1",
    # Structural / functional RNAs (rRNA, tRNA, guide RNA): luminous champagne-gold
    "rna_gold": "#f5dfa0",
    "rna_red": "#f2804b",
    "ribosome_red": "#f5dfa0",
    "rna_guide_orange": "#f5dfa0",
    # DNA-bound machinery: analogous sky-glacier & sea-glass tones
    "protein_context_slate": "#9fc4de",
    "protein_uniform_slate": "#9fc4de",
    "pol_green": "#4e9ad4",
    "histone_green": "#73bec4",
    "cas9_blue": "#8cb4d1",
    "tf_cyan": "#9fc4de",
    "tf_lavender": "#b3d2e8",
    "tf_purple": "#8bb3cf",
    # mRNA-bound machinery & translation: warm blush-terracotta & calm seafoam RBPs
    "ribosome_blue": "#de8e80",
    "ago_pink": "#d68d89",
    "rbp_purple": "#8ec4bc",
    "mcp_blue": "#7eb5ad",
    "rfp_red": "#e36d70",
    # Hero gene product: coral-crimson β-Actin & nascent polypeptide
    "protein_product_coral": "#f04340",
    "actin_blue": "#f04340",
    # Crisp light typography and scale lines on deep-slate studio ground
    "label_grey": "#c4d0de",
    "scale_grey": "#a6b5c7",
    "black": "#f2f6fa",
}

# Backwards-compatible alias
GOODSELL_CANONICAL_HEX = CANONICAL_HEX

CANONICAL_MATERIAL_COLORS: dict[str, tuple[float, float, float, float]] = {
    key: hex_to_linear(val) for key, val in CANONICAL_HEX.items()
}

CANONICAL_WORLD_COLOR: tuple[float, float, float, float] = hex_to_linear(WORLD_BG_HEX)
CANONICAL_VIGNETTE_CENTER: tuple[float, float, float, float] = hex_to_linear(WORLD_VIGNETTE_CENTER_HEX)
CANONICAL_VIGNETTE_EDGE: tuple[float, float, float, float] = hex_to_linear(WORLD_VIGNETTE_EDGE_HEX)
CANONICAL_BACKDROP_TOP_LEFT: tuple[float, float, float, float] = hex_to_linear("#161d28")
CANONICAL_BACKDROP_TOP_RIGHT: tuple[float, float, float, float] = hex_to_linear("#111620")
CANONICAL_BACKDROP_BOTTOM_LEFT: tuple[float, float, float, float] = hex_to_linear("#18202c")
CANONICAL_BACKDROP_BOTTOM_RIGHT: tuple[float, float, float, float] = hex_to_linear("#111620")

# ==============================================================================
# 4 GRAND FINALIST PALETTES FOR THE v2 3D-PRINTED SPECIMEN PLAQUE
# ==============================================================================

V2_PLAQUE_FINALIST_1_HEX: dict[str, str] = {
    "sc_plinth_slate": "#191d24",
    "sc_scalebar": "#8893a3",
    "sc_dna_promoter": "#b2dcf7",
    "sc_dna_exon": "#74b4e3",
    "sc_dna_intron": "#3c628a",
    "sc_pre_mrna_exon": "#eda664",
    "sc_pre_mrna_intron": "#647a94",
    "sc_mrna_5utr": "#e8c69b",
    "sc_mrna_cds": "#f2804b",
    "sc_mrna_3utr": "#dbb588",
    "sc_mrna_polya": "#f7f0e1",
    "sc_protein_context": "#9fc4de",
    "sc_protein_nucleosome": "#73bec4",
    "sc_protein_pol2": "#4e9ad4",
    "sc_protein_spliceosome": "#7b8fbd",
    "sc_ribo_60s": "#d98679",
    "sc_ribo_40s": "#ebb0a2",
    "sc_ribo_60s_rrna": "#f5dfa0",
    "sc_ribo_40s_rrna": "#faebbc",
    "sc_protein_tric": "#7cb5c4",
    "sc_protein_tric_b": "#a4cfd9",
    "sc_protein_rbp": "#8ec4bc",
    "sc_protein_ago": "#d68d89",
    "sc_actin_coral": "#f04340",
}

V2_PLAQUE_FINALIST_2_HEX: dict[str, str] = {
    "sc_plinth_slate": "#181c22",
    "sc_scalebar": "#848e9e",
    "sc_dna_promoter": "#96b8eb",
    "sc_dna_exon": "#5d82c9",
    "sc_dna_intron": "#364673",
    "sc_pre_mrna_exon": "#52b8ad",
    "sc_pre_mrna_intron": "#39696e",
    "sc_mrna_5utr": "#b8d48c",
    "sc_mrna_cds": "#e8be54",
    "sc_mrna_3utr": "#c7ae69",
    "sc_mrna_polya": "#f2ebd4",
    "sc_protein_context": "#7d96d1",
    "sc_protein_nucleosome": "#599ec2",
    "sc_protein_pol2": "#4ea8c4",
    "sc_protein_spliceosome": "#4a9ca3",
    "sc_ribo_60s": "#d97855",
    "sc_ribo_40s": "#ed9f7e",
    "sc_ribo_60s_rrna": "#f2d680",
    "sc_ribo_40s_rrna": "#fae6a2",
    "sc_protein_tric": "#d49b72",
    "sc_protein_tric_b": "#e6bc9c",
    "sc_protein_rbp": "#8ec288",
    "sc_protein_ago": "#b5c47c",
    "sc_actin_coral": "#eb3d38",
}

V2_PLAQUE_FINALIST_3_HEX: dict[str, str] = {
    "sc_plinth_slate": "#191720",
    "sc_scalebar": "#888596",
    "sc_dna_promoter": "#c6b5e8",
    "sc_dna_exon": "#8b72bd",
    "sc_dna_intron": "#42355c",
    "sc_pre_mrna_exon": "#d98c84",
    "sc_pre_mrna_intron": "#69566e",
    "sc_mrna_5utr": "#e3bfa8",
    "sc_mrna_cds": "#f2935c",
    "sc_mrna_3utr": "#d4ac94",
    "sc_mrna_polya": "#f7efe1",
    "sc_protein_context": "#9e8cc4",
    "sc_protein_nucleosome": "#7d6ba6",
    "sc_protein_pol2": "#786dc2",
    "sc_protein_spliceosome": "#946b94",
    "sc_ribo_60s": "#cf726b",
    "sc_ribo_40s": "#e8a095",
    "sc_ribo_60s_rrna": "#f5d782",
    "sc_ribo_40s_rrna": "#fae4a2",
    "sc_protein_tric": "#b88ca8",
    "sc_protein_tric_b": "#d4b0c7",
    "sc_protein_rbp": "#c49994",
    "sc_protein_ago": "#cc8796",
    "sc_actin_coral": "#ff4842",
}

V2_PLAQUE_FINALIST_4_HEX: dict[str, str] = {
    "sc_plinth_slate": "#1b171b",
    "sc_scalebar": "#848e9e",
    "sc_dna_promoter": "#ebb5bd",
    "sc_dna_exon": "#c46472",
    "sc_dna_intron": "#5e2d3b",
    "sc_pre_mrna_exon": "#d9a25f",
    "sc_pre_mrna_intron": "#735a54",
    "sc_mrna_5utr": "#a3d9ce",
    "sc_mrna_cds": "#58c4c2",
    "sc_mrna_3utr": "#87c4bc",
    "sc_mrna_polya": "#e6f5f5",
    "sc_protein_context": "#bd8892",
    "sc_protein_nucleosome": "#a66d7a",
    "sc_protein_pol2": "#cf9078",
    "sc_protein_spliceosome": "#b89672",
    "sc_ribo_60s": "#6096bd",
    "sc_ribo_40s": "#96c2de",
    "sc_ribo_60s_rrna": "#c7ebe8",
    "sc_ribo_40s_rrna": "#dff5f3",
    "sc_protein_tric": "#6b92bd",
    "sc_protein_tric_b": "#99b8db",
    "sc_protein_rbp": "#82bab8",
    "sc_protein_ago": "#8cb2c4",
    "sc_actin_coral": "#38d9f5",
}


def _linearize_dict(hex_map: dict[str, str]) -> dict[str, tuple[float, float, float, float]]:
    return {k: hex_to_linear(v) for k, v in hex_map.items()}


V2_PLAQUE_PRIMARY_LINEAR = _linearize_dict(V2_PLAQUE_FINALIST_1_HEX)
V2_PLAQUE_GOODSELL_HEX = V2_PLAQUE_FINALIST_1_HEX
V2_PLAQUE_GOODSELL_LINEAR = V2_PLAQUE_PRIMARY_LINEAR

V2_PLAQUE_FINALIST_PALETTES: list[tuple[str, str, str, dict[str, tuple[float, float, float, float]], float]] = [
    (
        "glacier_apricot",
        "A — Glacier Sky → Apricot-Coral → Crimson",
        "Canonical palette · Sky-blue DNA/chromatin, apricot pre-mRNA/mRNA, blush-terracotta 80S & crimson β-actin",
        _linearize_dict(V2_PLAQUE_FINALIST_1_HEX),
        0.0,
    ),
    (
        "spectral_arc",
        "B — Perceptual Spectral Arc",
        "Full perceptual spectrum · Indigo DNA, teal splicing, sage/gold mRNA, apricot 80S & crimson β-actin",
        _linearize_dict(V2_PLAQUE_FINALIST_2_HEX),
        0.0,
    ),
    (
        "twilight_violet",
        "C — Twilight Violet → Sunset Apricot → Coral",
        "Plum/amethyst DNA, rose-peach pre-mRNA, sunset apricot mRNA, rose/gold 80S & bright coral β-actin",
        _linearize_dict(V2_PLAQUE_FINALIST_3_HEX),
        0.0,
    ),
    (
        "merlot_icecyan",
        "D — Merlot-Rose → Amber → Ice-Cyan",
        "Warm-to-cool inversion · Wine/rose DNA, amber splicing, aqua mRNA, glacier 80S & ice-cyan β-actin",
        _linearize_dict(V2_PLAQUE_FINALIST_4_HEX),
        0.0,
    ),
]
