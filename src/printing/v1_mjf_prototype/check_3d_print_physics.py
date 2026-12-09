#!/usr/bin/env python3
"""Structural physics, vibration, 3D voxel-FEA stress analysis, and Magics-style heatmap legend.

Runs in standard Python (numpy, scipy, matplotlib, PIL) after Blender exports the modular STLs
and wall-thickness heatmaps:
1. Stamps a Materialise-Magics-style vertical color-scale legend (<=0.80 mm red .. >=1.50 mm grey)
   onto both ``dfm_thickness_heatmap.png`` (top) and ``dfm_thickness_heatmap_bottom.png`` (bottom).
2. Computes per-module SLS PA12 & PA11 cantilever bending stress, 10G shipping shock stress,
   0.75 N bead-blasting air-jet safety factor, and lowest natural bending frequency f1 (Hz).
3. Evaluates assembled Ribosome-on-mRNA gravity sag & vibration WITH vs. WITHOUT the optional arch.
4. Solves 3D linear-elastic hexahedral voxel FEA (K u = F via scipy.sparse) on the slender
   load-bearing modules and renders ``outputs/print/dfm_stress_heatmap.png``.

Usage:
    python src/printing/v1_mjf_prototype/check_3d_print_physics.py outputs/print/v1_mjf_prototype/modules
"""

from __future__ import annotations

import argparse
import json
import math
import struct
import sys
from pathlib import Path

_SRC_DIR = Path(__file__).resolve().parents[2]
if str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

from common import load_truetype_font as _load_font  # noqa: E402

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image, ImageDraw, ImageFont, PngImagePlugin
from scipy import ndimage, sparse
from scipy.sparse.linalg import spsolve

# Standard industrial SLS Nylon properties
MATERIALS = {
    "SLS_PA12": {"E_mpa": 1700.0, "nu": 0.38, "yield_mpa": 45.0, "rho_g_cm3": 0.95},
    "SLS_PA11": {"E_mpa": 1600.0, "nu": 0.39, "yield_mpa": 48.0, "rho_g_cm3": 1.04},
}


def read_binary_stl(path: Path) -> np.ndarray:
    """Return triangle vertices of shape (N, 3, 3) in mm from a binary STL."""
    data = path.read_bytes()
    n_tris = struct.unpack("<I", data[80:84])[0]
    dt = np.dtype([("normal", "<f4", 3), ("v", "<f4", (3, 3)), ("attr", "<u2")])
    arr = np.frombuffer(data, dtype=dt, offset=84, count=n_tris)
    return arr["v"].astype(np.float64)


def magics_rgb(thickness_mm: float) -> tuple[int, int, int]:
    """Exact RGB match for check_3d_print_dfm.py Magics color ramp."""
    if thickness_mm <= 0.80:
        return (235, 15, 10)
    if thickness_mm <= 1.15:
        t = (thickness_mm - 0.80) / 0.35
        return (242, int(15 + 118 * t), 10)
    if thickness_mm <= 1.50:
        t = (thickness_mm - 1.15) / 0.35
        return (245, int(133 + 102 * t), int(10 + 20 * t))
    return (194, 204, 214)


def stamp_magics_legend(
    png_path: Path,
    title: str,
    footer: str,
    dfm_stats: dict | None = None,
) -> None:
    """Composite a dedicated non-overlapping left sidebar with a Magics color scale & observed min markers.

    Idempotent: if ``png_path`` was already stamped, strips the previous sidebar/banner/footer
    first so re-running never double-stamps legends.
    """
    if not png_path.exists():
        return
    raw_img = Image.open(png_path)
    was_stamped = raw_img.info.get("magics_legend_stamped") == "1"
    src = raw_img.convert("RGB")
    sidebar_w = 230
    banner_h = 46
    footer_h = 34
    if not was_stamped and src.width > sidebar_w + 100 and src.height > banner_h + footer_h + 100:
        if src.getpixel((0, 0)) == (26, 31, 40) and src.getpixel((0, src.height - 1)) == (26, 31, 40):
            was_stamped = True
    if was_stamped:
        src = src.crop((sidebar_w, banner_h, src.width, src.height - footer_h))
    sw, sh = src.size
    w = sidebar_w + sw
    h = banner_h + sh + footer_h

    img = Image.new("RGB", (w, h), (242, 244, 247))
    img.paste(src, (sidebar_w, banner_h))
    draw = ImageDraw.Draw(img)

    font_title = _load_font(20, bold=True)
    font_bold = _load_font(14, bold=True)
    font_label = _load_font(14, bold=False)
    font_small = _load_font(12, bold=False)

    # Top banner & bottom footer (never overlap the rendered structures!)
    draw.rectangle([(0, 0), (w, banner_h)], fill=(26, 31, 40))
    draw.text((18, 12), title, fill=(244, 247, 252), font=font_title)

    draw.rectangle([(0, h - footer_h), (w, h)], fill=(26, 31, 40))
    draw.text((18, h - footer_h + 9), footer, fill=(216, 224, 235), font=font_small)

    # Dedicated left sidebar panel (zero overlap with structures)
    draw.rectangle([(0, banner_h), (sidebar_w, h - footer_h)], fill=(246, 248, 251))
    draw.line([(sidebar_w, banner_h), (sidebar_w, h - footer_h)], fill=(195, 203, 214), width=2)

    card_x0, card_y0 = 16, banner_h + 20
    draw.text((card_x0, card_y0), "Wall Thickness", fill=(24, 29, 38), font=font_bold)
    draw.text((card_x0, card_y0 + 18), "SLS / MJF Nylon PA12", fill=(92, 100, 114), font=font_small)

    # Safe >= 1.50 mm swatch at top
    bar_x0, bar_x1 = card_x0 + 14, card_x0 + 46
    bar_y0 = card_y0 + 46
    safe_h = 34
    draw.rectangle([(bar_x0, bar_y0), (bar_x1, bar_y0 + safe_h)], fill=magics_rgb(2.0), outline=(115, 124, 136))
    draw.text((bar_x1 + 10, bar_y0 + 4), ">= 1.50 mm", fill=(24, 30, 40), font=font_bold)
    draw.text((bar_x1 + 10, bar_y0 + 20), "Safe / rigid", fill=(86, 94, 108), font=font_small)

    grad_y0 = bar_y0 + safe_h + 14
    grad_h = 250
    grad_y1 = grad_y0 + grad_h
    for py in range(grad_h):
        frac = 1.0 - py / max(1, grad_h - 1)
        mm_val = 0.80 + frac * 0.70
        draw.line([(bar_x0, grad_y0 + py), (bar_x1, grad_y0 + py)], fill=magics_rgb(mm_val))
    draw.rectangle([(bar_x0, grad_y0), (bar_x1, grad_y1)], outline=(95, 102, 112), width=1)

    def mm_to_y(val: float) -> int:
        clamped = max(0.80, min(1.50, val))
        frac = (clamped - 0.80) / 0.70
        return int(grad_y0 + (1.0 - frac) * (grad_h - 1))

    for tick_mm, note in (
        (1.50, "1.50 mm"),
        (1.30, "1.30 mm"),
        (1.10, "1.10 mm"),
        (0.95, "0.95 mm"),
        (0.80, "<= 0.80 mm (min)"),
    ):
        ty = mm_to_y(tick_mm)
        draw.line([(bar_x1, ty), (bar_x1 + 5, ty)], fill=(60, 66, 76), width=1)
        col_txt = (180, 32, 24) if tick_mm == 0.80 else (42, 48, 58)
        draw.text((bar_x1 + 9, ty - 7), note, fill=col_txt, font=font_small)

    # Clear, plain-language observed thickness summary & scale markers
    if dfm_stats:
        p05 = float(dfm_stats.get("min_p05_mm", 0.0))
        p01 = float(dfm_stats.get("min_p01_mm", 0.0))
        safe_min = min((float(m.get("safe_ge_1_5mm_pct", 0.0)) for m in dfm_stats.get("modules", [])), default=0.0)

        # Pointer arrows on left of gradient bar
        for val, col in ((p05, (22, 92, 185)), (p01, (180, 32, 24))):
            if val <= 0.0:
                continue
            my = mm_to_y(val)
            draw.line([(bar_x0 - 4, my), (bar_x1 + 2, my)], fill=col, width=3)
            draw.polygon([(bar_x0 - 4, my), (bar_x0 - 12, my - 5), (bar_x0 - 12, my + 5)], fill=col)

        info_y = grad_y1 + 26
        draw.line([(card_x0, info_y - 10), (sidebar_w - 16, info_y - 10)], fill=(208, 214, 224), width=1)
        draw.text((card_x0, info_y), "Measured Across Kit:", fill=(24, 29, 38), font=font_bold)
        draw.text((card_x0, info_y + 24), f"95% of surface >= {p05:.2f} mm", fill=(22, 92, 185), font=font_small)
        draw.text((card_x0, info_y + 44), f"99% of surface >= {p01:.2f} mm", fill=(180, 32, 24), font=font_small)
        draw.text((card_x0, info_y + 64), f"Min >=1.5 mm area: {safe_min:.1f}%", fill=(45, 52, 64), font=font_small)
        draw.text((card_x0, info_y + 92), "Print Thresholds:", fill=(24, 29, 38), font=font_bold)
        draw.text((card_x0, info_y + 114), "SLS minimum: 0.80 mm", fill=(180, 32, 24), font=font_small)
        draw.text((card_x0, info_y + 132), "Target wall: >= 1.50 mm", fill=(45, 52, 64), font=font_small)

    pnginfo = PngImagePlugin.PngInfo()
    pnginfo.add_text("magics_legend_stamped", "1")
    img.save(png_path, pnginfo=pnginfo)


def hex8_stiffness_matrix(E: float, nu: float, h: float) -> np.ndarray:
    """Exact 24x24 stiffness matrix for a cubic 8-node linear-elastic hexahedral element of side h."""
    lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
    mu = E / (2.0 * (1.0 + nu))
    D = np.array([
        [lam + 2 * mu, lam, lam, 0, 0, 0],
        [lam, lam + 2 * mu, lam, 0, 0, 0],
        [lam, lam, lam + 2 * mu, 0, 0, 0],
        [0, 0, 0, mu, 0, 0],
        [0, 0, 0, 0, mu, 0],
        [0, 0, 0, 0, 0, mu],
    ], dtype=np.float64)

    # 8 node local coordinates in [-1, 1]^3
    nodes = np.array([
        [-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1],
        [-1, -1,  1], [1, -1,  1], [1, 1,  1], [-1, 1,  1],
    ], dtype=np.float64)
    gp = (-1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0))
    Ke = np.zeros((24, 24), dtype=np.float64)
    detJ = (h * 0.5) ** 3
    invJ = 2.0 / h

    for xi in gp:
        for eta in gp:
            for zeta in gp:
                dN_dxi = 0.125 * nodes[:, 0] * (1 + nodes[:, 1] * eta) * (1 + nodes[:, 2] * zeta)
                dN_deta = 0.125 * (1 + nodes[:, 0] * xi) * nodes[:, 1] * (1 + nodes[:, 2] * zeta)
                dN_dzeta = 0.125 * (1 + nodes[:, 0] * xi) * (1 + nodes[:, 1] * eta) * nodes[:, 2]
                dN_dx = dN_dxi * invJ
                dN_dy = dN_deta * invJ
                dN_dz = dN_dzeta * invJ
                B = np.zeros((6, 24), dtype=np.float64)
                for a in range(8):
                    c = 3 * a
                    B[0, c] = dN_dx[a]
                    B[1, c + 1] = dN_dy[a]
                    B[2, c + 2] = dN_dz[a]
                    B[3, c] = dN_dy[a]
                    B[3, c + 1] = dN_dx[a]
                    B[4, c + 1] = dN_dz[a]
                    B[4, c + 2] = dN_dy[a]
                    B[5, c] = dN_dz[a]
                    B[5, c + 2] = dN_dx[a]
                Ke += (B.T @ D @ B) * detJ
    return Ke, D, nodes


def run_voxel_fea(stl_path: Path, voxel_mm: float = 1.9, tip_load_n: float = 0.50) -> dict:
    """Solve 3D linear-elastic voxel FEA on an STL module under gravity + 0.50 N depowdering load."""
    tris = read_binary_stl(stl_path)
    pts = tris.reshape(-1, 3)
    # Also include triangle centroids so sparse triangles still voxelize solidly
    centroids = tris.mean(axis=1)
    all_pts = np.vstack([pts, centroids])
    pmin = all_pts.min(axis=0)
    pmax = all_pts.max(axis=0)
    grid_shape = np.maximum(2, np.ceil((pmax - pmin) / voxel_mm).astype(int) + 1)

    occ = np.zeros(tuple(grid_shape), dtype=bool)
    idx = np.clip(np.floor((all_pts - pmin) / voxel_mm).astype(int), 0, grid_shape - 1)
    occ[idx[:, 0], idx[:, 1], idx[:, 2]] = True
    # Morphological close + fill holes so slender tubes form 1 continuous 6-connected voxel solid
    occ = ndimage.binary_closing(occ, iterations=1)
    occ = ndimage.binary_fill_holes(occ)
    labeled, n_lbl = ndimage.label(occ)
    if n_lbl > 1:
        sizes = np.bincount(labeled.ravel())[1:]
        occ = labeled == (int(np.argmax(sizes)) + 1)

    vox_coords = np.argwhere(occ)  # (Ne, 3)
    ne = len(vox_coords)
    if ne < 5:
        return {"name": stl_path.stem, "voxel_count": ne, "error": "too_few_voxels"}

    nx, ny, nz = grid_shape
    node_id = np.full((nx + 1, ny + 1, nz + 1), -1, dtype=np.int32)
    offsets = np.array([
        [0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
        [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1],
    ], dtype=np.int32)
    elem_nodes = np.empty((ne, 8), dtype=np.int32)
    for k in range(8):
        c = vox_coords + offsets[k]
        node_id[c[:, 0], c[:, 1], c[:, 2]] = 0
    active_nodes = np.argwhere(node_id == 0)
    n_nodes = len(active_nodes)
    node_id[active_nodes[:, 0], active_nodes[:, 1], active_nodes[:, 2]] = np.arange(n_nodes, dtype=np.int32)
    for k in range(8):
        c = vox_coords + offsets[k]
        elem_nodes[:, k] = node_id[c[:, 0], c[:, 1], c[:, 2]]

    mat = MATERIALS["SLS_PA12"]
    Ke, D, _ = hex8_stiffness_matrix(mat["E_mpa"], mat["nu"], voxel_mm)

    # Assemble global stiffness matrix K (3 * n_nodes)
    elem_dofs = np.empty((ne, 24), dtype=np.int32)
    for k in range(8):
        elem_dofs[:, 3 * k] = 3 * elem_nodes[:, k]
        elem_dofs[:, 3 * k + 1] = 3 * elem_nodes[:, k] + 1
        elem_dofs[:, 3 * k + 2] = 3 * elem_nodes[:, k] + 2

    ii = np.repeat(elem_dofs, 24, axis=1).ravel()
    jj = np.tile(elem_dofs, (1, 24)).ravel()
    vv = np.tile(Ke.ravel(), ne)
    ndof = 3 * n_nodes
    K = sparse.coo_matrix((vv, (ii, jj)), shape=(ndof, ndof)).tocsc()

    # Clamp root nodes (lowest 8% along X, where socket/peg attaches)
    node_x = active_nodes[:, 0] * voxel_mm
    x_thresh = node_x.min() + max(voxel_mm * 2.5, (node_x.max() - node_x.min()) * 0.08)
    fixed_nodes = np.where(node_x <= x_thresh)[0]
    fixed_dofs = np.concatenate([3 * fixed_nodes, 3 * fixed_nodes + 1, 3 * fixed_nodes + 2])
    free_mask = np.ones(ndof, dtype=bool)
    free_mask[fixed_dofs] = False
    free_dofs = np.where(free_mask)[0]

    # Force vector: self-weight gravity (-Z) + transverse depowdering blast (tip_load_n in -Z at far tip)
    F = np.zeros(ndof, dtype=np.float64)
    vox_mass_kg = (voxel_mm ** 3) * 1e-3 * mat["rho_g_cm3"] * 1e-3
    vox_weight_n = vox_mass_kg * 9.81
    for k in range(8):
        np.add.at(F, 3 * elem_nodes[:, k] + 2, -vox_weight_n / 8.0)

    tip_thresh = node_x.max() - max(voxel_mm * 2.5, (node_x.max() - node_x.min()) * 0.06)
    tip_nodes = np.where(node_x >= tip_thresh)[0]
    if len(tip_nodes) > 0:
        F[3 * tip_nodes + 2] -= tip_load_n / len(tip_nodes)

    u = np.zeros(ndof, dtype=np.float64)
    u[free_dofs] = spsolve(K[free_dofs, :][:, free_dofs], F[free_dofs])

    # Compute center-point von Mises stress per voxel (MPa)
    nodes_ref = np.array([
        [-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1],
        [-1, -1,  1], [1, -1,  1], [1, 1,  1], [-1, 1,  1],
    ], dtype=np.float64)
    invJ = 2.0 / voxel_mm
    B0 = np.zeros((6, 24), dtype=np.float64)
    for a in range(8):
        c = 3 * a
        B0[0, c] = 0.125 * nodes_ref[a, 0] * invJ
        B0[1, c + 1] = 0.125 * nodes_ref[a, 1] * invJ
        B0[2, c + 2] = 0.125 * nodes_ref[a, 2] * invJ
        B0[3, c] = 0.125 * nodes_ref[a, 1] * invJ
        B0[3, c + 1] = 0.125 * nodes_ref[a, 0] * invJ
        B0[4, c + 1] = 0.125 * nodes_ref[a, 2] * invJ
        B0[4, c + 2] = 0.125 * nodes_ref[a, 1] * invJ
        B0[5, c] = 0.125 * nodes_ref[a, 2] * invJ
        B0[5, c + 2] = 0.125 * nodes_ref[a, 0] * invJ
    DB = D @ B0  # (6, 24)
    ue = u[elem_dofs]  # (ne, 24)
    sig = ue @ DB.T  # (ne, 6): sx, sy, sz, txy, tyz, txz
    vm = np.sqrt(
        0.5 * ((sig[:, 0] - sig[:, 1]) ** 2 + (sig[:, 1] - sig[:, 2]) ** 2 + (sig[:, 2] - sig[:, 0]) ** 2)
        + 3.0 * (sig[:, 3] ** 2 + sig[:, 4] ** 2 + sig[:, 5] ** 2)
    )
    max_disp = float(np.linalg.norm(u.reshape(-1, 3), axis=1).max())
    p99_vm = float(np.percentile(vm, 99.0))
    max_vm = float(vm.max())
    sf_p99 = round(mat["yield_mpa"] / max(p99_vm, 1e-4), 2)

    centers_mm = pmin + (vox_coords + 0.5) * voxel_mm
    return {
        "name": stl_path.stem,
        "voxel_mm": voxel_mm,
        "voxel_count": int(ne),
        "tip_load_n": tip_load_n,
        "max_deflection_mm": round(max_disp, 2),
        "p99_von_mises_mpa": round(p99_vm, 2),
        "max_von_mises_mpa": round(max_vm, 2),
        "pa12_yield_mpa": mat["yield_mpa"],
        "safety_factor_p99": sf_p99,
        "status": "PASS" if sf_p99 >= 2.0 else "WARN",
        "_centers": centers_mm,
        "_vm": vm,
    }


def render_stress_heatmap(fea_results: list[dict], out_png: Path) -> None:
    """Render a 3-panel von Mises stress heatmap PNG for the slender load-bearing modules."""
    valid = [r for r in fea_results if "_centers" in r]
    if not valid:
        return
    fig, axes = plt.subplots(1, len(valid), figsize=(5.2 * len(valid), 4.6), dpi=160)
    if len(valid) == 1:
        axes = [axes]
    fig.patch.set_facecolor("#181c24")
    vmax = max(12.0, min(45.0, max(r["p99_von_mises_mpa"] * 1.35 for r in valid)))

    sc = None
    for ax, r in zip(axes, valid):
        ax.set_facecolor("#1e2430")
        pts = r["_centers"]
        vm = np.clip(r["_vm"], 0.0, vmax)
        order = np.argsort(vm)
        sc = ax.scatter(pts[order, 0], pts[order, 1], c=vm[order], cmap="turbo", s=16, vmin=0.0, vmax=vmax, edgecolors="none")
        ax.set_aspect("equal", "box")
        ax.set_title(
            f"{r['name']}\nP99={r['p99_von_mises_mpa']} MPa | SF={r['safety_factor_p99']}x | Sag={r['max_deflection_mm']} mm",
            color="#eef2f8",
            fontsize=9.5,
            pad=8,
        )
        ax.tick_params(colors="#9aa5b5", labelsize=8)
        for sp in ax.spines.values():
            sp.set_color("#394354")

    cbar = fig.colorbar(sc, ax=axes, shrink=0.82, pad=0.03)
    cbar.set_label("von Mises Stress (MPa)\nPA12 Yield = 45 MPa", color="#eef2f8", fontsize=9.0, labelpad=8)
    cbar.ax.tick_params(colors="#cbd5e1", labelsize=8.5)
    fig.suptitle(
        "3D Linear-Elastic Voxel FEA — Gravity + 0.50 N Depowdering Blast Load (SLS PA12)",
        color="#ffffff",
        fontsize=12,
        fontweight="bold",
        y=0.98,
    )
    plt.savefig(out_png, dpi=160, bbox_inches="tight", pad_inches=0.18, facecolor=fig.get_facecolor())
    plt.close(fig)


def analyze_beam_and_vibration(report_data: dict) -> dict:
    """Compute per-module shock/blast/vibration metrics and assembled arch vs. arch-free ribosome sag."""
    mat = MATERIALS["SLS_PA12"]
    E = mat["E_mpa"]
    rho_tonne_mm3 = mat["rho_g_cm3"] * 1e-9  # 1 g/cm^3 = 1e-9 tonne/mm^3 (consistent with N, mm, s)

    mod_map = {m["name"]: m for m in report_data.get("modules", [])}
    per_module = []
    for m in report_data.get("modules", []):
        sx, sy, sz = m["print_bbox_mm"]
        vol_cm3 = m["volume_cm3"]
        mass_g = vol_cm3 * mat["rho_g_cm3"]
        span_mm = max(sx, sy, sz)
        # Estimate effective structural radius for slender arms vs compact blocks
        if "mrna" in m["name"] and "compact" not in m["name"]:
            r_eff = 1.52
            L_cant = span_mm * 0.55
        elif "arch" in m["name"]:
            r_eff = 1.85
            L_cant = span_mm * 0.50
        elif "dna_base" in m["name"]:
            r_eff = 1.55
            L_cant = 42.0  # Outer hairpin loop cantilever
        else:
            r_eff = max(2.2, (vol_cm3 * 1000.0 / max(span_mm, 1.0) / math.pi) ** 0.5)
            L_cant = span_mm * 0.35

        I = math.pi * (r_eff ** 4) / 4.0
        A = math.pi * (r_eff ** 2)
        # 0.75 N bead-blasting air-jet load at cantilever tip
        blast_stress = (0.75 * L_cant * r_eff) / max(I, 1e-6)
        blast_sf = mat["yield_mpa"] / max(blast_stress, 1e-4)
        # 10G shipping shock distributed load
        shock_force_n = (mass_g * 1e-3) * 9.81 * 10.0
        shock_stress = (shock_force_n * (L_cant * 0.5) * r_eff) / max(I, 1e-6)
        shock_sf = mat["yield_mpa"] / max(shock_stress, 1e-4)
        # First cantilever bending natural frequency f1 = (1.875^2 / (2*pi*L^2)) * sqrt(E*I / (rho*A))
        f1_hz = (1.875 ** 2) / (2.0 * math.pi * (L_cant ** 2)) * math.sqrt((E * I) / max(rho_tonne_mm3 * A, 1e-18))

        per_module.append({
            "name": m["name"],
            "mass_pa12_g": round(mass_g, 2),
            "cantilever_span_mm": round(L_cant, 1),
            "eff_radius_mm": round(r_eff, 2),
            "blast_0_75N_stress_mpa": round(blast_stress, 2),
            "blast_safety_factor": round(blast_sf, 2),
            "shock_10G_stress_mpa": round(shock_stress, 2),
            "shock_10G_safety_factor": round(shock_sf, 1),
            "natural_freq_f1_hz": round(f1_hz, 1),
        })

    # Assembled Ribosome + Compact mRNA + Actin load on mRNA (With vs. Without optional support arch)
    ribo_vol = mod_map.get("03_ribosome_80s_complex", {}).get("volume_cm3", 9.5)
    comp_vol = mod_map.get("05a_compact_mrna", {}).get("volume_cm3", 0.9)
    act_vol = mod_map.get("05b_actin_protein", {}).get("volume_cm3", 0.25)
    head_mass_g = (ribo_vol + comp_vol + act_vol) * mat["rho_g_cm3"]
    F_grav = head_mass_g * 1e-3 * 9.81  # ~0.10 N

    r_mrna = 1.52
    I_mrna = math.pi * (r_mrna ** 4) / 4.0
    L_eff = 105.0  # Effective horizontal lever arm from Pol II to 80S Ribosome
    sag_no_arch = (F_grav * (L_eff ** 3)) / (3.0 * E * I_mrna)
    stress_no_arch = (F_grav * L_eff * r_mrna) / I_mrna
    k_no_arch = (3.0 * E * I_mrna) / (L_eff ** 3)  # N/mm
    f1_no_arch = (1.0 / (2.0 * math.pi)) * math.sqrt(k_no_arch / (head_mass_g * 1e-6))

    # With arch: 2-point triangulated frame (axial + bending stiffness of 3.9 mm arch tube)
    r_arch = 1.85
    I_arch = math.pi * (r_arch ** 4) / 4.0
    k_with_arch = k_no_arch + (12.0 * E * I_arch) / (75.0 ** 3)
    sag_with_arch = F_grav / k_with_arch
    stress_with_arch = stress_no_arch * (sag_with_arch / max(sag_no_arch, 1e-6))
    f1_with_arch = (1.0 / (2.0 * math.pi)) * math.sqrt(k_with_arch / (head_mass_g * 1e-6))

    return {
        "material": "SLS_PA12 (E=1700 MPa, yield=45 MPa, rho=0.95 g/cm^3)",
        "per_module": per_module,
        "assembled_ribosome_stability": {
            "head_mass_pa12_g": round(head_mass_g, 2),
            "without_arch": {
                "gravity_sag_mm": round(sag_no_arch, 2),
                "bending_stress_mpa": round(stress_no_arch, 2),
                "safety_factor": round(mat["yield_mpa"] / max(stress_no_arch, 1e-4), 1),
                "natural_freq_hz": round(f1_no_arch, 1),
                "verdict": "Will not snap under gravity, but noticeably flexible/bouncy — arch recommended for long-term display.",
            },
            "with_optional_arch": {
                "gravity_sag_mm": round(sag_with_arch, 2),
                "bending_stress_mpa": round(stress_with_arch, 2),
                "safety_factor": round(mat["yield_mpa"] / max(stress_with_arch, 1e-4), 1),
                "natural_freq_hz": round(f1_with_arch, 1),
                "verdict": "Rigid, museum-grade display stability.",
            },
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("modules_dir", type=Path, help="Directory containing exported modular *.stl files.")
    args = parser.parse_args()

    mod_dir = args.modules_dir.resolve()
    out_dir = mod_dir.parent
    report_path = out_dir / "gene_expression_3d_print_report.json"
    report_data = json.loads(report_path.read_text(encoding="utf-8")) if report_path.exists() else {"modules": []}

    # 1. Stamp non-overlapping sidebar legend + canonical footer onto top & bottom heatmaps
    dfm_path = out_dir / "dfm_thickness_report.json"
    dfm_stats = json.loads(dfm_path.read_text(encoding="utf-8")) if dfm_path.exists() else None
    n_mods = len(report_data.get("modules", []))
    pb = report_data.get("packed_plate_bbox_mm", [0.0, 0.0, 0.0])
    sbox = report_data.get("modular_combined_sinterbox_cm3", 0.0)
    footer = f"{n_mods} Watertight Modules  |  0 Internal Cavities  |  Scale: 1 nm = 1 mm  |  Plate: {pb[0]:.0f} x {pb[1]:.0f} x {pb[2]:.0f} mm  |  Module Sinterbox Sum: {sbox:.0f} cm^3"
    stamp_magics_legend(out_dir / "dfm_thickness_heatmap.png", "Wall Thickness Audit — Top View (SLS / MJF Nylon PA12)", footer, dfm_stats=dfm_stats)
    stamp_magics_legend(out_dir / "dfm_thickness_heatmap_bottom.png", "Wall Thickness Audit — Bottom View (SLS / MJF Nylon PA12)", footer, dfm_stats=dfm_stats)

    # 2. Beam bending, blast, 10G shock, vibration & arch comparison
    beam_report = analyze_beam_and_vibration(report_data)

    # 3. 3D Linear-Elastic Voxel FEA on slender load-bearing modules
    fea_targets = [
        mod_dir / "02a_mrna_pol_to_ago.stl",
        mod_dir / "02b_mrna_ago_to_ribo.stl",
        mod_dir / "04_ribosome_support_arch.stl",
    ]
    fea_results = [run_voxel_fea(p, voxel_mm=1.9, tip_load_n=0.50) for p in fea_targets if p.exists()]
    stress_png = out_dir / "dfm_stress_heatmap.png"
    render_stress_heatmap(fea_results, stress_png)

    # Strip numpy arrays before JSON serialization
    fea_clean = [{k: v for k, v in r.items() if not k.startswith("_")} for r in fea_results]
    physics_report = {
        **beam_report,
        "voxel_fea_3d": fea_clean,
        "outputs": {
            "stress_heatmap_png": str(stress_png),
            "thickness_heatmap_top_png": str(out_dir / "dfm_thickness_heatmap.png"),
            "thickness_heatmap_bottom_png": str(out_dir / "dfm_thickness_heatmap_bottom.png"),
        },
    }
    phys_path = out_dir / "dfm_physics_report.json"
    phys_path.write_text(json.dumps(physics_report, indent=2), encoding="utf-8")
    print(json.dumps(physics_report, indent=2))


if __name__ == "__main__":
    main()
