#!/usr/bin/env python3
"""Unified molecular asset pipeline: RCSB mmCIF download, PyMOL surface export, and Blender mesh reduction.

Supports both the canonical scene assets and the v2 3D-print extra complexes in one script:
  1. Download mmCIF files (system Python):
       python src/canonical/prepare_surface_assets.py --step fetch [--v2-extra] [--force] [--pdb-id ...]
  2. Export all-atom solvent-excluded surfaces (PyMOL, solvent_radius = 1.4 A):
       pymol -cq -d "run src/canonical/prepare_surface_assets.py"
     Set env var PYMOL_SURFACE_MODE=canonical|v2_extra|all (default: canonical)
     and optional PYMOL_SURFACE_PDBS=4UG0,2E2I for subsets.
  3. Weld & decimate raw OBJ surfaces (Blender):
       blender --background --python src/canonical/prepare_surface_assets.py -- --step reduce [--v2-extra]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sys
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(os.environ.get("GENE_SCENE_ROOT", Path(__file__).resolve().parents[2])).resolve()
MANIFEST_PATH = ROOT / "src" / "scene_manifest.json"
RCSB_DIR = ROOT / "assets" / "rcsb"
RAW_CANONICAL_DIR = ROOT / "assets" / "pymol_exports" / "surface_assets"
REDUCED_CANONICAL_DIR = ROOT / "assets" / "pymol_exports" / "surface_assets_reduced"
RAW_V2_DIR = ROOT / "assets" / "pymol_exports" / "surface_assets_v2_extra"
REDUCED_V2_DIR = ROOT / "assets" / "pymol_exports" / "surface_assets_v2_extra_reduced"
DOWNLOAD_REPORT_PATH = ROOT / "outputs" / "canonical" / "asset_download_report.json"
REDUCED_REPORT_PATH = REDUCED_CANONICAL_DIR / "surface_assets_reduced_manifest.json"

V2_EXTRA_PDBS = ["1BNA", "1H2V", "1VOL", "5YEL", "5YZG", "6LTJ", "7LUM"]

CANONICAL_RIBOSOME_TARGETS = {
    "40S_protein": 80_000,
    "60S_protein": 80_000,
    "40S_nucleic": 120_000,
    "60S_nucleic": 120_000,
    "protein": 80_000,
    "nucleic": 120_000,
}
CANONICAL_GENERIC_TARGETS = {"protein": 80_000, "nucleic": 30_000}

V2_EXTRA_TARGETS: list[tuple[str, str, int]] = [
    ("5YZG/5YZG_surface_protein.obj", "5YZG/5YZG_surface_protein.obj", 120_000),
    ("5YZG/5YZG_surface_nucleic.obj", "5YZG/5YZG_surface_nucleic.obj", 40_000),
    ("BDNA_1BNA_surface.obj", "BDNA_1BNA_surface.obj", 1_200),
    ("ssRNA_1BNA_A_surface.obj", "ssRNA_1BNA_A_surface.obj", 700),
    ("1H2V_surface_cbp80.obj", "1H2V_surface_cbp80.obj", 45_000),
    ("1H2V_surface_cbp20.obj", "1H2V_surface_cbp20.obj", 15_000),
    ("7LUM_surface_ringA.obj", "7LUM_surface_ringA.obj", 50_000),
    ("7LUM_surface_ringB.obj", "7LUM_surface_ringB.obj", 50_000),
    ("1VOL_surface_tbp.obj", "1VOL_surface_tbp.obj", 28_000),
    ("1VOL_surface_tfiib.obj", "1VOL_surface_tfiib.obj", 28_000),
    ("1VOL_surface_nucleic.obj", "1VOL_surface_nucleic.obj", 18_000),
    ("5YEL_surface_protein.obj", "5YEL_surface_protein.obj", 35_000),
    ("5YEL_surface_nucleic.obj", "5YEL_surface_nucleic.obj", 20_000),
    ("6LTJ_surface_baf.obj", "6LTJ_surface_baf.obj", 85_000),
    ("6LTJ_surface_histone.obj", "6LTJ_surface_histone.obj", 35_000),
    ("6LTJ_surface_nucleic.obj", "6LTJ_surface_nucleic.obj", 25_000),
]


def _load_manifest() -> dict:
    return json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))


# ---------------------------------------------------------------------------
# Step 1: RCSB mmCIF Download
# ---------------------------------------------------------------------------
def _download_file(url: str, path: Path, force: bool = False) -> dict:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and path.stat().st_size > 0 and not force:
        data = path.read_bytes()
        return {"url": url, "path": str(path), "bytes": len(data), "sha256": hashlib.sha256(data).hexdigest(), "status": "cached"}
    req = urllib.request.Request(url, headers={"User-Agent": "gene-expression-scene-builder/1.0"})
    with urllib.request.urlopen(req, timeout=120) as response:
        data = response.read()
    path.write_bytes(data)
    return {"url": url, "path": str(path), "bytes": len(data), "sha256": hashlib.sha256(data).hexdigest(), "status": "downloaded"}


def run_fetch(pdb_ids_arg: list[str], include_v2: bool = False, force: bool = False) -> int:
    manifest = _load_manifest()
    pdb_ids = {p.upper() for p in pdb_ids_arg}
    if not pdb_ids:
        pdb_ids = {asset["pdb_id"].upper() for asset in manifest["pdb_assets"]}
        for group in manifest.get("nucleic_acid_calibrators", {}).values():
            for asset in group:
                if asset["pdb_id"].upper() == "1BNA":
                    pdb_ids.add("1BNA")
        if include_v2:
            pdb_ids.update(V2_EXTRA_PDBS)

    records, errors = [], []
    for pdb_id in sorted(pdb_ids):
        url = f"https://files.rcsb.org/download/{pdb_id}.cif"
        try:
            records.append(_download_file(url, RCSB_DIR / f"{pdb_id}.cif", force=force))
        except (OSError, urllib.error.URLError, urllib.error.HTTPError) as exc:
            errors.append({"pdb_id": pdb_id, "url": url, "error": str(exc)})

    report = {"records": records, "errors": errors}
    DOWNLOAD_REPORT_PATH.parent.mkdir(parents=True, exist_ok=True)
    DOWNLOAD_REPORT_PATH.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"FETCH_DONE: {len(records)} ok, {len(errors)} errors -> {DOWNLOAD_REPORT_PATH}")
    return 1 if errors else 0


# ---------------------------------------------------------------------------
# Step 2: PyMOL All-Atom Surface Export (solvent_radius = 1.4 A)
# ---------------------------------------------------------------------------
def _pymol_configure(quality: int = 0) -> None:
    from pymol import cmd

    cmd.set("surface_quality", quality)
    cmd.set("surface_smooth_edges", 1)
    cmd.set("solvent_radius", 1.4)
    cmd.set("specular", 0)
    cmd.set("ambient", 0.72)
    cmd.set("direct", 0.32)
    cmd.set("shininess", 0)
    cmd.set("two_sided_lighting", 1)


def _pymol_export_sel(obj_name: str, component: str, sel_body: str, out_path: Path) -> dict:
    from pymol import cmd

    sel = f"{obj_name}_{component}_sel"
    if out_path.exists():
        out_path.unlink()
    cmd.select(sel, f"{obj_name} and ({sel_body})")
    n_atoms = cmd.count_atoms(sel)
    if n_atoms:
        cmd.hide("everything", obj_name)
        cmd.show("surface", sel)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        cmd.save(out_path.as_posix(), sel, state=1)
    cmd.delete(sel)
    return {
        "component": component,
        "selection": sel_body,
        "atom_count": n_atoms,
        "exists": out_path.exists(),
        "bytes": out_path.stat().st_size if out_path.exists() else 0,
        "obj": str(out_path.relative_to(ROOT)).replace("\\", "/"),
    }


def _pymol_align_pca_z(sel: str) -> dict:
    import numpy as np
    from pymol import cmd

    coords = np.array(cmd.get_coords(sel, 1), dtype=np.float64)
    centroid = coords.mean(axis=0)
    centered = coords - centroid
    _, _, vt = np.linalg.svd(centered, full_matrices=False)
    axis_z = vt[0]
    axis_x = vt[1]
    axis_y = np.cross(axis_z, axis_x)
    axis_y /= np.linalg.norm(axis_y)
    axis_x = np.cross(axis_y, axis_z)
    R = np.vstack([axis_x, axis_y, axis_z])
    t = -R @ centroid
    M = np.eye(4)
    M[:3, :3] = R
    M[:3, 3] = t
    cmd.transform_selection(sel, M.flatten().tolist(), homogenous=1)
    aligned = np.array(cmd.get_coords(sel, 1), dtype=np.float64)
    return {"z_span_A": round(float(aligned[:, 2].max() - aligned[:, 2].min()), 3), "n_atoms": int(len(aligned))}


def run_pymol_export(mode: str = "canonical") -> None:
    import numpy as np
    from pymol import cmd

    raw_subset = os.environ.get("PYMOL_SURFACE_PDBS", "").strip()
    requested = {p.strip().upper() for p in raw_subset.split(",") if p.strip()} if raw_subset else None

    if mode in ("canonical", "all"):
        RAW_CANONICAL_DIR.mkdir(parents=True, exist_ok=True)
        manifest = _load_manifest()
        seen: set[str] = set()
        exports: list[dict] = []
        for asset in manifest["pdb_assets"]:
            pdb_id = asset["pdb_id"].upper()
            if pdb_id in seen or (requested is not None and pdb_id not in requested):
                continue
            seen.add(pdb_id)
            cif = RCSB_DIR / f"{pdb_id}.cif"
            if not cif.exists():
                raise FileNotFoundError(cif)
            cmd.reinitialize()
            _pymol_configure(quality=0)
            obj = f"{pdb_id}_surface"
            cmd.load(cif.as_posix(), obj)
            cmd.remove(f"{obj} and (solvent or hydro)")
            out_dir = RAW_CANONICAL_DIR / pdb_id
            if pdb_id == "4UG0":
                chains = cmd.get_chains(obj)
                c60 = [c for c in chains if c.startswith("L")]
                c40 = [c for c in chains if c.startswith("S") and c != "S6"]
                s60 = "(" + " or ".join(f"chain {c}" for c in c60) + ")"
                s40 = "(" + " or ".join(f"chain {c}" for c in c40) + ")"
                specs = [
                    ("40S_protein", f"polymer.protein and {s40}"),
                    ("40S_nucleic", f"polymer.nucleic and {s40}"),
                    ("60S_protein", f"polymer.protein and {s60}"),
                    ("60S_nucleic", f"polymer.nucleic and {s60}"),
                ]
            else:
                specs = [("protein", "polymer.protein"), ("nucleic", "polymer.nucleic")]
            for comp, sel_body in specs:
                rec = _pymol_export_sel(obj, comp, sel_body, out_dir / f"{pdb_id}_surface_{comp}.obj")
                rec["pdb_id"] = pdb_id
                exports.append(rec)
        rep_path = RAW_CANONICAL_DIR / "surface_assets_manifest.json"
        rep_path.write_text(json.dumps({"title": "PyMOL surface exports", "exports": exports}, indent=2), encoding="utf-8")
        print(f"PYMOL_CANONICAL_DONE -> {rep_path}")

    if mode in ("v2_extra", "all"):
        RAW_V2_DIR.mkdir(parents=True, exist_ok=True)
        meta: dict = {}

        # 1BNA B-DNA & ssRNA modules (PCA Z-aligned)
        for tag, extra_sel, fname in [
            ("bdna", "polymer.nucleic", "BDNA_1BNA_surface.obj"),
            ("ssrna", "polymer.nucleic and chain A", "ssRNA_1BNA_A_surface.obj"),
        ]:
            if requested and "1BNA" not in requested:
                continue
            cmd.reinitialize()
            _pymol_configure(quality=1)
            cmd.load((RCSB_DIR / "1BNA.cif").as_posix(), tag)
            cmd.remove(f"{tag} and (solvent or hydro)")
            cmd.remove(f"{tag} and not ({extra_sel})")
            meta[tag] = _pymol_align_pca_z(tag)
            _pymol_export_sel(tag, tag, extra_sel, RAW_V2_DIR / fname)

        # 5YZG Spliceosome (protein + nucleic)
        if not requested or "5YZG" in requested:
            cmd.reinitialize()
            _pymol_configure(quality=0)
            cmd.load((RCSB_DIR / "5YZG.cif").as_posix(), "5YZG")
            cmd.remove("5YZG and (solvent or hydro)")
            for comp, expr in [("protein", "polymer.protein"), ("nucleic", "polymer.nucleic")]:
                _pymol_export_sel("5YZG", comp, expr, RAW_V2_DIR / "5YZG" / f"5YZG_surface_{comp}.obj")

        # 1H2V Cap-Binding Complex (CBP80 large + CBP20 small)
        if not requested or "1H2V" in requested:
            cmd.reinitialize()
            _pymol_configure(quality=0)
            cmd.load((RCSB_DIR / "1H2V.cif").as_posix(), "cbc")
            cmd.remove("cbc and (solvent or hydro)")
            counts = sorted([(c, cmd.count_atoms(f"cbc and polymer.protein and chain {c}")) for c in cmd.get_chains("cbc and polymer.protein")], key=lambda x: -x[1])
            large = [c for c, n in counts if n >= counts[0][1] * 0.5]
            small = [c for c, n in counts if n < counts[0][1] * 0.5]
            _pymol_export_sel("cbc", "cbp80", "polymer.protein and (" + " or ".join(f"chain {c}" for c in large) + ")", RAW_V2_DIR / "1H2V_surface_cbp80.obj")
            _pymol_export_sel("cbc", "cbp20", "polymer.protein and (" + " or ".join(f"chain {c}" for c in small) + ")", RAW_V2_DIR / "1H2V_surface_cbp20.obj")

        # 7LUM TRiC/CCT Chaperonin (two 8-subunit rings split along PCA axis)
        if not requested or "7LUM" in requested:
            cmd.reinitialize()
            _pymol_configure(quality=0)
            cmd.load((RCSB_DIR / "7LUM.cif").as_posix(), "tric")
            cmd.remove("tric and (solvent or hydro)")
            p_chains = cmd.get_chains("tric and polymer.protein")
            all_c = np.array(cmd.get_coords("tric and polymer.protein", 1), dtype=np.float64)
            _, _, vt = np.linalg.svd(all_c - all_c.mean(axis=0), full_matrices=False)
            axis = vt[-1]
            projs = sorted([(float((np.array(cmd.get_coords(f"tric and chain {c}", 1)).mean(axis=0) - all_c.mean(axis=0)) @ axis), c) for c in p_chains])
            mid = len(projs) // 2
            ring_a = [c for _, c in projs[:mid]]
            ring_b = [c for _, c in projs[mid:]]
            _pymol_export_sel("tric", "ringA", "polymer.protein and (" + " or ".join(f"chain {c}" for c in ring_a) + ")", RAW_V2_DIR / "7LUM_surface_ringA.obj")
            _pymol_export_sel("tric", "ringB", "polymer.protein and (" + " or ".join(f"chain {c}" for c in ring_b) + ")", RAW_V2_DIR / "7LUM_surface_ringB.obj")

        # 1VOL TBP + TFIIB + TATA DNA
        if not requested or "1VOL" in requested:
            cmd.reinitialize()
            _pymol_configure(quality=1)
            cmd.load((RCSB_DIR / "1VOL.cif").as_posix(), "vol")
            cmd.remove("vol and (solvent or hydro)")
            p_counts = sorted([(c, cmd.count_atoms(f"vol and polymer.protein and chain {c}")) for c in cmd.get_chains("vol and polymer.protein")], key=lambda x: -x[1])
            _pymol_export_sel("vol", "tfiib", f"polymer.protein and chain {p_counts[0][0]}", RAW_V2_DIR / "1VOL_surface_tfiib.obj")
            _pymol_export_sel("vol", "tbp", f"polymer.protein and chain {p_counts[1][0]}", RAW_V2_DIR / "1VOL_surface_tbp.obj")
            _pymol_export_sel("vol", "nucleic", "polymer.nucleic", RAW_V2_DIR / "1VOL_surface_nucleic.obj")

        # 5YEL CTCF + DNA (single biological copy)
        if not requested or "5YEL" in requested:
            cmd.reinitialize()
            _pymol_configure(quality=1)
            cmd.load((RCSB_DIR / "5YEL.cif").as_posix(), "ctcf")
            cmd.remove("ctcf and (solvent or hydro)")
            p0 = cmd.get_chains("ctcf and polymer.protein")[0]
            _pymol_export_sel("ctcf", "protein", f"polymer.protein and chain {p0}", RAW_V2_DIR / "5YEL_surface_protein.obj")
            _pymol_export_sel("ctcf", "nucleic", f"bychain (polymer.nucleic within 6.0 of (ctcf and polymer.protein and chain {p0}))", RAW_V2_DIR / "5YEL_surface_nucleic.obj")

        # 6LTJ Human BAF (SWI/SNF) + Nucleosome (BAF, Histones, DNA)
        if not requested or "6LTJ" in requested:
            cmd.reinitialize()
            _pymol_configure(quality=0)
            cmd.load((RCSB_DIR / "6LTJ.cif").as_posix(), "baf")
            cmd.remove("baf and (solvent or hydro)")
            near_dna = set(cmd.get_chains("bychain (baf and polymer.protein within 4.5 of (baf and polymer.nucleic))"))
            histone_ch = [c for c in near_dna if cmd.count_atoms(f"baf and polymer.protein and chain {c}") < 1500]
            baf_ch = [c for c in cmd.get_chains("baf and polymer.protein") if c not in histone_ch]
            _pymol_export_sel("baf", "baf", "polymer.protein and (" + " or ".join(f"chain {c}" for c in baf_ch) + ")", RAW_V2_DIR / "6LTJ_surface_baf.obj")
            _pymol_export_sel("baf", "histone", "polymer.protein and (" + " or ".join(f"chain {c}" for c in histone_ch) + ")", RAW_V2_DIR / "6LTJ_surface_histone.obj")
            _pymol_export_sel("baf", "nucleic", "polymer.nucleic", RAW_V2_DIR / "6LTJ_surface_nucleic.obj")

        (RAW_V2_DIR / "export_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
        print(f"PYMOL_V2_EXTRA_DONE -> {RAW_V2_DIR}")

    cmd.quit()


# ---------------------------------------------------------------------------
# Step 3: Blender Weld + Decimate Mesh Reduction
# ---------------------------------------------------------------------------
def _parse_obj(path: Path) -> tuple[list[tuple[float, float, float]], list[tuple[int, ...]]]:
    verts, faces = [], []
    with path.open("r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("v "):
                _, x, y, z = line.split()[:4]
                verts.append((float(x), float(y), float(z)))
            elif line.startswith("f "):
                face = [int(tok.split("/")[0]) - 1 for tok in line.split()[1:] if tok.split("/")[0]]
                if len(face) >= 3:
                    faces.append(tuple(face))
    return verts, faces


def _write_obj(path: Path, mesh) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    used = sorted({i for p in mesh.polygons for i in p.vertices})
    remap = {old: new for new, old in enumerate(used, start=1)}
    with path.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("# Reduced PyMOL surface OBJ\n")
        for idx in used:
            co = mesh.vertices[idx].co
            fh.write(f"v {co.x:.6f} {co.y:.6f} {co.z:.6f}\n")
        for poly in mesh.polygons:
            fh.write("f " + " ".join(str(remap[i]) for i in poly.vertices) + "\n")


def _reduce_obj(raw_path: Path, out_path: Path, target_faces: int) -> dict:
    import bmesh
    import bpy

    verts, faces = _parse_obj(raw_path)
    raw_fc, raw_vc = len(faces), len(verts)
    mesh = bpy.data.meshes.new("reduce_mesh")
    mesh.from_pydata(verts, [], faces)
    mesh.update()
    obj = bpy.data.objects.new("reduce_obj", mesh)
    bpy.context.scene.collection.objects.link(obj)
    bpy.context.view_layer.objects.active = obj
    obj.select_set(True)

    bm = bmesh.new()
    bm.from_mesh(mesh)
    bmesh.ops.remove_doubles(bm, verts=bm.verts, dist=0.0001)
    bm.to_mesh(mesh)
    bm.free()
    mesh.update()
    welded = raw_vc - len(mesh.vertices)

    ratio = 1.0
    if raw_fc > target_faces > 0:
        ratio = max(0.001, target_faces / raw_fc)
        mod = obj.modifiers.new("decimate", "DECIMATE")
        mod.decimate_type = "COLLAPSE"
        mod.ratio = ratio
        bpy.ops.object.modifier_apply(modifier=mod.name)
    for poly in obj.data.polygons:
        poly.use_smooth = True
    _write_obj(out_path, obj.data)
    red_fc = len(obj.data.polygons)
    red_vc = len({i for p in obj.data.polygons for i in p.vertices})
    bpy.data.objects.remove(obj, do_unlink=True)
    return {
        "raw_obj": str(raw_path.relative_to(ROOT)).replace("\\", "/"),
        "reduced_obj": str(out_path.relative_to(ROOT)).replace("\\", "/"),
        "raw_vertices": raw_vc,
        "raw_faces": raw_fc,
        "welded_vertices": welded,
        "target_faces": target_faces,
        "decimate_ratio": ratio,
        "reduced_vertices": red_vc,
        "reduced_faces": red_fc,
        "target_met": red_fc <= max(target_faces, int(target_faces * 1.03)),
        "raw_bytes": raw_path.stat().st_size,
        "reduced_bytes": out_path.stat().st_size,
    }


def run_reduce(v2_extra: bool = False) -> None:
    import bpy

    bpy.ops.object.select_all(action="SELECT")
    bpy.ops.object.delete()

    if v2_extra:
        REDUCED_V2_DIR.mkdir(parents=True, exist_ok=True)
        for rel_in, rel_out, target in V2_EXTRA_TARGETS:
            src = RAW_V2_DIR / rel_in
            if not src.exists():
                continue
            rec = _reduce_obj(src, REDUCED_V2_DIR / rel_out, target)
            print(f"REDUCED_V2: {rel_out} ({rec['raw_faces']} -> {rec['reduced_faces']} faces)")
        if (RAW_V2_DIR / "export_meta.json").exists():
            shutil.copy2(RAW_V2_DIR / "export_meta.json", REDUCED_V2_DIR / "nucleic_subunit_meta.json")
        return

    REDUCED_CANONICAL_DIR.mkdir(parents=True, exist_ok=True)
    canonical_ids = {a["pdb_id"].upper() for a in _load_manifest()["pdb_assets"]}
    raw_sel = os.environ.get("SURFACE_REDUCTION_IDS", "").strip()
    requested = {s.strip().upper() for s in raw_sel.split(",") if s.strip()} if raw_sel else None

    entries, skipped = [], []
    for path in sorted(RAW_CANONICAL_DIR.glob("*/*_surface_*.obj")):
        pdb_id = path.parent.name.upper()
        prefix = f"{pdb_id}_surface_"
        if pdb_id not in canonical_ids or not path.name.startswith(prefix) or path.stat().st_size == 0:
            continue
        if requested and pdb_id not in requested:
            continue
        comp = path.stem[len(prefix) :]
        target = CANONICAL_RIBOSOME_TARGETS.get(comp, 80_000) if pdb_id == "4UG0" else CANONICAL_GENERIC_TARGETS.get(comp, 80_000)
        try:
            rec = _reduce_obj(path, REDUCED_CANONICAL_DIR / pdb_id / path.name, target)
            rec.update(pdb_id=pdb_id, component=comp)
            entries.append(rec)
        except Exception as exc:  # noqa: BLE001
            skipped.append({"pdb_id": pdb_id, "component": comp, "raw_obj": str(path), "error": repr(exc)})

    report = {
        "title": "Reduced PyMOL surface assets",
        "entries": entries,
        "skipped": skipped,
        "targets": {"ribosome_4UG0": CANONICAL_RIBOSOME_TARGETS, "generic": CANONICAL_GENERIC_TARGETS},
    }
    REDUCED_REPORT_PATH.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"REDUCED_CANONICAL_DONE -> {REDUCED_REPORT_PATH}")


def main() -> int:
    # Auto-detect execution inside PyMOL via `run src/canonical/prepare_surface_assets.py`
    if "pymol" in sys.modules and "--step" not in sys.argv:
        run_pymol_export(os.environ.get("PYMOL_SURFACE_MODE", "canonical").strip().lower())
        return 0

    argv = sys.argv[sys.argv.index("--") + 1 :] if "--" in sys.argv else sys.argv[1:]
    p = argparse.ArgumentParser(description="Unified RCSB fetch, PyMOL surface export, and Blender reduction.")
    p.add_argument("--step", required=True, choices=["fetch", "export", "reduce"])
    p.add_argument("--v2-extra", action="store_true", help="Operate on v2 extra PDBs instead of canonical assets.")
    p.add_argument("--force", action="store_true", help="Force re-download of existing mmCIF files.")
    p.add_argument("--pdb-id", action="append", default=[], help="Download only specific PDB ID(s).")
    args = p.parse_args(argv)

    if args.step == "fetch":
        return run_fetch(args.pdb_id, include_v2=args.v2_extra, force=args.force)
    if args.step == "export":
        run_pymol_export("v2_extra" if args.v2_extra else "canonical")
        return 0
    if args.step == "reduce":
        run_reduce(v2_extra=args.v2_extra)
        return 0
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
elif "pymol" in sys.modules:
    run_pymol_export(os.environ.get("PYMOL_SURFACE_MODE", "canonical").strip().lower())
