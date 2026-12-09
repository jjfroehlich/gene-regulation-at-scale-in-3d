"""Generate the interactive HTML5 flythrough player with chapter jumps and controls."""

from __future__ import annotations

import html
import json
from pathlib import Path

CHAPTER_DEFINITIONS = [
    ("opening_overview_start", "Overview", "Full scale-accurate scene (DNA → mRNA → Protein)"),
    ("r2r3_myb", "Promoter & TFs", "R2R3 MYB, Cas9, and ZBTB24 along the 500 bp promoter"),
    ("p53_slow_pass", "p53 Tetramer", "p53 tetramer bound to DNA (3TS8) and FOXM1-DBD"),
    ("nucleosome", "Nucleosome", "Nucleosome core particle with wrapped DNA (1AOI)"),
    ("rna_pol_ii_gene_end", "RNA Pol II", "RNA polymerase II at the gene end with nascent 3′ RNA (2E2I)"),
    ("pum2", "mRNA & RBPs", "PUM2, PABP, MS2, mCherry, Argonaute, and HuR along mRNA"),
    ("ribosome_approach", "Ribosome", "Human 80S ribosome (4UG0) with nascent actin peptide and tRNA (4TNA)"),
    ("compact_mrna_pass", "Compact mRNA", "Folded compact mRNA conformation (1,852 nt)"),
    ("actin_arrival", "ACTB Protein", "Final actin protein product (1J6Z · 375 aa)"),
]


def extract_chapters(report: dict) -> list[dict]:
    """Map storyboard entries from a flythrough report into clickable player chapters."""
    storyboard = report.get("storyboard", [])
    by_stage = {}
    for entry in storyboard:
        key = entry.get("stage") or entry.get("name") or entry.get("label")
        if key and key not in by_stage:
            by_stage[key] = entry

    duration = float(report.get("duration_seconds", 66.0))
    chapters: list[dict] = []
    for stage_key, title, description in CHAPTER_DEFINITIONS:
        entry = by_stage.get(stage_key)
        if entry is None:
            continue
        seconds = max(0.0, min(duration, float(entry.get("timeline_seconds", 0.0))))
        chapters.append(
            {
                "stage": stage_key,
                "title": title,
                "description": description,
                "time": round(seconds, 2),
                "timecode": format_timecode(seconds),
            }
        )

    if not chapters:
        chapters.append(
            {
                "stage": "start",
                "title": "Start",
                "description": "Beginning of the molecular flythrough",
                "time": 0.0,
                "timecode": "0:00",
            }
        )
    return chapters


def format_timecode(seconds: float) -> str:
    total = max(0, int(round(seconds)))
    minutes, secs = divmod(total, 60)
    return f"{minutes}:{secs:02d}"


def render_player_html(
    report: dict,
    *,
    video_src: str,
    poster_src: str | None = None,
    contact_sheet_src: str | None = None,
    downloads: list[tuple[str, str]] | None = None,
    repo_url: str | None = None,
    glb_src: str | None = None,
    meta_src: str | None = None,
) -> str:
    """Build a self-contained, responsive HTML5 showcase with Flythrough + optional Three.js 3D Viewer."""
    duration = float(report.get("duration_seconds", 66.0))
    chapters = extract_chapters(report)
    chapters_json = json.dumps(chapters)
    poster_attr = f' poster="{html.escape(poster_src)}"' if poster_src else ""

    download_links = ""
    if downloads:
        parts = [f'<a href="{html.escape(href)}">{html.escape(label)}</a>' for label, href in downloads]
        download_links = " · ".join(parts)

    repo_link = ""
    if repo_url:
        repo_link = f'<a class="repo-link" href="{html.escape(repo_url)}">← Back to GitHub Repository</a>'

    contact_section = ""
    if contact_sheet_src:
        contact_section = (
            '<section class="card">'
            "<h2>Keyframes along the flythrough</h2>"
            f'<img class="contact-sheet" src="{html.escape(contact_sheet_src)}" '
            'alt="Keyframes along the molecular flythrough">'
            "</section>"
        )

    tabs_nav = ""
    viewer_panel = ""
    viewer_script = ""
    if glb_src:
        meta_attr = html.escape(meta_src or "media/scene_viewer_meta.json")
        glb_attr = html.escape(glb_src)
        tabs_nav = """
    <nav class="tabs" role="tablist" aria-label="View mode">
      <button type="button" class="tab-btn active" data-tab="video-panel" role="tab" aria-selected="true">▶ Flythrough Video</button>
      <button type="button" class="tab-btn" data-tab="viewer-panel" role="tab" aria-selected="false">◈ Interactive 3D Viewer</button>
    </nav>"""
        viewer_panel = f"""
    <div id="viewer-panel" class="tab-panel" hidden>
      <section class="card">
        <div class="viewer-bar">
          <div id="viewer-presets" class="preset-group"></div>
          <div class="viewer-actions">
            <button id="viewer-theme" type="button">Light backdrop</button>
            <button id="viewer-reset" type="button">Reset view</button>
          </div>
        </div>
        <div id="viewer-canvas-wrap" class="viewer-wrap" data-glb="{glb_attr}" data-meta="{meta_attr}">
          <div id="viewer-status" class="viewer-status">Loading 3D molecular sculpture…</div>
        </div>
        <div id="viewer-info" class="now-playing">
          <strong>Tip:</strong> Drag to orbit · Scroll to zoom · Right-drag to pan · Click any molecule to inspect.
        </div>
      </section>
    </div>"""
        viewer_script = """
  <script type="importmap">
    {
      "imports": {
        "three": "https://cdn.jsdelivr.net/npm/three@0.170.0/build/three.module.js",
        "three/addons/": "https://cdn.jsdelivr.net/npm/three@0.170.0/examples/jsm/"
      }
    }
  </script>
  <script type="module">
    import * as THREE from "three";
    import { OrbitControls } from "three/addons/controls/OrbitControls.js";
    import { GLTFLoader } from "three/addons/loaders/GLTFLoader.js";
    import { DRACOLoader } from "three/addons/loaders/DRACOLoader.js";

    const tabBtns = document.querySelectorAll(".tab-btn");
    const panels = document.querySelectorAll(".tab-panel");
    let viewerInitialized = false;

    tabBtns.forEach((btn) => {
      btn.addEventListener("click", () => {
        const targetId = btn.dataset.tab;
        tabBtns.forEach((b) => {
          const active = b === btn;
          b.classList.toggle("active", active);
          b.setAttribute("aria-selected", active ? "true" : "false");
        });
        panels.forEach((p) => { p.hidden = p.id !== targetId; });
        if (targetId === "viewer-panel" && !viewerInitialized) {
          viewerInitialized = true;
          initViewer();
        }
      });
    });

    async function initViewer() {
      const wrap = document.getElementById("viewer-canvas-wrap");
      const status = document.getElementById("viewer-status");
      const info = document.getElementById("viewer-info");
      const presetsEl = document.getElementById("viewer-presets");
      const themeBtn = document.getElementById("viewer-theme");
      const resetBtn = document.getElementById("viewer-reset");

      const scene = new THREE.Scene();
      let darkMode = true;
      scene.background = new THREE.Color(0x0d1117);

      const camera = new THREE.PerspectiveCamera(36, wrap.clientWidth / wrap.clientHeight, 0.2, 2000);
      const renderer = new THREE.WebGLRenderer({ antialias: true });
      renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
      renderer.setSize(wrap.clientWidth, wrap.clientHeight);
      renderer.toneMapping = THREE.ACESFilmicToneMapping;
      renderer.toneMappingExposure = 1.05;
      wrap.appendChild(renderer.domElement);

      const controls = new OrbitControls(camera, renderer.domElement);
      controls.enableDamping = true;
      controls.dampingFactor = 0.08;

      const hemi = new THREE.HemisphereLight(0xdbe8ff, 0x262d38, 0.9);
      scene.add(hemi);
      const key = new THREE.DirectionalLight(0xfff1dc, 1.9);
      key.position.set(-80, 120, 140);
      scene.add(key);
      const rim = new THREE.DirectionalLight(0xaac8ff, 1.1);
      rim.position.set(100, 90, -110);
      scene.add(rim);

      let meta = { presets: [], molecules: [] };
      try {
        const res = await fetch(wrap.dataset.meta);
        if (res.ok) meta = await res.json();
      } catch (_) {}

      let tween = null;
      function goToPreset(preset) {
        const toTarget = new THREE.Vector3(...preset.target);
        const toPos = toTarget.clone().add(new THREE.Vector3(...preset.offset));
        tween = {
          fromPos: camera.position.clone(),
          toPos,
          fromTarget: controls.target.clone(),
          toTarget,
          t: 0,
        };
      }

      if (meta.presets.length) {
        meta.presets.forEach((p, idx) => {
          const btn = document.createElement("button");
          btn.type = "button";
          btn.textContent = p.label;
          if (idx === 0) btn.classList.add("active");
          btn.addEventListener("click", () => {
            presetsEl.querySelectorAll("button").forEach((b) => b.classList.toggle("active", b === btn));
            goToPreset(p);
          });
          presetsEl.appendChild(btn);
        });
        const first = meta.presets[0];
        controls.target.set(...first.target);
        camera.position.set(
          first.target[0] + first.offset[0],
          first.target[1] + first.offset[1],
          first.target[2] + first.offset[2]
        );
        controls.update();
      } else {
        camera.position.set(-55, 52, 155);
      }

      resetBtn.addEventListener("click", () => {
        if (meta.presets.length) goToPreset(meta.presets[0]);
      });

      themeBtn.addEventListener("click", () => {
        darkMode = !darkMode;
        scene.background = new THREE.Color(darkMode ? 0x0d1117 : 0xf4f5f3);
        hemi.intensity = darkMode ? 0.9 : 1.3;
        themeBtn.textContent = darkMode ? "Light backdrop" : "Dark backdrop";
      });

      const draco = new DRACOLoader();
      draco.setDecoderPath("https://cdn.jsdelivr.net/npm/three@0.170.0/examples/jsm/libs/draco/");
      const loader = new GLTFLoader();
      loader.setDRACOLoader(draco);

      let loadedRoot = null;
      loader.load(
        wrap.dataset.glb,
        (gltf) => {
          loadedRoot = gltf.scene;
          scene.add(loadedRoot);
          status.remove();
        },
        (xhr) => {
          if (xhr.total) {
            const pct = Math.round((xhr.loaded / xhr.total) * 100);
            status.textContent = `Loading 3D molecular sculpture… ${pct}%`;
          }
        },
        (err) => {
          status.textContent = "Could not load 3D scene (open via HTTP server or GitHub Pages).";
          console.error(err);
        }
      );

      const raycaster = new THREE.Raycaster();
      const pointer = new THREE.Vector2();
      let downXY = null;
      renderer.domElement.addEventListener("pointerdown", (e) => { downXY = [e.clientX, e.clientY]; });
      renderer.domElement.addEventListener("pointerup", (e) => {
        if (!loadedRoot || !downXY) return;
        if (Math.hypot(e.clientX - downXY[0], e.clientY - downXY[1]) > 5) return;
        const rect = renderer.domElement.getBoundingClientRect();
        pointer.x = ((e.clientX - rect.left) / rect.width) * 2 - 1;
        pointer.y = -((e.clientY - rect.top) / rect.height) * 2 + 1;
        raycaster.setFromCamera(pointer, camera);
        const hits = raycaster.intersectObject(loadedRoot, true);
        if (!hits.length) return;
        const rawName = (hits[0].object.name || "Molecule").replace(/_mesh$/, "").replace(/_/g, " ");
        const match = meta.molecules.find((m) => rawName.includes(m.pdb_id) || rawName.toLowerCase().includes(m.name.toLowerCase()));
        if (match) {
          info.innerHTML = `<strong>${match.name}</strong> · PDB <a href="${match.source}" target="_blank" rel="noopener">${match.pdb_id}</a> (${match.label})`;
        } else {
          info.innerHTML = `<strong>${rawName}</strong>`;
        }
      });

      window.addEventListener("resize", () => {
        if (!wrap.clientWidth || !wrap.clientHeight) return;
        camera.aspect = wrap.clientWidth / wrap.clientHeight;
        camera.updateProjectionMatrix();
        renderer.setSize(wrap.clientWidth, wrap.clientHeight);
      });

      function animate() {
        requestAnimationFrame(animate);
        if (tween) {
          tween.t = Math.min(1, tween.t + 0.05);
          const ease = tween.t * tween.t * (3 - 2 * tween.t);
          camera.position.lerpVectors(tween.fromPos, tween.toPos, ease);
          controls.target.lerpVectors(tween.fromTarget, tween.toTarget, ease);
          if (tween.t >= 1) tween = null;
        }
        controls.update();
        renderer.render(scene, camera);
      }
      animate();
    }
  </script>"""

    template = (Path(__file__).with_name("player_template.html")).read_text(encoding="utf-8")
    replacements = {
        "__DURATION__": f"{duration:g}",
        "__REPO_LINK__": repo_link,
        "__TABS_NAV__": tabs_nav,
        "__POSTER_ATTR__": poster_attr,
        "__VIDEO_SRC__": html.escape(video_src),
        "__CONTACT_SECTION__": contact_section,
        "__VIEWER_PANEL__": viewer_panel,
        "__DOWNLOAD_BLOCK__": f'<div class="meta-links">{download_links}</div>' if download_links else "",
        "__CHAPTERS_JSON__": chapters_json,
        "__VIEWER_SCRIPT__": viewer_script,
    }
    for token, value in replacements.items():
        template = template.replace(token, value)
    return template


def write_gallery_pages(
    report: dict,
    *,
    local_dir: Path,
    docs_dir: Path | None = None,
    repo_url: str = "https://github.com/jjfroehlich/gene-regulation-at-scale-in-3d",
) -> None:
    """Write the local animation index.html and optionally the GitHub Pages docs/index.html."""
    local_video = (
        "flythrough_animation_720p.mp4"
        if (local_dir / "flythrough_animation_720p.mp4").exists()
        else "flythrough_animation_review.mp4"
    )
    local_html = render_player_html(
        report,
        video_src=local_video,
        contact_sheet_src="review_contact_sheet.png",
    )
    (local_dir / "index.html").write_text(local_html, encoding="utf-8")

    if docs_dir is not None:
        docs_html = render_player_html(
            report,
            video_src="media/flythrough.mp4",
            poster_src="images/canonical/overview.jpg",
            repo_url=repo_url,
            glb_src="media/scene.glb",
            meta_src="media/scene_viewer_meta.json",
        )
        docs_dir.mkdir(parents=True, exist_ok=True)
        (docs_dir / "index.html").write_text(docs_html, encoding="utf-8")
