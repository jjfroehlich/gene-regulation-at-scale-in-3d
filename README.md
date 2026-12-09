# Gene regulation at scale in 3D

This project models transcriptional and post-transcriptional regulation of the human *ACTB* (β-actin) gene at a single shared physical scale. From 3,954 bp of genomic DNA through mRNA and ribosomal translation to the 375 aa actin protein. Every molecular surface comes from experimental RCSB PDB coordinates so you can compare the true relative sizes of DNA, RNA, regulatory proteins, and the ribosome in one view. 

<p align="center">
  <a href="https://jjfroehlich.github.io/gene-regulation-at-scale-in-3d/">
    <img src="https://img.shields.io/badge/%E2%96%B6%20Open%20interactive%203D%20%26%20flythrough-2563eb?style=for-the-badge" alt="Open interactive 3D and flythrough showcase" height="36">
  </a>
</p>

<p align="center">
  <img src="docs/images/canonical/overview.jpg" alt="Canonical overview of ACTB gene regulation at a shared physical scale" width="100%">
</p>

## Shared physical scale

All detail renders use the same magnification and a 20 nm scale bar:

| | |
| :---: | :---: |
| ![p53 tetramer bound to DNA](docs/images/canonical/p53-dna.jpg) | ![RNA polymerase II at the gene end](docs/images/canonical/transcription-end.jpg) |
| ![Human 80S ribosome with tRNA and nascent peptide](docs/images/canonical/translation.jpg) | ![ACTB β-actin protein product](docs/images/canonical/actin.jpg) |

See [Canonical scene and detail views](docs/canonical-scene.md) for all six panels and the scale table.

## Flythrough and interactive viewer

The [interactive web showcase](https://jjfroehlich.github.io/gene-regulation-at-scale-in-3d/) pairs a 66-second flythrough (with chapter markers) with a Three.js viewer for orbiting the scene in the browser.

<p align="center">
  <a href="https://jjfroehlich.github.io/gene-regulation-at-scale-in-3d/">
    <img src="docs/images/flythrough/flythrough-preview.gif" alt="Preview of the 66-second molecular flythrough" width="520">
  </a>
</p>

## Physical 3D-printed plaque

The scene is also adapted into a relief plaque for 3D printing. See [3D-printable sculptures](docs/3d-printing.md).

<p align="center">
  <img src="docs/images/print/v2-plaque-obsidian.jpg" alt="Resin relief plaque on a warm oak desk showing ACTB nucleic acids and 22 molecular complexes" width="75%">
</p>

## How to read the scene

Read the layout from bottom to top: genomic DNA (3,954 bp) bound by transcription factors and a nucleosome ends at RNA polymerase II, a gap with three dots reminds us of splicing and nuclear export, then mature mRNA (1,932 nt, including an 80 nt poly(A) tail) carrying RNA-binding proteins and a docked 80S ribosome, up to compact folded mRNA and finished β-actin (375 aa). Living eukaryotic cells are far more crowded and separate nuclear splicing from cytoplasmic translation.

## Origin

This 3D scene grew out of an earlier 2D scale collage assembled from RCSB PDB and BioNumbers references.

<p align="center">
  <img src="docs/images/history/gene_regulation_molecular_view_in_scale_v5_dark.jpg" alt="Earlier 2D scale collage of gene regulation" width="75%">
</p>

## Documentation

- [Canonical scene and detail views](docs/canonical-scene.md): six 20 nm close-ups and scale measurements.
- [3D-printable sculptures](docs/3d-printing.md): resin plaque, palettes, printability checks, and nylon prototype.
- [Workflow and build guide](docs/workflow.md): local rebuild commands for Windows, macOS, and Linux.
- [References and PDB sources](docs/references.md): all 23 PDB entries and literature links.
