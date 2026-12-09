[← Overview](../README.md)

# 3D-printable molecular sculptures

Here we have two 3D-printable models of *ACTB* gene regulation: a single-piece plaque built for high-detail resin printing, and an eight-piece modular fragile sculpture for nylon printing.

## Comparison of the two models

| Feature | Resin specimen plaque | Modular nylon prototype |
| :--- | :--- | :--- |
| Printing process | MSLA/SLA resin or full-color WJP/PolyJet | HP MJF nylon (PA11-HP) or SLS |
| Typical resolution | 0.025–0.05 mm layers (0.02–0.05 mm XY) | 0.08–0.10 mm layers (~0.3–0.5 mm min feature) |
| Physical scale | 1 nm = 1.5 mm | 1 nm = 1.0 mm |
| Dimensions (mm) | 196.0 × 196.0 × 48.1 | 278.7 × 157.1 × 149.6 |
| Protein complexes | 22 | 16 |
| Nucleic acid geometry | All-atom B-DNA and ssRNA surfaces | Procedural helices and tubes |
| Structural approach | Single relief board with open 4×4 waffle back | Eight flat modules with hidden internal sockets |

## Resin specimen plaque

The plaque places genomic DNA, unspliced pre-mRNA, and mature mRNA in equal-width columns on the left, with β-actin at the top. 21 proteins and protein complexes are arranged on the right, roughly ordered by function and in relation to the molecules in the left column. 

<p align="center">
  <img src="images/print/v2-plaque-sheet.jpg" alt="Four-view showcase of the resin specimen plaque with desk scale, macro close-up, top view, and technical legend" width="100%">
</p>

### Painting and full-color palettes

Four color palettes are rendered as inspiration below:

<p align="center">
  <img src="images/print/v2-plaque-palettes.jpg" alt="Four painting reference palettes for the specimen plaque on matte black" width="100%">
</p>

### Manufacturability checks

Before printing, the exported mesh (1,850,000 triangles, 155.9 cm³, about 179 g in standard resin) is tested for manifold integrity, trapped cavities, overhang area at a 40-degree tilt, and peel-force ratio. 

| Metric | Measured value |
| :--- | ---: |
| Non-manifold edges | 0 |
| Enclosed resin cavities | 0 |
| 1st-percentile wall thickness (mm) | 0.51 |
| 5th-percentile wall thickness (mm) | 0.64 |
| Median wall thickness (mm) | 2.37 |
| Surface area at least 1.0 mm thick (%) | 77.3 |
| Front overhangs over 45 degrees at 40-degree tilt (%) | 11.7 |
| Peak peel cross-section ratio | 2.35 |

<p align="center">
  <img src="images/print/v2-plaque-dfm-heatmaps.jpg" alt="Front and back wall-thickness heatmaps of the resin specimen plaque" width="100%">
</p>

## Modular nylon prototype

This earlier prototype converts the canonical scene into a plug-together sculpture standing on the genomic DNA base. 

| Assembled sculpture | Packed eight-piece build plate |
| :---: | :---: |
| ![Assembled eight-piece nylon prototype](images/print/v1-mjf-assembled.jpg) | ![Eight flat modules packed on a single build plate](images/print/v1-mjf-packed-plate.jpg) |

### Manufacturability checks

Some structural details needed to be smoothened out during the preparation for printing and support arch was added to hold the heavy ribosome. Each module passed wall-thickness audits and 3D voxel finite-element checks for gravity sag, depowdering blast, and handling shock. This was printed successfully in PA11-HP nylon by the provider JLC3DP.

| Top wall-thickness heatmap | Bottom wall-thickness heatmap |
| :---: | :---: |
| ![Top wall-thickness heatmap for the nylon prototype](images/print/v1-mjf-dfm-thickness.jpg) | ![Bottom wall-thickness heatmap for the nylon prototype](images/print/v1-mjf-dfm-thickness-bottom.jpg) |

<p align="center">
  <img src="images/print/v1-mjf-dfm-stress.jpg" alt="3D voxel finite-element stress heatmap for the nylon prototype" width="100%">
</p>

The fine structures that had to be smoothened for printing in MJF reduced the beauty of the molecular surfaces, and the structural support arch and structural cross-bars at the bottom distracted from the overall aesthetic. 

To export either print model, its preview sheets, or its manufacturability reports locally, see [Workflow and build guide](workflow.md).
