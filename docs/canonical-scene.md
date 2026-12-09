[← Overview](../README.md)

# Canonical scene and detail views

The canonical Blender scene renders human *ACTB* (β-actin) gene regulation at a single physical scale (1 nm = 0.4 mm). 

## Shared-scale detail views

The below close-up panels use an identical 54 mm orthographic frame with a 20 nm scale bar:

| | |
| :---: | :---: |
| <img src="images/canonical/p53-dna.jpg" alt=""><br>p53 tetramer bound to promoter DNA ([3TS8](https://www.rcsb.org/structure/3TS8)) | <img src="images/canonical/nucleosome-loop.jpg" alt=""><br>Nucleosome core with wrapped DNA loop ([1AOI](https://www.rcsb.org/structure/1AOI)) |
| <img src="images/canonical/transcription-end.jpg" alt=""><br>RNA polymerase II at the gene end ([2E2I](https://www.rcsb.org/structure/2E2I)) | <img src="images/canonical/translation.jpg" alt=""><br>Human 80S ribosome with tRNA and nascent peptide ([4UG0](https://www.rcsb.org/structure/4UG0), [4TNA](https://www.rcsb.org/structure/4TNA)) |
| <img src="images/canonical/actin.jpg" alt=""><br>β-Actin protein product, 375 aa ([1J6Z](https://www.rcsb.org/structure/1J6Z)) | <img src="images/canonical/cas9-dna.jpg" alt=""><br>Cas9 with guide RNA and target DNA ([4UN3](https://www.rcsb.org/structure/4UN3)) |

## Biological scale reference

Molecular lengths and contour conversions are defined in `src/scene_manifest.json`.

| Molecule | Biological span | Contour or diameter (mm) | Structural components |
| :--- | :--- | ---: | :--- |
| ACTB genomic DNA | 3,954 bp (500 bp promoter + 3,454 bp gene) | 537.7 | B-form duplex: promoter, exons, and introns |
| ACTB mature mRNA | 1,932 nt (84 5′ UTR, 1,125 CDS, 643 3′ UTR, 80 poly(A)) | 231.8 | Extended strand (5′ UTR, CDS, 3′ UTR, poly(A) tail) plus compact folded form |
| Human 80S ribosome | Native cryo-EM 60S + 40S complex (4UG0) | 10.8 | Ribosomal proteins and rRNA |
| Nascent polypeptide | 40 aa emerging chain | 5.4 | Peptide chain exiting the 60S subunit |
| β-Actin protein | 375 aa (1J6Z) | 2.4 | Folded ACTB monomer |

To rebuild the scene, renders, or browser export locally, see [Workflow and build guide](workflow.md).
