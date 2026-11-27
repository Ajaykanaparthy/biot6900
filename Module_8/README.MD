# BIOT 6900 — Module 8: Single-Cell & Spatial Omics

**Name:** Ajay Kanaparthy
**Target Gene:** EPCAM
**Disease worked on:** Breast Cancer

This assignment analyzes EPCAM expression using single-cell
RNA sequencing and spatial transcriptomics.

I analyzed 18,388 cells from 10 donors and 3,798 spatial spots.
I compared Harmony and scVI for batch integration and examined
spatial domains, Moran's I, and neighborhood enrichment.

scVI, Harmony, and the spatial analyses ran successfully.
The highly variable gene selection initially produced a
numerical error, which was resolved using span=0.7.
