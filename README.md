# Assessment of RANS Wall Functions for Predicting Aerothermal Heating in Hypersonic Cold-Wall Flows

Master’s thesis by Michael Roman Gnadlinger, Chair of Aerodynamics and Fluid Mechanics, Technical University of Munich (TUM), 2026.

**[Read the master’s thesis (PDF)](Master_Thesis_Gnadlinger.pdf)**

> Please note that this repository does not necessarily represent the exact final version that was officially submitted and graded.

## Abstract

Aerodynamic heating poses a major challenge in hypersonic flight, making thermal design a central consideration in vehicle development. This requires accurate prediction of both the heating imposed by the flow and the resulting temperatures within the vehicle structure. Coupled simulations of the flow and structural heat conduction throughout the flight trajectory are computationally demanding, limiting the speed of design iterations. Wall functions offer a way to reduce this cost by relaxing the near-wall mesh requirements of Reynolds-averaged Navier–Stokes simulations. This work investigates existing analytical wall functions, implements them within a computational framework, and systematically assesses their accuracy in predicting aerothermal heat-flux. By isolating individual sources of error, the study identifies promising wall-function closures but reveals that their performance is substantially constrained by the underlying turbulence models and conventional meshing practices. Both retain assumptions that are shown to not reliably extend to hypersonic flows over strongly cooled walls. A novel mesh-resolution criterion addresses the latter limitation and challenges the longstanding assumption that wall functions inherently struggle in the buffer layer. The turbulence-model assessment further identifies the assumption of a constant turbulent Prandtl number as a likely source of discrepancies in predicted heat-flux and thermal boundary layer profiles. These findings demonstrate that reliable application of analytical wall functions requires joint assessment of closure accuracy, mesh resolution, and turbulence modelling, and identify priorities for improving the accuracy and computational efficiency of hypersonic aerothermal predictions.

Furthermore, proceeding through this work, various important corrections were discovered and successfully submitted for correction, most notably a correction to the momentum thickness definition in Schlichting’s Boundary Layer Theory [1], a typo in the reported viscosity law constant, hindering reproducibility, in Malik and Anderson’s laminar boundary layer paper [2] and an error in the implementation of the compressible Spalart–Allmaras turbulence model in OpenFOAM. For completeness, the accepted proofs and arguments supporting these and other corrections are in the appendices E and F.

## Overview

The thesis evaluates how well the Li and Griffin wall functions predict heat flux and shear stress on hypersonic cold-wall flat plates. The study compares wall-resolved Reynolds-averaged Navier–Stokes (RANS) simulations with direct numerical simulation (DNS), tests the wall functions on prescribed boundary-layer profiles, and examines how mesh spacing affects the coupled predictions.

### Isolating sources of error

![Four steps in the assessment, from the wall-resolved baseline to a recovery test with a fitted wall function](readme_imgs/figure-7-1-error-isolation.png)

*Figure 7.1. The diagnostic sequence examines how turbulence modelling, wall-function closure, and mesh resolution influence the predictions.*

### A boundary-layer-informed mesh criterion

<img src="thesis/07_Error_Isolation_Results/Figures/WallFunctions/M6Tw025_3pct_envelope.png" alt="Allowable cell-centre spacing drops sharply near the temperature peak in the Mach 6 case" width="460">

*Figure 7.23. The Mach 6 case requires tighter wall-normal spacing near the temperature maximum to meet the 3% tolerance on local discretization errors.*

### Effect on wall heat flux and shear stress

| Conventional meshes | Boundary-layer-informed meshes |
| --- | --- |
| ![Conventional meshes show a pronounced error peak in the buffer layer](thesis/07_Error_Isolation_Results/Figures/WallFunctions/04_ConvMesh_Li_LowHM3.png) | ![Boundary-layer-informed meshes remove the pronounced buffer-layer error peak](thesis/07_Error_Isolation_Results/Figures/WallFunctions/04_3pctMesh_Li_LowHM3.png) |

*Figure 8.1 (first two panels). In the LowH_M3 case, the informed meshes remove the pronounced buffer-layer error peak for the Li wall function. Both plots show errors relative to DNS, with dashed lines marking the wall-resolved Spalart–Allmaras baseline. The horizontal axis shows first-cell location on the left and wall-function sampling location on the right.*

## Repository contents

- [`data/`](data/) contains the thesis simulation data, including case files, saved results, and supporting OpenFOAM/HiSA code. The archives use Git LFS. See the [data guide](data/README.md) for download and extraction instructions.
- [`thesis/`](thesis/) contains the original LaTeX project and all figures used in the thesis PDF. The main source file is [`main.tex`](thesis/main.tex).
