# Reading list

Papers are cited here, not committed. Local copies: `C:\Research\RCWA`.
Citations marked † were listed from memory: check volume and pages when the paper is found.

## In C:\Research\RCWA

### With FDTD or FEM comparisons

| Paper | Structure | Compared with | Use |
|---|---|---|---|
| J. Schlipf, I. A. Fischer, "Rigorous coupled-wave analysis of a multi-layered plasmonic integrated refractive index sensor," Opt. Express 29, 36201 (2021) | Multilayer: nanohole array on Ge/Si | FDTD (Lumerical) | Multilayer check: spectra and convergence with the number of orders |
| S. Peng, X. Zhang, "Rigorous coupled-wave analysis of multilayer metal-insulator aperture-particle composite periodic arrays," IEEE AWPL 24, 1615 (2025) | Multilayer metal-insulator arrays (THz) | FDTD and FEM | Where plain RCWA converges badly; adaptive spatial resolution and normal-vector fixes |
| K. W. Robertson, R. R. LaPierre, J. J. Krich, "Efficient wave optics modeling of nanowire solar cells using rigorous coupled-wave analysis," Opt. Express 27, A133 (2019) | GaAs nanowire arrays | S4, FDTD-type | Near-field accuracy and its limits |
| X. Xiang, M. J. Escuti, "Numerical modeling of polarization gratings by rigorous coupled wave analysis," Proc. SPIE (2016) | Polarization gratings (anisotropic) | FDTD | Outside the isotropic scope; a model RCWA-vs-FDTD comparison |

### Formulation, speed, near fields

- S. Peng, G. M. Morris, "Efficient implementation of rigorous coupled-wave analysis for surface-relief gratings," JOSA A 12, 1087 (1995).
- M. Weismann et al., "Accurate near-field calculation in the rigorous coupled-wave analysis method," J. Opt. 17, 125612 (2015).
- J. Xu, M. D. B. Charlton, "Highly efficient rigorous coupled-wave analysis implementation without eigensystem calculation," IEEE Access (2024). GPU-relevant.
- L. Wang et al., "2D rigorous coupled wave analysis with adaptive spatial resolution for a multilayer periodic structure," Opt. Express 30, 21295 (2022).
- "Modified rigorous coupled-wave analysis for grating-based plasmonic structures with a delta-thin conductive channel: far- and near-field study," JOSA A 38, 157 (2021). Compared with COMSOL.
- N. Y. Chang, C. J. Kuo, "Algorithm based on rigorous coupled-wave analysis for diffractive optical element design," JOSA A 18, 2491 (2001).

## To find

### RCWA formulation

1. M. G. Moharam, E. B. Grann, D. A. Pommet, T. K. Gaylord, "Formulation for stable and efficient implementation of the rigorous coupled-wave analysis of binary gratings," JOSA A 12(5), 1068 (1995), doi:10.1364/JOSAA.12.001068. Tabulated results: the first numerical check. Companion: "Stable implementation of the rigorous coupled-wave analysis for surface-relief gratings: enhanced transmittance matrix approach," JOSA A 12(5), 1077 (1995), doi:10.1364/JOSAA.12.001077.
2. P. Lalanne, G. M. Morris, "Highly improved convergence of the coupled-wave method for TM polarization," JOSA A 13, 779 (1996)†.
3. L. Li, "Use of Fourier series in the analysis of discontinuous periodic structures," JOSA A 13, 1870 (1996)†. The factorization rules.
4. L. Li, "New formulation of the Fourier modal method for crossed surface-relief gratings," JOSA A 14, 2758 (1997)†. 2D periodic structures.
5. L. Li, "Formulation and comparison of two recursive matrix algorithms for modeling layered diffraction gratings," JOSA A 13, 1024 (1996)†. S-matrix stacking.
6. R. C. Rumpf, "Improved formulation of scattering matrices for semi-analytical methods that is consistent with convention," PIER B 35, 241 (2011)†.
7. T. Schuster et al., "Normal vector method for convergence improvement using the RCWA for crossed gratings," JOSA A 24, 2880 (2007)†.
8. V. Liu, S. Fan, "S4: A free electromagnetic solver for layered periodic structures," Comput. Phys. Commun. 183, 2233 (2012).
9. J. P. Hugonin, P. Lalanne, "RETICOLO software for grating analysis," arXiv:2101.00901†.

### FDTD

10. A. Taflove, S. C. Hagness, *Computational Electrodynamics: The Finite-Difference Time-Domain Method*, 3rd ed. (Artech House, 2005).
11. A. F. Oskooi et al., "MEEP: A flexible free-software package for electromagnetic simulations by the FDTD method," Comput. Phys. Commun. 181, 687 (2010)†.

### Metasurfaces (isotropic dielectric posts)

12. A. Arbabi, Y. Horie, A. J. Ball, M. Bagheri, A. Faraon, "Subwavelength-thick lenses with high numerical apertures and large efficiency based on high-contrast transmitarrays," Nat. Commun. 6, 7069 (2015), doi:10.1038/ncomms8069. First single-layer target: phase vs post diameter.
13. S. J. Byrnes, A. Lenef, F. Aieta, F. Capasso, "Designing large, high-efficiency, high-numerical-aperture, transmissive meta-lenses for visible light," Opt. Express 24, 5110 (2016)†. Limits of the local periodic approximation.
14. M. Khorasaninejad et al., "Metalenses at visible wavelengths: diffraction-limited focusing and subwavelength resolution imaging," Science 352, 1190 (2016)†.
15. A. Arbabi et al., "Miniature optical planar camera based on a wide-angle metasurface doublet corrected for monochromatic aberrations," Nat. Commun. 7, 13682 (2016)†.
16. Y. Zhou, I. I. Kravchenko, H. Wang, J. R. Nolen, G. Gu, J. Valentine, "Multilayer noninteracting dielectric metasurfaces for multiwavelength metaoptics," Nano Lett. 18(12), 7529 (2018), doi:10.1021/acs.nanolett.8b03017. Multilayer target.
17. R. Pestourie et al., "Inverse design of large-area metasurfaces," Opt. Express 26, 33732 (2018)†. Local periodic approximation vs full simulation.
18. P. Lalanne, P. Chavel, "Metalenses at visible wavelengths: past, present, perspectives," Laser Photonics Rev. 11, 1600295 (2017)†. Review.
