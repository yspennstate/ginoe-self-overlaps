# Self-overlaps of complex eigenvalues of real Ginibre matrices

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25092390.svg)](https://doi.org/10.5281/zenodo.25092390)

Author: Yitzchak Shmalo, The Hebrew University of Jerusalem.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25092390

Current version on Zenodo: https://doi.org/10.5281/zenodo.25159810

For a nonreal eigenvalue of an n×n real Ginibre matrix, conditioned to lie at a given point at distance of order √n
from the real axis, we prove that its diagonal overlap (the self-overlap of its left and right eigenvectors) has the
same limiting law as for complex Ginibre matrices. At the spectral edge the limit has the density found by Fyodorov
for the complex ensemble, and in the bulk it is the inverse Gamma law of Bourgade and Dubach. Würfel, Crumpton and
Fyodorov computed the mean self-overlap in this setting, observed the agreement of the full laws in simulations, and
posed its proof as an open problem. The proof compares the two ensembles in real and complex Schur coordinates. Real
Schur blocks near the tagged eigenvalue produce the same independent exponential factors as the complex Schur
entries, and the logarithmic contribution of the distant eigenvalues concentrates around a deterministic quantity
that is the same for both ensembles.

## Files

- `ginoe-overlaps.tex`, `ginoe-overlaps.pdf`: the paper.
- `edge_check.py`: checks numerically that Fyodorov's edge density integrates to the edge eigenvalue density, and
  compares the edge self-overlaps of real and complex Ginibre matrices by Monte Carlo. Run
  `python edge_check.py 200 3000 11` (NumPy and SciPy); output in `output_edge_check_n200.txt`.
