# Partial-wave sums and greybody bounds for a bumblebee black hole

**Habib Hamam** · [ORCID](https://orcid.org/0000-0002-5320-1012) · v1.0.0 · MIT

This software examines the analytical transmission functions and evaporation estimates in [Heidari and Araújo Filho, JHEAp 56, 100780](https://doi.org/10.1016/j.jheap.2026.100780). It is the computational supplement to the Comment on that article. The sole author of the software and notebook is Habib Hamam.

## Reproduce

Use Python 3.9 or later with the standard library. Run `python3 verify.py` without optimization, or run the cells in `Hamam_JHEAp_Evaporation_v1.ipynb` in order in a Python 3 notebook environment. Both routes print the checks and store the numerical lists in rows and data. No network, random inputs or external files are required. The CSV files contain reference outputs.

* rows.csv compares the printed Table 3 frequency scan and the first-order integral in Eq. (102) using inferred initial and final masses 2 and 0.2. The last column is published divided by calculated. At frequency 0.60 the ratio is about 20.86.
* data.csv compares the selected modes T2, V2, S2 and Psi52 with thermal sums T, V, S and Psi per radiating degree of freedom. These are tensor, vector, scalar and spinor functions. The last column is the vector to tensor ratio. The angular cutoffs are 8 and 8.5 and the dimensionless frequency cutoff is 80.

The program checks the single versus squared transmission factor, a sharp capture cutoff, two independent mass quadratures, analytic estimates, two thermal grids, rectangle bounds and area conventions. For the printed functions the tensor contribution goes from largest among selected modes to smallest among sums. The calculations do not solve the scattering problem or rank exact luminosities. The normalization examples distinguish surface area from capture cross section.
