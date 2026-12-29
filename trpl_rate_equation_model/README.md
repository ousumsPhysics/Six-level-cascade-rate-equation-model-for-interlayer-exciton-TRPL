# Six-level cascade rate-equation model for interlayer-exciton TRPL

MATLAB code and data for the rate-equation fit in Chapter 6 (Section 6.5, Fig. 6.5) of the PhD thesis
*"2D Materials and Their Twisted Heterostructures: From Quantifying Interfaces to Probing Emergent Physics"*
(Mainak Mondal, IISc). The data are TRPL traces of interlayer excitons in a reconstructed, H-type MoSe₂/WSe₂
heterostructure (Mondal et al., *Nano Lett.* 2026, 26, 15, 5162–5170).

## Model

Level 6 is a hot interlayer-exciton state populated by the pump, levels 5–2 are bright excitonic states, and
level 1 is the ground state. Decay from level *i* is split equally into all lower levels, so the only free
parameters are the five total decay rates Γ₆…Γ₂ (ns⁻¹):

```
dN6/dt = R(t) N1 − Γ6 N6
dN5/dt = (Γ6/5) N6 − Γ5 N5
dN4/dt = (Γ6/5) N6 + (Γ5/4) N5 − Γ4 N4
dN3/dt = (Γ6/5) N6 + (Γ5/4) N5 + (Γ4/3) N4 − Γ3 N3
dN2/dt = (Γ6/5) N6 + (Γ5/4) N5 + (Γ4/3) N4 + (Γ3/2) N3 − Γ2 N2
dN1/dt = −R(t) N1 + (Γ6/5) N6 + (Γ5/4) N5 + (Γ4/3) N4 + (Γ3/2) N3 + Γ2 N2
```

The pump is a Gaussian, R(t) = R_peak·exp(−((t − t_c)/w)²), with t_c = 0.5 ns and w = 0.1 ns (FWHM ≈ 0.17 ns).
Model populations N5–N2 are peak-normalized and fitted to the normalized TRPL traces by least squares.

## Files

| File | Content |
|---|---|
| `fit_trpl.m` | Fitting script (model, residuals, fit and plot) |
| `trpl_dataset.mat` | Variable `dataset` (5 × 873): row 1 = time (ns); rows 2–5 = normalized TRPL traces assigned to N5, N4, N3 and N2 (four consecutive emission energies in the 1.384–1.387 eV window) |

## Usage

Requires MATLAB with the Optimization Toolbox. Run `fit_trpl.m` from the folder containing `trpl_dataset.mat`.
The script prints the fitted rates Γ₆…Γ₂ and plots data and fits. With the supplied data it gives
Γ ≈ 0.41, 1.67, 0.36, 0.11 and 0.05 ns⁻¹.

## Limitations

- Equal branching minimises the number of free parameters but is not unique; the fitted Γᵢ are effective,
  model-dependent rates.
- The pump is a Gaussian approximation; no deconvolution with the instrument response is performed.
- The model decays to zero, whereas the measured traces retain a small residual tail at long times, which the
  model does not include.
