# Physical-Optics RCS and Radar Detection Toolkit

A compact MATLAB toolkit for the **monostatic radar cross section of faceted bodies** by physical optics (PO). It is validated against closed-form results for canonical targets, and comes with the radar range equation to turn a signature into a detection range. It is small enough to read in one sitting, and exact where PO allows it to be.

![PO hot spots on the NASA almond while the radar sweeps around it](docs/figures/almond_hotspots.gif)

![MATLAB](https://img.shields.io/badge/MATLAB-R2020b%2B-orange) ![dependencies](https://img.shields.io/badge/toolboxes-none-brightgreen) ![tests](https://img.shields.io/badge/tests-7%20passing-brightgreen) ![license](https://img.shields.io/badge/license-MIT-blue)

> This toolkit was written for the signature stage of a UAV research project ([mission digital twin](https://github.com/billy-opticsatcom/uav-satcom-mission-digital-twin)). **This repository contains only the method and canonical targets.** No aircraft geometry, coating data or signature results are included or will be added.

## What it does

```matlab
addpath src
[V, F] = canonical_mesh('almond', 120, 96);               % or your own closed, outward triangle mesh
az = 0:0.5:180;
sigma = po_rcs(V, F, 9.92e9, az, zeros(size(az)));        % m^2, radar direction (az, el) in degrees
radar = struct('Pt', 50e3, 'G', 35, 'f', 3e9, 'B', 1e6, 'NF', 3, 'L', 6, 'SNRmin', 13, 'Nint', 16);
R = detection_range(sigma, radar);                        % m
```

| Function | Purpose |
|---|---|
| `po_rcs(V, F, f, az, el, gamma)` | Monostatic PO RCS of a triangle mesh. It takes optional per-facet reflection coefficients (coatings) and can return per-facet contributions for hot-spot maps |
| `canonical_mesh(kind, ...)` | Plate, icosphere, capped cylinder, double wedge, and the NASA almond EM benchmark |
| `detection_range(sigma, radar)` | Radar range equation, with optional coherent integration |

## Method

For a perfectly conducting body illuminated from direction **û**, physical optics gives:

$$\sigma = \frac{4\pi}{\lambda^2}\left|\sum_{\text{lit } f} \Gamma_f\,(\hat n_f\cdot\hat u)\int_{f} e^{\,j2k\,\hat u\cdot\mathbf r}\,dA\right|^2$$

- **Exact facet integrals.** The integral over each flat triangle is evaluated in closed form. A Gordon-type result is written as a second divided difference of $e^{jx}$ at the three vertex phases $2k\,\hat u\cdot\mathbf r_i$. It has stable limits when two or all three phases coincide (normal incidence, an edge perpendicular to the look direction). So facets need **not** be smaller than λ/8 on flat regions: a 1 m plate is two triangles.
- **Illumination.** Facets are lit when $\hat n\cdot\hat u>0$ (back-face test). No self-shadowing is computed, so the method is meant for convex or mildly concave bodies.
- **Coatings.** A per-facet complex reflection coefficient $\Gamma_f$ scales each contribution: a simple model for treated zones.
- **Not included (by design).** Edge diffraction, creeping waves, traveling waves, cavities and multiple bounces. PO is a specular, high-frequency model. Its nose-on values for low-observable shapes are therefore lower bounds.

## Validation

![Validation against canonical results](docs/figures/demo_rcs_validation.png)

| Case | Reference | Result |
|---|---|---|
| 1 m × 1 m plate, 3 GHz, principal-plane cut | $4\pi A^2/\lambda^2\,\mathrm{sinc}^2(ka\sin\theta)\cos^2\theta$ | identical to < 0.01 dB out to 60° (2 triangles) |
| 1 m sphere, 3 GHz | optical limit $\pi a^2$ | within 1 % from 5 k facets |
| Cylinder a 0.2 m, L 1.5 m, broadside, 1–12 GHz | $2\pi a L^2/\lambda$ | within 0.1 dB |
| NASA almond, 9.92 GHz | public EM benchmark geometry | PO azimuth cut shown. Compare with published measurements: PO misses the tip diffraction nose-on |
| Detection range | fourth-root law | $R(16\sigma)/R(\sigma)=2$ exactly |

These are encoded as unit tests:

```matlab
results = runtests('tests')
```

## Why the fourth-root law matters

Detection range scales with $\sigma^{1/4}$. Cutting the RCS by 10 dB reduces the range by only a factor of 0.56; cutting it by 20 dB, by a factor of 0.32. A signature is therefore always judged against a geometry: which radar, at which aspect angle, along which route, and for how long. The toolkit's `detection_range` and per-facet contributions are the building blocks for that kind of route-exposure analysis.

## Runnable demo

```matlab
cd demo
demo_rcs_validation
```

It reproduces the validation figure above in a few seconds and uses base MATLAB only.

## Repository structure

```
.
├── src/
│   ├── po_rcs.m               PO solver with exact triangle integrals
│   ├── canonical_mesh.m       plate, sphere, cylinder, wedge, NASA almond
│   └── detection_range.m      radar range equation
├── tests/test_po_rcs.m        canonical checks (MATLAB unit tests)
├── demo/demo_rcs_validation.m
└── docs/figures/
```

## References

- E. F. Knott, J. F. Shaeffer, M. T. Tuley, *Radar Cross Section*, 2nd ed., SciTech, 2004.
- W. B. Gordon, "Far-field approximations to the Kirchhoff–Helmholtz representations of scattered fields," *IEEE Trans. Antennas Propag.*, 1975.
- A. C. Woo, H. T. G. Wang, M. J. Schuh, M. L. Sanders, "Benchmark radar targets for the validation of computational electromagnetics programs," *IEEE Antennas Propag. Mag.*, 1993 (NASA almond).
- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill, 2001.

## Citation and license

Cite with [CITATION.cff](CITATION.cff). Released under the [MIT License](LICENSE). Issues and pull requests are welcome.
