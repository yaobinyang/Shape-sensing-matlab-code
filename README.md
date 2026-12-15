# Claremont pipeline: shape sensing with fixed u (branch `claremont`)

MATLAB code and data for the buried water pipeline crossing the Hayward Fault, used in

> Jasiak, M., Yang, Y., Wang, C.-C., Chiu, S.-H., Luo, L., Hubbard, P., Xu, Y., Zhang, Y., Bürgmann, R.,
> & Soga, K. (2026). Transforming critical water pipelines into seismic fault movement sensors.
> *Geophysical Research Letters*, 53(22), e2026GL123978. https://doi.org/10.1029/2026GL123978

> **On this branch the strains u are fixed.** The bending strains u₁, u₂ and the twist u₃ of the
> pipe stay at their initial values u⁰, and the shear strains v₁, v₂ stay at zero. Only the
> elongation **v₃** is solved for. This is intended for this case.
>
> For any other structure use the branch [`main`](https://github.com/yaobinyang/Shape-sensing-matlab-code/tree/main),
> which solves for bending, twist, shear and elongation.

The setting is one line in `src/default_options.m`:

```matlab
opts.strains = "v3";      % main: "auto"
```

The solver itself is the same on both branches. Its options and code map are described in the
README of `main`.

---

## Run it

Tested with **MATLAB R2023b**. `csaps`, used to smooth the pipe axis, needs the
**Curve Fitting Toolbox**.

```bash
git clone -b claremont https://github.com/yaobinyang/Shape-sensing-matlab-code.git
```

Then run `examples/claremont.m` from any folder (about four minutes, or two without videos). It writes to `outputmedia/`:

| File | Content |
|---|---|
| `displacement_*.png`, `displacement_*.avi` | Displacement since the first survey, parallel and perpendicular to the fault and to the pipe, with the error band (1 standard deviation) |
| `elongation.png` | Elongation along the pipe in the last survey |
| `claremont_<number>_<date>.csv` | The same numbers for each survey |

`tests/run_tests.m` checks the solver and that u stays fixed (about one minute).

### Data (`data/claremont/`)

| File | Content |
|---|---|
| `Pipe_Strain_N_pipe_temp_comp.csv` | Temperature-compensated strain of the north cable [µε]. Rows: positions every 0.1 m. Columns: surveys, dates in the first row |
| `Pipe_Strain_S_pipe_temp_comp.csv` | Same, south cable |
| `Pipe_Strain_Z_pipe_temp_comp.csv` | Same, top cable |
| `pipe_coords_xyz_36pipe.csv` | Surveyed coordinates of the pipe axis at the same positions [m] |

The first 31 columns are surveys. The last eight are projections and are not used.

---

## Error band

The band is one standard deviation of the position from the strain noise of one survey, 40 µε per
gauge, with the fault as the fixed point. It reaches 0.40 mm along the fault.

The noise of v₃ is the one of a fit of u₁, u₂ and v₃ together, so the band leaves room for bending
although u is fixed in the shape itself. The fit of v₃ alone would give a band about 5.9 times
narrower. The noise of the first survey is not included.

---

## Changes from the earlier script `newclaremont.m`

The earlier script is in the Git history up to commit `6842451`.

- **Displacements and error band are the same.** Without random noise, the displacements agree
  within 0.01 mm.
- **The reference is now the shape of the first survey without random noise.** Before, it was one
  random path, so the curves shifted by up to a few tenths of a millimetre from run to run.
- **The band is computed exactly** instead of from 100 random samples. With u fixed, the direction
  of the pipe has no random part (`src/noise/elongation_band.m`).

---

## Citation

Please cite the archived version of this code:

> Yang, Y. (2026). *Cosserat Rod Shape Sensing for Distributed Fiber Optic Sensors: MATLAB Code with Stochastic Error Propagation* [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.20028773

(This DOI always resolves to the latest version, which may be the general solver of `main`. Each
release has its own version DOI on the Zenodo page.)

and the method paper:

> Yang, Y., Luo, L., Jasiak, M., Wang, C.-C., Chiu, S.-H., & Soga, K. (2025). Cosserat rod-based modeling and stochastic analysis for distributed fiber optics shape-sensing. *Mechanical Systems and Signal Processing*, 241, 113457. https://doi.org/10.1016/j.ymssp.2025.113457

---

## Contact

Yaobin Yang, Department of Civil and Environmental Engineering, University of California, Berkeley. yangyaobin@berkeley.edu

Questions and bug reports: please open a GitHub issue.
