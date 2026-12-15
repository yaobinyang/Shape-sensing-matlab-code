# Cosserat Rod Shape Sensing for Distributed Fiber Optic Sensors (MATLAB)

MATLAB code that reconstructs the 3-D deformed shape of a rod-like structure
(a cable, a pile, a buried pipeline) from **distributed fiber optic strain
measurements** (DFOS: BOTDR/DSTS, OFDR/Luna, etc.), and quantifies how strain
measurement noise propagates into the reconstructed shape.

The model treats the host structure as a **Cosserat rod**. The strains measured
along several fiber cables attached to the rod are inverted for the rod's
curvature/twist (Darboux) and stretch/shear strains. The rod kinematics are then
integrated along its length. Measurement noise is modeled as spatial white
noise, so the reconstruction becomes a **stochastic differential equation (SDE)**.
This gives the mean shape *and* its error bounds.

[![Watch the shape-sensing short video on YouTube](https://i.ytimg.com/vi/V-f6sZhzwOA/oar2.jpg)](https://www.youtube.com/shorts/V-f6sZhzwOA)

---

## Two branches

| Branch | What it does |
|---|---|
| **`main`** | The general method of the MSSP paper. Solves for every rod strain the cables can resolve: bending, **twist**, shear and elongation. |
| **`claremont`** | The buried water pipeline crossing the Hayward Fault (Jasiak et al.). Same solver, but the bending and twist strains **u are held at their initial values** and only the elongation v₃ is solved for. Holds the pipeline data and scripts. |

Use `main` unless you want the pipeline results.

| Paper | Branch |
|---|---|
| Yang, Y., Luo, L., Jasiak, M., Wang, C.-C., Chiu, S.-H., & Soga, K. (2025). Cosserat rod-based modeling and stochastic analysis for distributed fiber optics shape-sensing. *Mechanical Systems and Signal Processing*, 241, 113457. [doi:10.1016/j.ymssp.2025.113457](https://doi.org/10.1016/j.ymssp.2025.113457) | `main` |
| Jasiak, M., Yang, Y., Wang, C.-C., Chiu, S.-H., Luo, L., Hubbard, P., Xu, Y., Zhang, Y., Bürgmann, R., & Soga, K. (2026). Transforming critical water pipelines into seismic fault movement sensors. *Geophysical Research Letters*, 53(22), e2026GL123978. [doi:10.1029/2026GL123978](https://doi.org/10.1029/2026GL123978) | `claremont` |
| Shin, G.-B., Yang, Y., Pelecanos, L., Mevoli, F. A., Yeskoo, A., Shantz, T., & Soga, K. (2026). Distributed fiber optic sensing for monitoring piles under eccentric load. *Journal of Geotechnical and Geoenvironmental Engineering*, 152(9), 04026089. [doi:10.1061/JGGEFK.GTENG-14998](https://doi.org/10.1061/JGGEFK.GTENG-14998) | `main` (method only; the pile data are not included) |

---

## Getting started

The code was tested with **MATLAB R2023b**. The solver needs no toolbox. Drawing over the
laboratory video needs the Image Processing Toolbox and a codec for `.MTS` files on your
operating system; without them the shapes are drawn without video frames.

```bash
git lfs install
git clone https://github.com/yaobinyang/Shape-sensing-matlab-code.git
```

Git LFS downloads the laboratory video (about 600 MB). Without it, the laboratory example
still runs and only leaves out the video frames.

Run an example from any folder:

| Script | Content | Time |
|---|---|---|
| `examples/synthetic_rod.m` | 100 m rod with six helical and three straight cables (Section 3.3). Compares all solvers. | 0.5 min |
| `examples/mooring_line.m` | Mooring line with one straight and three helical cables (Section 4.3), synthetic strains. Shows what twist does to the shape. | 5 s |
| `examples/lab_rod.m` | Laboratory test on a commercial 3D sensor (Section 4.2), measured strains and video. Draws the six shapes of Fig. 13. | 0.5 min |

`tests/run_tests.m` checks the whole scheme (about one minute).

---

## Using it on your own data

```matlab
setup_paths
s       = 0:0.1:10;                                   % arc length of the gauges along the rod axis [m]
axis0   = [0*s; 0*s; s];                              % rod before deformation, 3 x N [m]
cables  = [make_cables(0.02, 0, 0), ...               % one straight cable
           make_cables(0.01, 5, 2*pi*(0:2)/3)];       % three helical cables, 5 turns per metre
strain  = ...                                         % 4 x N, one row per cable, not in microstrain

opts = default_options();
opts.noise_std = 20e-6;
opts.reference_director = [1 0 0];                    % direction of d1, where cable angle 0 points
result = shape_sensing(s, axis0, cables, strain, opts);

plot_rod(result)
```

A cable sits at `x1 = R cos(2*pi*omega*s + theta)`, `x2 = R sin(2*pi*omega*s + theta)`, measured
from director d1 towards d2. `opts.reference_director` sets d1 at the first gauge; if it is left
empty, a horizontal direction is picked (see `result.D0(:,1,1)`). `help shape_sensing` lists all inputs and results;
`help default_options` lists all options.

### Which strains are solved for

With `opts.strains = "auto"` the code takes the first set the cables can resolve at every gauge:

| Example layout | Strains solved for |
|---|---|
| Three straight and three or more helical cables; or two sets of three helical cables with different pitch | u₁ u₂ u₃ v₁ v₂ v₃ |
| One straight and three helical cables; three straight and one helical cable | u₁ u₂ **u₃** v₃ |
| Three or more straight cables, not all in one plane with the axis; or helical cables that are all alike | u₁ u₂ v₃ |
| Two straight cables, not opposite each other | u₁ u₂ (elongation is taken as zero) |
| One cable; or straight cables all in one plane with the axis, such as two opposite ones | v₃ |

**Two opposite straight cables** measure bending in their own plane only, and `"auto"` then solves for
elongation alone, with a warning. To get the bending, place them at `theta = 0` and `pi`, point
`opts.reference_director` at the first one and set `opts.strains = ["u2","v3"]`.

Helical cables that are all alike (same radius and pitch) cannot tell twist from elongation, however
many there are. Add a straight cable to measure twist. Layouts of two straight and two helical
cables, or one of each, lose a strain at some positions along the rod; `"auto"` then takes a
smaller set.

u₁, u₂ are bending, u₃ is twist, v₁, v₂ are shear and v₃ is elongation. Strains that are not
solved for stay at their initial values. You can also name the strains yourself, for example
`opts.strains = ["u1","u2","v3"]`. The same set is used for the shape and for its error bound.

### Assumed error of strains that cannot be measured

Straight cables do not react to twist or shear, so the strain noise says nothing about the
error of these strains. `opts.unresolved_error` assigns one (Section 4.2). The laboratory
example uses `0.01`, that is 1 % for twist and for each shear strain, which gives a bound of
about 3 cm at the end of the 4 m rod instead of 2 mm. The default is 0.

Each such strain gets its own white-noise source of this strength, placed in its row of the
noise matrix C of Eq. (33). So 0.01 means 1 % when averaged over one metre of rod.

### Solvers

| `opts.method` | Result |
|---|---|
| `"moments"` (default) | Mean shape and error bound from ODEs (Algorithm 1) |
| `"piecewise"` | Shape for constant strain in each gauge, exact (Eq. 28), no error bound |
| `"weak_rk"` | Random shapes, weak order 2.0 Runge-Kutta scheme (Appendix C) |
| `"milstein"` | Random shapes, Milstein scheme (Eq. 43). Needs many substeps |
| `"monte_carlo"` | Random strain readings, each solved separately (Algorithm 3) |

`opts.nonlinear = true` solves the full strain equation instead of its linear form, Eq. (23).
It matters for large deformation: in the 100 m example the linear form is off by 1.1 m, the
nonlinear one by 3 mm. The full equation uses the Green-Lagrange strain, so convert fiber readings
`e` (change of length per length) first: `strain = e + e.^2/2`. Below 0.1 % strain the
difference is negligible.

---

## Limits

- The cable direction is that of a helix on a *straight* rod (Eq. 15). This is exact for
  straight cables, and for helical cables if the rod is straight before deformation. For
  helical cables on an initially curved rod it is an approximation.
- The first gauge is the fixed point. `align_at_point` moves a shape so that another gauge is
  fixed, but `rms_error` still refers to the first one; `help align_at_point` explains how to get
  a bound about another gauge.

---

## Code map

| Folder | Content |
|---|---|
| `src/` | `shape_sensing.m` (start here), `default_options.m` |
| `src/cables/` | Cable layout and position |
| `src/strain/` | Cable strain, its derivatives, choice of strains, least-squares solution |
| `src/rod/` | Initial directors and strains, integration of the rod equations, beam solution for comparison |
| `src/noise/` | Noise matrix, error-bound ODEs, random samples |
| `src/plotting/` | Figures |
| `examples/`, `tests/`, `data/` | Examples, tests, laboratory data |

Comments give the equation numbers of the MSSP paper. "Corrected" marks equations with a
misprint in the article. The paper writes one director per *row* of D; the code stores one per
*column*.

---

## Changes since version 1.1

The code was restructured. The old scripts, all in one folder, are in the Git history up to
commit `6842451`. These errors were fixed:

- **Twist and bending.** The solver for freely placed cables returned elongation only, and twist
  was left out for fewer than six cables. Both are now solved for where the cables allow it.
- **Noise of a reduced strain set.** The error bound could use a different set of strains than
  the shape. Both now use the same set.
- **Weak Runge-Kutta scheme.** The support values U were built from R instead of Y, one sum was
  overwritten, and the strains were taken at the end of each step only.
- **Milstein scheme.** One term was multiplied by ΔW instead of Δs.
- **Error-bound ODEs.** The bound was the difference of two large numbers, which made small
  bounds inaccurate. The covariance is now integrated directly.

---

## Citation

Please cite the archived version of this code:

> Yang, Y. (2026). *Cosserat Rod Shape Sensing for Distributed Fiber Optic Sensors: MATLAB Code with Stochastic Error Propagation* [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.20028773

(This DOI always resolves to the latest version; each release also has its own version DOI on the Zenodo page.)

and the method paper:

> Yang, Y., Luo, L., Jasiak, M., Wang, C.-C., Chiu, S.-H., & Soga, K. (2025). Cosserat rod-based modeling and stochastic analysis for distributed fiber optics shape-sensing. *Mechanical Systems and Signal Processing*, 241, 113457. https://doi.org/10.1016/j.ymssp.2025.113457

---

## Contact

Yaobin Yang, Department of Civil and Environmental Engineering, University of California, Berkeley. yangyaobin@berkeley.edu

Questions and bug reports: please open a GitHub issue.
