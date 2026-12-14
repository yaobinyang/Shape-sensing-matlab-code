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

## Papers that use this code

| Paper | What the code is used for |
|---|---|
| Yang, Y., Luo, L., Jasiak, M., Wang, C.-C., Chiu, S.-H., & Soga, K. (2025). Cosserat rod-based modeling and stochastic analysis for distributed fiber optics shape-sensing. *Mechanical Systems and Signal Processing*, 241, 113457. [doi:10.1016/j.ymssp.2025.113457](https://doi.org/10.1016/j.ymssp.2025.113457) | Theory, verification on synthetic rods, laboratory validation |
| Jasiak, M., Yang, Y., et al. Transforming critical water pipelines into seismic fault movement sensors. *Geophysical Research Letters* (in review) | Shape sensing of a buried water pipeline crossing the Hayward Fault (`newclaremont.m`) |

If you use this code, please cite the Zenodo record (see [Citation](#citation)) and the MSSP paper above.

---

## Features

- Shape reconstruction from any number of straight or helical fiber cables at arbitrary positions on the rod cross-section.
- Straight or arbitrarily curved initial (reference) rod geometry.
- Linearized and fully nonlinear inversion of cable strains to rod strains.
- Stochastic error propagation, solved three ways for cross-checking:
  - an analytical mean/covariance ODE (`Cosserat_analytical_SDE*.m`),
  - weak Runge–Kutta and Milstein SDE integrators with Monte Carlo samples (`Cosserat_WeakRK_Samples*.m`, `Cosserat_Milstein_Samples.m`).
- Error bounds (standard deviation) of the reconstructed position vectors.
- Euler–Bernoulli beam reference solutions for comparison (`EB*.m`, `Beam_noisefree.m`).

---

## Requirements

- **MATLAB R2020a or newer** (developed and tested with R2023b).
- **Optimization Toolbox**, for `fminunc` in the fully nonlinear solver (`fully_nonlinear_least_square_solve_darboux.m`).
- **Curve Fitting Toolbox**, for `csaps` in the pipeline example (`newclaremont.m`).
- **Git LFS**, to download the example laboratory data in `nervesenswithvideo/` (the video file is about 600 MB).

No compilation or installation step is needed. All functions are plain `.m` files in the repository root.

---

## Getting the code

From Zenodo: download and unzip the archive from the DOI in [Citation](#citation).

From GitHub (with the example data):

```bash
git lfs install
git clone https://github.com/yaobinyang/Shape-sensing-matlab-code.git
cd Shape-sensing-matlab-code
git lfs pull
```

---

## Quick start

Open MATLAB, set the **current folder** to the repository root, and run one of the examples below.
The scripts use relative paths, so they must be run from the root folder.

### 1. Synthetic example (no data needed, about 10 minutes on a laptop)

```matlab
errortestonexamples
```

The script generates a 100 m rod with a prescribed curvature/twist field.
It computes the strains that 6 helical and 3 straight fiber cables would measure,
and adds 20 µε of white measurement noise. It then reconstructs the shape and its error envelope.
Edit the `%% settings` block at the top to change the rod length, cable layout, or noise level.

### 2. Laboratory example with three fiber cables and video (`nervesenswithvideo/` data)

```matlab
nervesesens
```

This script reads the OFDR strain files (`*_gages.tsv`) for three cables on a 4 m rod.
It reconstructs the shape for each frame and plots it next to the synchronized video (`00000.MTS`).
To play the `.MTS` video, MATLAB's `VideoReader` needs a codec available on your operating system.

### 3. Buried pipeline crossing the Hayward Fault (GRL paper)

```matlab
newclaremont
```

This script reproduces the pipeline shape-sensing results of Jasiak et al. (GRL).
It reads the monthly DSTS (BOTDR) survey data included in this repository in
`Claremontdata/` (the folder is set by `data_dir` at the top of the script):

| File | Contents |
|---|---|
| `Pipe_Strain_N_pipe_temp_comp.csv` | Temperature-compensated axial strain (µε) of the north cable. Rows are positions along the pipe at 0.1 m spacing, columns are survey dates (first row is the date header) |
| `Pipe_Strain_S_pipe_temp_comp.csv` | Same, for the south cable |
| `Pipe_Strain_Z_pipe_temp_comp.csv` | Same, for the top (Z) cable |
| `pipe_coords_xyz_36pipe.csv` | Surveyed x, y, z coordinates of the pipe axis at the same positions |

Figures and videos are written to `outputmedia/`. They show the fault-parallel and
fault-perpendicular pipe displacement accumulated over time, plus Monte Carlo error clouds.
Key parameters near the top of the script:
- `measure_error_level`: strain noise
- `n_samples`: number of Monte Carlo samples (default 100). Set it to `1` for a quick check that everything runs
- `R_cables`, `theta_cables`: cable radius and angular position on the pipe cross-section
- `strike`: fault strike
- `fault_index`: fault location, set by its position `s` along the pipe

---

## Using the solver on your own data

The core call (the arbitrary-cable version) is:

```matlab
[r_all, D_ik_all, D0_ik_all, u0_k_all, v0_k_all, u_k_all, v_k_all, ...
 Cu_k_all, Cv_k_all, MSE_all] = Cosserat_analytical_SDE_arbitrary( ...
    R_cables, omega_cables, theta_cables, n_cables, ...
    s_all, rod_axis_rs, isassigneddir, assigned_dir, ...
    cables_strain_all, measure_error_level, plot_figure_id, n_substep);
```

| Input | Meaning |
|---|---|
| `s_all` (1×N) | Arc length of the measurement points along the rod [m] |
| `rod_axis_rs` (3×N) | Initial (undeformed) rod axis coordinates [m] |
| `isassigneddir`, `assigned_dir` | For a straight initial rod, set `true` and give a reference director, e.g. `[1,0,0]`. For a curved rod, use `false` (Frenet frame) |
| `R_cables`, `theta_cables`, `omega_cables` (1×n) | Distance of each cable from the rod axis [m], initial phase θ [rad], number of helical turns per metre ω [1/m] (0 for a straight cable). The cable sits at `x1 = R cos(2πωs + θ)`, `x2 = R sin(2πωs + θ)` in the director frame |
| `cables_strain_all` (n×N) | Measured axial strain of each cable [-] (not µε) |
| `measure_error_level` | Standard deviation of the strain noise [-] |
| `plot_figure_id` | Figure number for diagnostic plots (0 for none) |
| `n_substep` | Integration sub-steps between measurement points |

| Output | Meaning |
|---|---|
| `r_all` (3×N) | Reconstructed (deformed) rod axis |
| `D_ik_all` (3×3×N) | Deformed director frame |
| `u_k_all`, `v_k_all` | Reconstructed Darboux (bending/twist) and stretch/shear strains |
| `MSE_all` | Mean squared error of the position vector, i.e. the error bound |

For Monte Carlo verification, call `Cosserat_WeakRK_Samples_arbitrary(..., n_samples)` with the same inputs plus a sample count.

---

## Repository map

| Group | Files |
|---|---|
| Example / driver scripts | `errortestonexamples.m`, `nervesesens.m`, `newclaremont.m`, `ropecalculation*.m`, `revisitaypile.m`, `pipe_installation_video.m` |
| Stochastic Cosserat solvers | `Cosserat_analytical_SDE*.m`, `Cosserat_WeakRK*.m`, `Cosserat_Milstein*.m`, `Cosserat_noisefree_approx*.m`, `Cosserat_analytical*.m`, `Cosserat_simulation*.m`, `Fully_nonlin_*.m` |
| Strain inversion | `nonlinear_least_square_solve_darboux*.m`, `fully_nonlinear_least_square_solve_darboux.m`, `nonlin_rod_assymbling_matrixs*.m`, `nonlinear_get_error_matrix*.m`, `partial_cablestrain_partial_darboux.m` |
| Kinematics and geometry helpers | `get_*.m`, `generate_MSF_kinematics.m`, `generate_MSF_strains.m`, `direct_compute_cable_strain_E_tau_tau.m`, `on_tau_strain.m`, `rotate_*.m`, `Tensorhelper*.m`, `rand2pmat.m`, `rand3p.m`, `check_null_space_of_cable.m` |
| Beam reference solutions | `Beam_noisefree.m`, `EBbeam_noisefree_approx.m`, `EB_analytical_Montecarlo.m` |
| Data readers and plotting | `read*.m`, `interpstrain*.m`, `plot*.m`, `movienevesens.m`, `processvideonervesens.m` |
| Exploratory / project-specific scripts | `checklateral*.m`, `claremontchecklateral_*.m`, `pipe_revisit_rawdata.m`, `straightened_pipe.m`, `test.m`. These read project data that is not part of this repository |

---

## Citation

Please cite the archived version of this code:

> Yang, Y. (2026). *Cosserat Rod Shape Sensing for Distributed Fiber Optic Sensors: MATLAB Code with Stochastic Error Propagation* [Collection]. Zenodo. https://doi.org/10.5281/zenodo.20028773

(This DOI always resolves to the latest version; each release also has its own version DOI on the Zenodo page.)

and the method paper:

> Yang, Y., Luo, L., Jasiak, M., Wang, C.-C., Chiu, S.-H., & Soga, K. (2025). Cosserat rod-based modeling and stochastic analysis for distributed fiber optics shape-sensing. *Mechanical Systems and Signal Processing*, 241, 113457. https://doi.org/10.1016/j.ymssp.2025.113457

---

## Contact

Yaobin Yang, Department of Civil and Environmental Engineering, University of California, Berkeley. yangyaobin@berkeley.edu

Questions and bug reports: please open a GitHub issue.
