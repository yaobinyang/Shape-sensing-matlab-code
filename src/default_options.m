function opts = default_options()
% Default settings for shape_sensing. Change the fields you need and pass the struct on.
%
% BRANCH "claremont": the default here is strains = "v3". Bending and twist (u) and shear
% (v1, v2) stay at their initial values, and only the elongation v3 is solved for.
% The branch "main" uses strains = "auto".
%
%   strains             Darboux strains to solve for. "auto" solves for as many as the
%                       cables can resolve, twist included (see choose_strains). Or list
%                       them, e.g. ["u1","u2","v3"]. Strains that are not listed stay at
%                       their initial values.
%   method              "moments"     mean shape and error bound from ODEs (Algorithm 1)
%                       "piecewise"   exact solution for constant strain per gauge (Eq. 28)
%                       "weak_rk"     random samples, weak order 2.0 scheme (Appendix C)
%                       "milstein"    random samples, Milstein scheme (Eq. 43)
%                       "monte_carlo" random strain readings, solved one by one (Algorithm 3)
%   noise_std           standard deviation of the strain readings [-]
%   unresolved_error    assumed error of the strains that are not solved for, for example twist
%                       and shear with straight cables only: 0.01 means 1 % (see noise_matrix).
%                       It widens the error bound and leaves the mean shape nearly unchanged.
%   n_samples           number of random samples (sampling methods only)
%   n_substeps          integration steps between two gauges (weak_rk and milstein only)
%   nonlinear           true: solve the full strain equation (A.3) instead of Eq. (23), for
%                       strains above about 0.1 %. Eq. (A.3) uses the Green-Lagrange strain,
%                       so convert fiber readings e (change of length per length) first:
%                       strain = e + e.^2/2. Leave them as they are for nonlinear = false.
%   reference_director  direction of d1 at the first point, where cable angle 0 points;
%                       [] picks a horizontal direction (see result.D0)
opts.strains = "v3";                                               % branch claremont: u is fixed
opts.method = "moments";
opts.noise_std = 0;
opts.unresolved_error = 0;
opts.n_samples = 100;
opts.n_substeps = 10;
opts.nonlinear = false;
opts.reference_director = [];
end
