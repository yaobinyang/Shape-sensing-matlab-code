function result = shape_sensing(s, initial_axis, cables, strain, opts)
% Reconstruct the deformed shape of a rod from strains measured along attached cables.
%
%   result = shape_sensing(s, initial_axis, cables, strain)
%   result = shape_sensing(s, initial_axis, cables, strain, opts)
%
% Inputs (N gauges, n cables)
%   s             1xN  arc length of the gauges along the rod axis [m], increasing
%   initial_axis  3xN  rod axis before deformation [m]
%   cables        1xn  struct array from make_cables
%   strain        nxN  strain change of each cable [-], not in microstrain. For strains above
%                      about 0.1 % see the option nonlinear.
%   opts               struct from default_options
%
% Fields of result
%   r, D          3xN, 3x3xN    deformed axis and directors (columns of D are d1, d2, d3)
%   u, v          3xN           bending/twist strains and shear/elongation strains
%   r0, D0, u0    initial axis, directors and bending/twist strains (v0 = [0;0;1])
%   strains       names of the strains that were solved for
%   noise_gain    6xnxN         change of [u; v] per unit strain error in each cable
%   rms_error     1xN           root-mean-square position error [m]
%   samples       struct with r (3xNxM) and D (3x3xNxM), sampling methods only
%
% Equation numbers refer to Yang et al. (2025), doi:10.1016/j.ymssp.2025.113457.
if nargin < 5, opts = struct(); end
opts = complete_options(opts);
s = s(:).';
check_inputs(s, initial_axis, cables, strain);

D0 = initial_frame(s, initial_axis, opts.reference_director);
u0 = initial_strains(s, D0);
strains = choose_strains(cables, s, u0, opts.strains);
[u, v, gain] = solve_rod_strains(cables, s, strain, u0, strains, opts.nonlinear);
C = noise_matrix(s, gain, strains, opts.noise_std, opts.unresolved_error);

result = struct('s', s, 'r', [], 'D', [], 'u', u, 'v', v, ...
    'r0', initial_axis, 'D0', D0, 'u0', u0, 'strains', strains, 'noise_gain', gain, ...
    'rms_error', [], 'samples', []);
start = [initial_axis(:,1), D0(:,:,1)];
switch opts.method
    case "piecewise"
        [result.r, result.D] = integrate_rod(s, start, u, v);
    case "moments"
        [result.r, result.D, result.rms_error] = solve_moments(s, start, u, v, C);
    case {"weak_rk", "milstein"}
        result = summarize(result, sample_sde(s, start, u, v, C, opts));
    case "monte_carlo"
        result = summarize(result, sample_readings(cables, s, strain, u0, strains, start, gain, opts));
    otherwise
        error('shape_sensing:method', 'Unknown method "%s".', opts.method);
end
end

function opts = complete_options(opts)
defaults = default_options();
unknown = setdiff(fieldnames(opts), fieldnames(defaults));
assert(isempty(unknown), 'shape_sensing:options', 'Unknown option: %s', strjoin(unknown, ', '));
for name = fieldnames(defaults).'
    if ~isfield(opts, name{1}), opts.(name{1}) = defaults.(name{1}); end
end
opts.method = string(opts.method);
opts.strains = string(opts.strains);
end

function check_inputs(s, initial_axis, cables, strain)
N = numel(s);
assert(isvector(cables), 'shape_sensing:input', 'cables must be 1 x n. Join sets with a comma: [A, B].');
assert(N > 1 && all(diff(s) > 0), 'shape_sensing:input', 's must increase.');
assert(isequal(size(initial_axis), [3, N]), 'shape_sensing:input', 'initial_axis must be 3 x %d.', N);
assert(isequal(size(strain), [numel(cables), N]), 'shape_sensing:input', ...
    'strain must be %d x %d, one row per cable.', numel(cables), N);
assert(all(isfinite(strain(:))), 'shape_sensing:input', 'strain contains NaN or Inf.');
axis_length = sum(vecnorm(diff(initial_axis, 1, 2)));
if abs(axis_length - (s(end) - s(1))) > 0.01*axis_length
    warning('shape_sensing:length', ['initial_axis is %.4g m long, but s covers %.4g m. ' ...
        's must be the arc length along the axis.'], axis_length, s(end) - s(1));
end
end

function result = summarize(result, samples)
result.samples = samples;
result.r = mean(samples.r, 3);
result.D = mean(samples.D, 4);
result.rms_error = sqrt(sum(var(samples.r, 0, 3), 1));
end
