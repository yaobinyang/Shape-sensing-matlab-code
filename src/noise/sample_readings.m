function samples = sample_readings(cables, s, strain, u0, strains, start, gain, opts)
% Random shapes from noisy strain readings (Algorithm 3). Every sample gets independent
% errors at each gauge, is solved for the rod strains and integrated with integrate_rod.
% Strains that are not solved for get the assumed error opts.unresolved_error (noise_matrix).
N = numel(s); n = numel(cables); M = opts.n_samples;
samples.r = zeros(3, N, M); samples.D = zeros(3, 3, N, M);
missing = setdiff(1:6, strain_index(strains));
assumed = opts.unresolved_error./sqrt(segment_length(s));
if ~opts.nonlinear, w0 = [u0; repmat([0;0;1], 1, N)]; end
for m = 1:M
    reading = strain + opts.noise_std*randn(n, N);
    if opts.nonlinear
        [u, v] = solve_rod_strains(cables, s, reading, u0, strains, true);
        w = [u; v];
    else                                                           % linear: reuse the gain matrices
        w = w0 + reshape(pagemtimes(gain, reshape(reading, n, 1, N)), 6, N);
    end
    w(missing,:) = w(missing,:) + assumed.*randn(numel(missing), N);
    [samples.r(:,:,m), samples.D(:,:,:,m)] = integrate_rod(s, start, w(1:3,:), w(4:6,:));
end
end
