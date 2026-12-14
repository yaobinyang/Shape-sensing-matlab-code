function samples = sample_sde(s, start, u, v, C, opts)
% Random shapes from the stochastic rod equations (Algorithm 2).
% opts.method selects the step: "weak_rk" (Appendix C) or "milstein" (Eq. 43). The strains
% vary smoothly between gauges (spline) and the noise matrix C from noise_matrix is constant
% on each segment, as in solve_moments.
%
% All samples advance together. Z stacks the rows of Y = [r d1 d2 d3] for every sample:
% x-rows first, then y-rows, then z-rows.
n = size(C, 2); N = numel(s); M = opts.n_samples; K = opts.n_substeps;
curve = spline(s, [u; v]);
Z = kron(start, ones(M, 1));
samples.r = zeros(3, N, M); samples.D = zeros(3, 3, N, M);
B = zeros(4, 4, n);
for i = 1:N
    if i > 1
        for j = 1:n, B(:,:,j) = rod_matrix(C(1:3,j,i), C(4:6,j,i)); end
        dt = (s(i) - s(i-1))/K;
        c = ppval(curve, s(i-1) + (0:K)*dt);
        for k = 1:K
            A0 = rod_matrix(c(1:3,k), c(4:6,k));
            if opts.method == "milstein"
                Z = milstein_step(Z, A0, B, sqrt(dt)*randn(M, n), dt);
            else
                A1 = rod_matrix(c(1:3,k+1), c(4:6,k+1));
                [dW, V] = weak_increments(M, n, dt);
                Z = weak_rk_step(Z, A0, A1, B, B, dW, V, dt);
            end
        end
    end
    samples.r(:,i,:) = reshape(Z(:,1), M, 3).';
    samples.D(:,:,i,:) = permute(reshape(Z(:,2:4), M, 3, 3), [2, 3, 1]);
end
end
