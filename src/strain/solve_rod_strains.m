function [u, v, gain] = solve_rod_strains(cables, s, strain, u0, strains, nonlinear)
% Least-squares rod strains from the cable strains at every gauge (Eq. 23).
% Strains that are not in the list stay at their initial values, u0 and [0;0;1].
% gain(:,:,i) is the matrix that turns strain errors into errors of [u; v] (Eq. 33).
N = numel(s); n = numel(cables);
index = strain_index(strains);
w = [u0; repmat([0;0;1], 1, N)];                                   % w = [u; v]
gain = zeros(6, n, N);
for i = 1:N
    [step, gain(:,:,i)] = least_squares_step(cables, s(i), strain(:,i), u0(:,i), w(:,i), index);
    w(:,i) = w(:,i) + step;
    if nonlinear
        w(:,i) = gauss_newton(cables, s(i), strain(:,i), u0(:,i), w(:,i), index);
        [~, gain(:,:,i)] = least_squares_step(cables, s(i), strain(:,i), u0(:,i), w(:,i), index);
    end
end
u = w(1:3,:); v = w(4:6,:);
end

function [step, gain] = least_squares_step(cables, s, strain, u0, w, index)
H = cable_strain_gradient(cables, s, u0, w(1:3), w(4:6));
H = H(:,index);
scale = 1./vecnorm(H);                                             % for conditioning only
gain = zeros(6, numel(cables));
gain(index,:) = scale.'.*pinv(H.*scale);
step = gain*(strain - cable_strain(cables, s, u0, w(1:3), w(4:6)));
end

function w = gauss_newton(cables, s, strain, u0, w, index)
for iteration = 1:50
    [step, gain] = least_squares_step(cables, s, strain, u0, w, index);
    w = w + step;
    if norm(step) <= 1e-13 + 20*eps*norm(gain), return, end         % round-off limit
end
warning('solve_rod_strains:convergence', 'No convergence at s = %g.', s);
end
