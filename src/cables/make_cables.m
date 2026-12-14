function cables = make_cables(R, omega, theta)
% Describe the fiber cables attached to the rod. Scalars are used for every cable.
%   R      distance from the rod axis [m]
%   omega  helical turns per metre [1/m], 0 for a straight cable
%   theta  angle at s = 0 [rad], measured from director d1 towards d2
%
% Combine layouts with brackets: [make_cables(0.01, 1, 2*pi*(0:5)/6), make_cables(0.005, 0, 0)]
n = max([numel(R), numel(omega), numel(theta)]);
fill = @(x) num2cell(reshape(x(:) .* ones(n, 1), 1, n));
cables = struct('R', fill(R), 'omega', fill(omega), 'theta', fill(theta));
end
