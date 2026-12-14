function [r, D] = integrate_beam(s, start, u, v)
% Euler-Bernoulli approximation of integrate_rod, for comparison (corrected Eq. B.4).
% Shear is ignored and rotations are linearized in each segment.
N = numel(s);
r = zeros(3, N); D = zeros(3, 3, N);
r(:,1) = start(:,1); D(:,:,1) = start(:,2:4);
for i = 2:N
    h = s(i) - s(i-1);
    K = [0, -u(3,i), u(2,i); u(3,i), 0, -u(1,i); -u(2,i), u(1,i), 0];
    r(:,i) = r(:,i-1) + D(:,:,i-1)*((h*eye(3) + h^2/2*K)*[0;0;v(3,i)]);
    D(:,:,i) = D(:,:,i-1)*(eye(3) + h*K);
end
end
