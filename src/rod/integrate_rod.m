function [r, D] = integrate_rod(s, start, u, v)
% Shape of a rod whose strains are constant between gauges (Eqs. 26 and 28).
% The strains at gauge i hold on the segment that ends there (Eq. 27). start = [r d1 d2 d3].
% Columns of D are the directors, so D here is the transpose of D in the paper.
N = numel(s);
r = zeros(3, N); D = zeros(3, 3, N);
r(:,1) = start(:,1); D(:,:,1) = start(:,2:4);
for i = 2:N
    h = s(i) - s(i-1);
    [rotation, translation] = segment(u(:,i), h);
    r(:,i) = r(:,i-1) + D(:,:,i-1)*(translation*v(:,i));
    D(:,:,i) = D(:,:,i-1)*rotation;
end
end

function [rotation, translation] = segment(u, h)
K = [0, -u(3), u(2); u(3), 0, -u(1); -u(2), u(1), 0];
x = norm(u)*h;
if x < 1e-3                                                        % series, avoids 0/0
    a = h*(1 - x^2/6); b = h^2*(1/2 - x^2/24); c = h^3*(1/6 - x^2/120);
else
    a = h*sin(x)/x; b = 2*(h*sin(x/2)/x)^2; c = h^3*(x - sin(x))/x^3;
end
rotation = eye(3) + a*K + b*(K*K);
translation = h*eye(3) + b*K + c*(K*K);
end
