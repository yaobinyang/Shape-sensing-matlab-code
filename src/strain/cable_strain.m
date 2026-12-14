function E = cable_strain(cables, s, u0, u, v)
% Strain of every cable at arc length s for the rod strains u, v (corrected Eq. A.3).
% The initial state is u = u0, v = [0;0;1], where the strain is zero.
% The cable direction is that of the helix on a straight rod (Eq. 15).
g = cable_geometry(cables, s);
J = 1 + u0(1)*g.x2 - u0(2)*g.x1;                                   % Eq. 10
F1 = (v(1) - u(3)*g.x2)./J;                                        % Eq. 11
F2 = (v(2) + u(3)*g.x1)./J;
F3 = (v(3) + u(1)*g.x2 - u(2)*g.x1)./J;
twist0 = g.R*u0(3).*g.beta./J;
E = (g.alpha - twist0).^2/2 ...
    + g.beta.*(g.alpha - twist0).*(F2.*g.cos - F1.*g.sin) ...
    + g.beta.^2.*(F1.^2 + F2.^2 + F3.^2)/2 - 1/2;
end
