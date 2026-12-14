function g = cable_geometry(cables, s)
% Position and direction of every cable at arc length s, in the director frame.
% Each field is a column with one entry per cable.
%   x1, x2       position in the cross-section (Eq. 14)
%   alpha, beta  in-plane and axial part of the unit tangent (Eqs. 15 and 16)
R = [cables.R].'; omega = [cables.omega].'; theta = [cables.theta].';
phase = 2*pi*omega*s + theta;
g.R = R;
g.cos = cos(phase); g.sin = sin(phase);
g.x1 = R.*g.cos; g.x2 = R.*g.sin;
g.beta = 1./sqrt(1 + (2*pi*R.*omega).^2);
g.alpha = 2*pi*R.*omega.*g.beta;
end
