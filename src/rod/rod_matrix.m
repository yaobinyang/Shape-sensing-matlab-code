function A = rod_matrix(u, v)
% Generator of the rod equations (Eq. 24). With Y = [r d1 d2 d3], dY/ds = Y*A.'.
% The same matrix built from a column of the noise gain gives the noise terms (Eq. 32).
A = [0,  v(1),  v(2),  v(3)
     0,  0,     u(3), -u(2)
     0, -u(3),  0,     u(1)
     0,  u(2), -u(1),  0];
end
