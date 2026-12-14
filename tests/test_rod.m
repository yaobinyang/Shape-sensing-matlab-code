function tests = test_rod
% Initial frame and strains, and the integration of the rod equations.
tests = functiontests(localfunctions);
end

function setup(~), rng(2); end

function test_constant_strain_against_ode(t)
% One segment of integrate_rod against Eqs. (24a) and (24c) written with vectors.
for k = 1:20
    u = randn(3,1); v = [0;0;1] + 0.1*randn(3,1); [Q, ~] = qr(randn(3)); Q(:,3) = cross(Q(:,1), Q(:,2));
    start = [randn(3,1), Q];
    f = @(~, y) vector_equations(reshape(y, 3, 4), u, v);
    [~, y] = ode45(f, [0 0.5 1], start(:), odeset('RelTol', 1e-12, 'AbsTol', 1e-13));
    [r, D] = integrate_rod([0 1], start, [u u], [v v]);
    verifyEqual(t, [r(:,2), D(:,:,2)], reshape(y(3,:), 3, 4), 'AbsTol', 1e-9);
end
end

function dy = vector_equations(Y, u, v)
d = Y(:,2:4); U = d*u;                                             % strain vector in global axes
dy = [d*v, cross(U, d(:,1)), cross(U, d(:,2)), cross(U, d(:,3))]; dy = dy(:);
end

function test_small_strain_has_no_round_off_jump(t)
start = [zeros(3,1), eye(3)]; s = 0:0.1:1; v = repmat([0;0;1], 1, 11);
[a, ~] = integrate_rod(s, start, 0.00999*[1;0;0]*ones(1,11), v);    % series branch
[b, ~] = integrate_rod(s, start, 0.01001*[1;0;0]*ones(1,11), v);    % closed form
verifyEqual(t, b(2,end)/a(2,end), 1001/999, 'RelTol', 1e-6);
end

function test_initial_strains_of_a_circle(t)
radius = 5; s = linspace(0, 6, 601);
axis_ = [radius*(1 - cos(s/radius)); 0*s; radius*sin(s/radius)];
D = initial_frame(s, axis_, [1,0,0]); u0 = initial_strains(s, D);
verifyEqual(t, u0, repmat([0; 1/radius; 0], 1, 601), 'AbsTol', 1e-4);
for i = [1 300 601], verifyEqual(t, D(:,:,i).'*D(:,:,i), eye(3), 'AbsTol', 1e-12); end
end

function test_zero_strain_returns_the_initial_curve(t)
s = linspace(0, 10, 1001); q = s/5;
axis_ = [5*(1 - cos(q)).*cos(0.3*q); 2*sin(q); 5*sin(q)];
L = [0, cumsum(vecnorm(diff(axis_, 1, 2)))];
cables = make_cables(0.02, 0, 2*pi*(0:2)/3);
out = shape_sensing(L, axis_, cables, zeros(3, 1001), struct('strains', "auto"));
verifyLessThan(t, max(vecnorm(out.r - axis_)), 1e-4);
end

function test_derivative(t)
s = [0 0.1 0.25 0.3 0.6]; y = [s.^2 - 3*s; 1 + 2*s];               % exact for parabolas
verifyEqual(t, derivative(y, s), [2*s - 3; 2*ones(1,5)], 'AbsTol', 1e-12);
end

function test_beam_approaches_rod(t)
% The beam approximation must converge to the rod solution when the gauges get closer.
gap = zeros(1,2); start = [zeros(3,1), eye(3)];
for k = 1:2
    s = linspace(0, 10, 100*2^k + 1); one = ones(size(s));
    u = [0.02; 0.01; 0.005]*one; v = [0;0;1]*one;
    gap(k) = norm(last(@integrate_rod, s, start, u, v) - last(@integrate_beam, s, start, u, v));
end
verifyEqual(t, gap(1)/gap(2), 2, 'RelTol', 0.05);
end

function r = last(f, s, start, u, v), r = f(s, start, u, v); r = r(:,end); end

function test_align_at_point(t)
start = [zeros(3,1), eye(3)]; s = 0:10; one = ones(1,11);
[r, D] = integrate_rod(s, start, [0.1;0;0.05]*one, [0;0;1]*one);
[q, P] = align_at_point(r, D, zeros(3,11), repmat(eye(3), 1, 1, 11), 4);
verifyEqual(t, q(:,4), zeros(3,1), 'AbsTol', 1e-13); verifyEqual(t, P(:,:,4), eye(3), 'AbsTol', 1e-13);
verifyEqual(t, norm(q(:,9) - q(:,2)), norm(r(:,9) - r(:,2)), 'AbsTol', 1e-12);
end
