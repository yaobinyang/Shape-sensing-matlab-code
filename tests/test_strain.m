function tests = test_strain
% Cable strain, its derivatives, and the recovery of the rod strains.
tests = functiontests(localfunctions);
end

function setup(~), rng(1); end

function test_straight_rod_against_geometry(t)
% Exact strain of a cable: change of its length element from the undeformed helix.
for k = 1:200
    c = random_cable(); s = rand; u = randn(3,1); v = [0;0;1] + 0.1*randn(3,1);
    phase = 2*pi*c.omega*s + c.theta; x = c.R*[cos(phase); sin(phase); 0];
    dx = 2*pi*c.omega*[-x(2); x(1); 0];
    before = dx + [0;0;1]; after = dx + v + cross(u, x);
    exact = (after.'*after/(before.'*before) - 1)/2;
    verifyEqual(t, cable_strain(c, s, [0;0;0], u, v), exact, 'AbsTol', 1e-14);
end
end

function test_curved_rod_against_full_tensor(t)
% tau.E.tau with E = (F'F - I)/2 and F built from the base vectors, no formula of the paper.
for k = 1:200
    c = random_cable(); s = rand; u0 = randn(3,1); u = randn(3,1); v = [0;0;1] + 0.1*randn(3,1);
    g = cable_geometry(c, s); x = [g.x1; g.x2; 0];
    tau = [-g.alpha*g.sin; g.alpha*g.cos; g.beta];
    before = [[1;0;0], [0;1;0], [0;0;1] + cross(u0, x)];
    after = [[1;0;0], [0;1;0], v + cross(u, x)];
    F = after/before;
    verifyEqual(t, cable_strain(c, s, u0, u, v), tau.'*(F.'*F - eye(3))*tau/2, 'AbsTol', 1e-13);
    verifyEqual(t, cable_strain(c, s, u0, u0, [0;0;1]), 0, 'AbsTol', 1e-14);
end
end

function test_gradient_against_differences(t)
for k = 1:100
    c = random_cable(); s = rand; u0 = randn(3,1); w = [randn(3,1); [0;0;1] + 0.1*randn(3,1)];
    f = @(w) cable_strain(c, s, u0, w(1:3), w(4:6)); numeric = zeros(1,6); h = 1e-5;
    for i = 1:6, e = zeros(6,1); e(i) = h; numeric(i) = (f(w+e) - f(w-e))/(2*h); end
    verifyEqual(t, cable_strain_gradient(c, s, u0, w(1:3), w(4:6)), numeric, 'AbsTol', 1e-9);
end
end

function test_all_six_strains(t)
cables = [make_cables(0.01, 1, 2*pi*(0:5)/6), make_cables(0.005, 0, 2*pi*(0:2)/3)];
check_recovery(t, cables, "auto", ["u1","u2","u3","v1","v2","v3"]);
end

function test_twist_with_four_cables(t)
% The mooring line of Section 4.3: one straight and three helical cables resolve twist.
R = 8.84e-3;
cables = [make_cables(R*(1 + 2/sqrt(3)), 0.073, 0), make_cables(R/sqrt(3), 7.5157, pi/3 + 2*pi*(0:2)/3)];
check_recovery(t, cables, "auto", ["u1","u2","u3","v3"]);
end

function test_straight_cables_cannot_see_twist(t)
cables = make_cables(0.0035, 0, 2*pi*(0:2)/3);
check_recovery(t, cables, "auto", ["u1","u2","v3"]);
verifyError(t, @() choose_strains(cables, 0, [0;0;0], ["u1","u2","u3"]), 'choose_strains:unresolved');
end

function test_layouts_that_resolve_little(t)
choose = @(cables, set) choose_strains(cables, 0:0.1:10, zeros(3, 101), set);
three = make_cables(0.01, 0, 2*pi*(0:2)/3);
for set = {"u3", "v1", ["u3","v1","v2"]}                            % no sensitivity at all
    verifyError(t, @() choose(three, set{1}), 'choose_strains:unresolved');
end
opposite = make_cables(0.02, 0, [0, 3.1416]);                      % bending in one plane only
verifyEqual(t, verifyWarning(t, @() choose(opposite, "auto"), 'choose_strains:bending'), "v3");
verifyEqual(t, choose(opposite, ["u2","v3"]), ["u2","v3"]);
verifyEqual(t, verifyWarning(t, @() choose(make_cables(0, 0, [0 0]), "auto"), 'choose_strains:bending'), "v3");
weak = [make_cables(0.01, 0, [0 pi/2]), make_cables(0.01, 1.37, [0.2, 0.2+pi])];
verifyEqual(t, choose(weak, "auto"), ["u1","u2","v3"]);            % twist is lost near s = 3.9 m
end

function test_wrong_input_is_reported(t)
s = 0:0.1:10; axis_ = [0*s; 0*s; s]; three = make_cables(0.01, 0, 2*pi*(0:2)/3); e = zeros(3, 101);
verifyError(t, @() shape_sensing(s, axis_, [three; three], [e; e]), 'shape_sensing:input');
verifyError(t, @() shape_sensing(s, axis_, three, e.'), 'shape_sensing:input');
verifyError(t, @() shape_sensing(s, axis_, three, e, struct('noise', 1)), 'shape_sensing:options');
verifyWarning(t, @() shape_sensing(s, 2*axis_, three, e), 'shape_sensing:length');
end

function test_fixed_strains_stay_at_initial_values(t)
cables = make_cables(0.45, 0, -[1 3 2]*pi/4); u0 = [0.01; -0.02; 0];
[u, v, gain] = solve_rod_strains(cables, 0, [1; 2; 3]*1e-4, u0, "v3", false);
verifyEqual(t, u, u0); verifyEqual(t, v(1:2), [0;0]); verifyGreaterThan(t, v(3), 1);
verifyEqual(t, gain(1:5,:), zeros(5,3));
end

function check_recovery(t, cables, requested, expected)
% Make exact strains for a known state and solve for it, linear (small) and nonlinear (large).
s = [0, 0.37, 0.81]; index = strain_index(expected);
full_change = [0.1 0.2 0.3; 0.2 -0.1 0.05; 0.3 0.1 -0.2; 1e-3*[1 2 -1; 3 -1 1; 5 2 -4]];
strains = choose_strains(cables, s, zeros(3), requested);
verifyEqual(t, strains, expected);
for nonlinear = [false, true]
    size_ = 1e-6; if nonlinear, size_ = 1; end
    change = zeros(6, 3); change(index,:) = size_*full_change(index,:);
    w = change + [0;0;0;0;0;1]; e = zeros(numel(cables), 3);
    for i = 1:3, e(:,i) = cable_strain(cables, s(i), [0;0;0], w(1:3,i), w(4:6,i)); end
    [u, v] = solve_rod_strains(cables, s, e, zeros(3), strains, nonlinear);
    tolerance = 1e-11; if nonlinear, tolerance = 1e-10; end
    verifyEqual(t, [u; v], w, 'AbsTol', tolerance);
end
end

function c = random_cable()
c = make_cables(0.01 + 0.1*rand, 2*rand - 0.5, 2*pi*rand);
end
