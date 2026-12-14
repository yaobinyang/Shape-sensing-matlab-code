function tests = test_claremont
% Branch "claremont": bending and twist are fixed and only the elongation is solved for.
tests = functiontests(localfunctions);
end

function setup(t)
rng(4); s = 0:0.5:60; q = s/40; t.TestData.s = s;                  % a curved pipe
t.TestData.axis0 = [40*sin(q); 40*(1 - cos(q)); -2*q];
t.TestData.cables = make_cables(0.45, 0, -[pi/4, 3*pi/4, pi/2]);
t.TestData.strain = 1e-4*randn(3, numel(s));
end

function test_u_is_fixed_by_default(t)
d = t.TestData; opts = default_options(); opts.noise_std = 40e-6;
out = shape_sensing(d.s, d.axis0, d.cables, d.strain, opts);
verifyEqual(t, out.strains, "v3");
verifyEqual(t, out.u, out.u0);
verifyEqual(t, out.v(1:2,:), zeros(2, numel(d.s)));
verifyEqual(t, out.noise_gain(1:5,:,:), zeros(5, 3, numel(d.s)));
verifyEqual(t, out.v(3,:) - 1, mean(d.strain), 'AbsTol', 1e-5);    % close to the mean cable strain
end

function test_noise_of_the_paper(t)
% Cables at -45, -135 (sides) and -90 degrees (top): in a fit with bending, v3 = a(e1 + e2) - b e3 with
% a = 1/(2 - sqrt(2)) and b = sqrt(2) a.
d = t.TestData; zero = zeros(3, 2);
[~, ~, gain] = solve_rod_strains(d.cables, [0 1], zero, zero, ["u1","u2","v3"], false);
a = 1/(2 - sqrt(2));
verifyEqual(t, gain(6,:,1), [a, a, -sqrt(2)*a], 'AbsTol', 1e-10);
end

function test_elongation_band_against_samples(t)
d = t.TestData; M = 4000; fixed = 41;
opts = default_options(); opts.noise_std = 40e-6; opts.method = "weak_rk"; opts.n_samples = M; opts.n_substeps = 2;
out = shape_sensing(d.s, d.axis0, d.cables, d.strain, opts);
direction = [cos(2.27); sin(2.27); 0].*ones(1, numel(d.s));
moved = out.samples.r - out.samples.r(:,fixed,:);
spread = std(squeeze(sum(direction.*moved, 1)), 0, 2).';
band = elongation_band(d.s, out.D, out.noise_gain, opts.noise_std, direction, fixed);
verifyEqual(t, band(fixed), 0);
verifyEqual(t, spread([1 21 81 end]), band([1 21 81 end]), 'RelTol', 0.06);
end
