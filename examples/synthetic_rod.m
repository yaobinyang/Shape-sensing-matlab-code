% Synthetic 100 m rod with six helical and three straight cables (MFS3S6H, Section 3.3).
%
% The script prescribes bending, twist, shear and elongation, computes the strains the nine
% cables would measure, reconstructs the shape, and compares all ways to get the error bound.
% Takes about half a minute.
run(fullfile(fileparts(mfilename('fullpath')), '..', 'setup_paths.m'));

%% Settings
s = 0:1:100;                                                       % gauge positions [m]
noise_std = 20e-6;                                                 % strain noise [-]
n_samples = 500;
cables = [make_cables(0.010, 1, 2*pi*(0:5)/6), make_cables(0.005, 0, 2*pi*(0:2)/3)];

%% True shape and cable strains
wave = sin(2*pi*s/s(end));
u_true = [0.1; 0.05; 0.01] + [-0.1; 0.01; 0.05]/pi*wave;
v_true = [0.001; 0.002; 1.01] + [0.005; 0; -0.01]/pi*wave;
straight = [0*s; 0*s; s];
start = [zeros(3,1), eye(3)];
fine = linspace(0, s(end), 100*(numel(s)-1) + 1);                  % 100 steps per gauge
r_true = integrate_rod(fine, start, interp1(s, u_true.', fine, 'spline').', interp1(s, v_true.', fine, 'spline').');
r_true = r_true(:,1:100:end);
strain = zeros(numel(cables), numel(s));
for i = 1:numel(s)
    strain(:,i) = cable_strain(cables, s(i), [0;0;0], u_true(:,i), v_true(:,i));
end

%% Reconstruction
opts = default_options();
opts.noise_std = noise_std;
opts.reference_director = [1, 0, 0];
opts.n_samples = n_samples;
linear = shape_sensing(s, straight, cables, strain, opts);         % Eq. (23), as in the paper
opts.nonlinear = true;
full = shape_sensing(s, straight, cables, strain, opts);           % full strain equation
opts.method = "piecewise"; piecewise = shape_sensing(s, straight, cables, strain, opts);
beam = integrate_beam(s, start, full.u, full.v);
fprintf('Solved for: %s\n', strjoin(full.strains, ', '));
fprintf('Largest distance from the true shape\n');
fprintf('  linear strain equation      %8.4f m\n', max(vecnorm(linear.r - r_true)));
fprintf('  nonlinear strain equation   %8.4f m\n', max(vecnorm(full.r - r_true)));
fprintf('  same, constant per gauge    %8.4f m\n', max(vecnorm(piecewise.r - r_true)));
fprintf('  Euler-Bernoulli beam        %8.4f m\n', max(vecnorm(beam - r_true)));

%% Error bound, computed in four ways
fprintf('Root-mean-square error at the end of the rod\n');
fprintf('  %-12s %7.3f m\n', "ODEs", full.rms_error(end));
opts.method = "weak_rk";     opts.n_substeps = 10;  rk = shape_sensing(s, straight, cables, strain, opts);
opts.method = "milstein";    opts.n_substeps = 100; mi = shape_sensing(s, straight, cables, strain, opts);
opts.method = "monte_carlo"; opts.nonlinear = false; mc = shape_sensing(s, straight, cables, strain, opts);
fprintf('  %-12s %7.3f m\n', "weak RK", rk.rms_error(end), "Milstein", mi.rms_error(end), "Monte Carlo", mc.rms_error(end));

%% Figures
figure('Name', 'Cables'); plot_cables(cables, 0.5); axis equal
figure('Name', 'Shape'); plot_rod(rk); hold on
plot3(r_true(1,:), r_true(2,:), r_true(3,:), 'k--', 'LineWidth', 1); hold off
legend('mean reconstructed shape', 'true shape', 'Location', 'best')
title('Reconstructed shape with random samples')
figure('Name', 'Error bound');
plot(s, full.rms_error, 'k-', s, rk.rms_error, '--', s, mi.rms_error, ':', s, mc.rms_error, '-.', 'LineWidth', 1.5)
legend('ODEs', 'weak Runge-Kutta', 'Milstein', 'Monte Carlo', 'Location', 'northwest')
xlabel('s [m]'); ylabel('root-mean-square position error [m]'); grid on
