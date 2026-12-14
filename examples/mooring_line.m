% Mooring line with one straight and three helical cables (ML1S3H, Section 4.3).
%
% Four cables, with straight and helical ones mixed, resolve bending, twist and elongation.
% The script builds strains for a known bent and twisted shape and reconstructs it with
% twist, with twist and the nonlinear strain equation, and with twist left out. The measured strains are not in this repository.
% To use your own, replace "strain" below: row 1 is the straight cable, rows 2 to 4 are the
% helical cables in the order of their angles (60, 180 and 300 degrees).
run(fullfile(fileparts(mfilename('fullpath')), '..', 'setup_paths.m'));

%% Settings
s = 0:0.0026:4.5682;                                               % gauge positions [m]
noise_std = 20e-6;                                                 % strain noise [-]
R_rope = 8.84e-3;                                                  % [m]
cables = [make_cables(R_rope*(1 + 2/sqrt(3)), 0.073, 0), ...
          make_cables(R_rope/sqrt(3), 7.5157, pi/3 + 2*pi*(0:2)/3)];

%% True shape and cable strains
one = ones(size(s));
u_true = [0.05; 0; 0.3]*one + [0; 0.1; 0]*sin(2*pi*s/s(end));
v_true = [0; 0; 1.0001]*one;
straight = [0*s; 0*s; s];
r_true = integrate_rod(s, [zeros(3,1), eye(3)], u_true, v_true);
strain = zeros(4, numel(s));
for i = 1:numel(s)
    strain(:,i) = cable_strain(cables, s(i), [0;0;0], u_true(:,i), v_true(:,i));
end

%% Reconstruction
opts = default_options();
opts.noise_std = noise_std;
opts.reference_director = [1, 0, 0];
with_twist = shape_sensing(s, straight, cables, strain, opts);
opts.nonlinear = true;
nonlinear = shape_sensing(s, straight, cables, strain, opts);
opts.nonlinear = false;
opts.strains = ["u1", "u2", "v3"];
without_twist = shape_sensing(s, straight, cables, strain, opts);
report("with twist", with_twist, r_true, u_true);
report("with twist, nonlinear", nonlinear, r_true, u_true);
report("without twist", without_twist, r_true, u_true);

%% Figures
figure('Name', 'Cables'); plot_cables(cables, 0.2); axis equal
figure('Name', 'Shape'); plot_rod(with_twist); hold on
plot3(without_twist.r(1,:), without_twist.r(2,:), without_twist.r(3,:), 'b-', 'LineWidth', 1.5)
plot3(r_true(1,:), r_true(2,:), r_true(3,:), 'k--', 'LineWidth', 1.5); hold off
legend('with twist', 'without twist', 'true shape', 'Location', 'best')
figure('Name', 'Twist');
plot(s, with_twist.u(3,:), 'm-', s, nonlinear.u(3,:), 'b-', s, u_true(3,:), 'k--', 'LineWidth', 1.5)
ylim([0 0.4]); legend('reconstructed', 'reconstructed, nonlinear', 'true', 'Location', 'southeast'); xlabel('s [m]'); ylabel('twist u_3 [rad/m]'); grid on

function report(name, result, r_true, u_true)
fprintf('%-22s solved for %-12s tip off by %6.1f mm, error bound %5.1f mm, twist off by up to %.4f rad/m\n', name, ...
    strjoin(result.strains, ' '), 1e3*norm(result.r(:,end) - r_true(:,end)), ...
    1e3*result.rms_error(end), max(abs(result.u(3,:) - u_true(3,:))));
end
