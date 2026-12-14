function tests = test_noise
% Error bounds: the ODEs, both stochastic schemes and the Monte Carlo must agree.
tests = functiontests(localfunctions);
end

function setup(t)
rng(3);
t.TestData.cables = [make_cables(0.01, 1, 2*pi*(0:5)/6), make_cables(0.005, 0, 2*pi*(0:2)/3)];
t.TestData.start = [zeros(3,1), eye(3)];
end

function test_straight_rod_against_closed_form(t)
% For a straight rod and small noise the position error is known exactly (cf. Eq. 36):
%   E|dr|^2 = sum_p |a_p|^2 s^3/3 + |b_p|^2 s + a_p.b_p s^2,  a_p = Cu_p x e3,  b_p = Cv_p
s = 0:0.5:20; sigma = 1e-8; N = numel(s);
out = shape_sensing(s, [0*s; 0*s; s], make_cables(0.01, 0, [0 1.9 4]), zeros(3, N), struct('noise_std', sigma, 'strains', "auto"));
C = sigma*sqrt(0.5)*out.noise_gain(:,:,1); a = cross(C(1:3,:), repmat([0;0;1], 1, 3)); b = C(4:6,:);
exact = sqrt(sum(a.^2, 'all')*s.^3/3 + sum(b.^2, 'all')*s + sum(a.*b, 'all')*s.^2);
verifyEqual(t, out.rms_error, exact, 'RelTol', 1e-5, 'AbsTol', 1e-16);
end

function test_weak_step_against_published_scheme(t)
% One step of weak_rk_step against Eqs. (C.1) and (C.2) written out term by term.
n = 3; M = 4; dt = 0.1; Z = randn(3*M, 4); A = randn(4); B = randn(4, 4, n);
[dW, V] = weak_increments(M, n, dt);
got = weak_rk_step(Z, A, A, B, B, dW, V, dt);
for i = 1:3*M
    Y = Z(i,:).'; m = mod(i-1, M) + 1; w = dW(m,:);
    bar = Y + A*Y*dt; for j = 1:n, bar = bar + B(:,:,j)*Y*w(j); end
    new = Y + A*(bar + Y)*dt/2;
    for j = 1:n
        Rp = Y + A*Y*dt + B(:,:,j)*Y*sqrt(dt); Rm = Y + A*Y*dt - B(:,:,j)*Y*sqrt(dt);
        one = Rp + Rm + 2*Y; two = (Rp - Rm)*(w(j)^2 - dt);
        for r = setdiff(1:n, j)
            Up = Y + B(:,:,r)*Y*sqrt(dt); Um = Y - B(:,:,r)*Y*sqrt(dt);
            one = one + Up + Um - 2*Y; two = two + (Up - Um)*(w(j)*w(r) + V(m,r,j));
        end
        new = new + B(:,:,j)*one*w(j)/4 + B(:,:,j)*two/(4*sqrt(dt));
    end
    verifyEqual(t, got(i,:).', new, 'AbsTol', 1e-11);
end
end

function test_random_numbers(t)
[dW, V] = weak_increments(2e5, 2, 0.01);
verifyEqual(t, [mean(dW), mean(dW.^2), mean(dW.^4)], [0 0 0.01 0.01 3e-4 3e-4], 'AbsTol', 2e-3);
verifyEqual(t, V(:,1,2), -V(:,2,1)); verifyEqual(t, unique(V(:,1,1)), -0.01); verifyEqual(t, mean(V(:,1,2)), 0, 'AbsTol', 1e-4);
end

function test_all_methods_agree(t)
% A bent and twisted rod with enough noise to see the second-order terms.
s = 0:0.25:10; N = numel(s); one = ones(1, N);
u = [0.3; 0.1; 0.2]*one; v = [0;0;1]*one; e = zeros(9, N);
for i = 1:N, e(:,i) = cable_strain(t.TestData.cables, s(i), [0;0;0], u(:,i), v(:,i)); end
base = struct('strains', "auto", 'noise_std', 50e-6, 'nonlinear', true, 'reference_director', [1,0,0]);
exact = integrate_rod(s, t.TestData.start, u, v);
ode = run_case(t, s, e, base, 'method', "moments");
verifyEqual(t, ode.r, exact, 'AbsTol', 1e-7);
verifyEqual(t, run_case(t, s, e, base, 'method', "piecewise").r, exact, 'AbsTol', 1e-9);
% method, substeps, samples; Milstein is only first order in the mean and needs small steps
cases = {"weak_rk", 4, 4000; "milstein", 64, 1000};
for k = 1:2
    [method, K, M] = cases{k,:};
    out = run_case(t, s, e, base, 'method', method, 'n_substeps', K, 'n_samples', M);
    verifyLessThan(t, norm(out.r(:,end) - ode.r(:,end)), 5*ode.rms_error(end)/sqrt(M), char(method));
    verifyEqual(t, out.rms_error(end), ode.rms_error(end), 'RelTol', 4/sqrt(M), char(method));
end
base.nonlinear = false; M = 1000;
ode = run_case(t, s, e, base, 'method', "moments");
out = run_case(t, s, e, base, 'method', "monte_carlo", 'n_samples', M);
verifyEqual(t, out.rms_error(end), ode.rms_error(end), 'RelTol', 4/sqrt(M));
end

function test_bound_against_every_single_reading(t)
% Without random numbers: change each reading by noise_std, one at a time, and add up the
% squares of the shifts. Helical cables with up to half a turn per gauge, and uneven gauges.
sigma = 20e-6; mixed = @(omega) [make_cables(0.02, 0, 0), make_cables(0.01, omega, 2*pi*(0:2)/3)];
cases = {0:0.1:10, mixed(5); 0:0.1:10, mixed(3); [0:0.1:1, 2:0.1:4], make_cables(0.01, 0, 2*pi*(0:2)/3)};
for k = 1:3
    [s, cables] = cases{k,:}; N = numel(s); n = numel(cables);
    opts = struct('strains', "auto", 'noise_std', sigma, 'reference_director', [1,0,0]);
    out = shape_sensing(s, [0*s; 0*s; s], cables, zeros(n, N), opts);
    total = 0;
    for i = 2:N
        for j = 1:n
            w = [out.u; out.v]; w(:,i) = w(:,i) + sigma*out.noise_gain(:,j,i);
            r = integrate_rod(s, t.TestData.start, w(1:3,:), w(4:6,:));
            total = total + sum((r(:,end) - out.r(:,end)).^2);
        end
    end
    verifyEqual(t, out.rms_error(end), sqrt(total), 'RelTol', 0.01, sprintf('case %d', k));
end
end

function test_assumed_error_of_unresolved_strains(t)
% Three straight cables: twist and shear are not measured and get an assumed 1 % error.
s = 0:0.1:4; N = numel(s); cables = make_cables(0.0035, 0, 2*pi*(0:2)/3); zero = zeros(3, N);
opts = struct('strains', "auto", 'unresolved_error', 0.01, 'reference_director', [1,0,0]);
out = shape_sensing(s, [0*s; 0*s; s], cables, zero, opts);          % straight: shear only
verifyEqual(t, out.rms_error, 0.01*sqrt(2*s), 'RelTol', 1e-3, 'AbsTol', 1e-12);
verifyEqual(t, out.r, out.r0, 'AbsTol', 1e-9);
for i = 1:N, e(:,i) = cable_strain(cables, s(i), [0;0;0], [0.5;0.3;0], [0;0;1]); end %#ok<AGROW>
ode = shape_sensing(s, [0*s; 0*s; s], cables, e, opts);             % bent: twist counts too
verifyGreaterThan(t, ode.rms_error(end), 1.1*out.rms_error(end));
opts.n_samples = 2000;
for method = ["monte_carlo", "weak_rk"]
    opts.method = method;
    got = shape_sensing(s, [0*s; 0*s; s], cables, e, opts);
    verifyEqual(t, got.rms_error(end), ode.rms_error(end), 'RelTol', 4/sqrt(2000), char(method));
end
opts.strains = "v3"; opts.method = "moments"; opts.unresolved_error = 0;
fixed = shape_sensing(s, [0*s; 0*s; s], cables, e, opts);
verifyEqual(t, fixed.rms_error, zeros(1, N));
end

function out = run_case(t, s, e, opts, varargin)
for k = 1:2:numel(varargin), opts.(varargin{k}) = varargin{k+1}; end
out = shape_sensing(s, [0*s; 0*s; s], t.TestData.cables, e, opts);
end
