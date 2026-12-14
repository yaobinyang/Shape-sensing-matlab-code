function [r, D, rms_error] = solve_moments(s, start, u, v, C)
% Mean shape and root-mean-square position error from ODEs (Algorithm 1, Eqs. 41 and 42).
%
% With Y = [r d1 d2 d3], all three rows of Y obey the same linear equation, so the error
% needs only the 4x4 matrix S = E[(Y-EY).'*(Y-EY)]. Integrating S itself, instead of the
% second moment, avoids subtracting two large numbers at the end.
%
% The strains vary smoothly between gauges (spline). The noise matrix C from noise_matrix is
% constant on each segment. Each segment is solved with fourth-order Runge-Kutta steps that
% turn the rod by at most 0.02 rad.
N = numel(s);
scale = max(abs(C(:))); if scale == 0, scale = 1; end              % keeps S near one
curve = spline(s, [u; v]);
operator = noise_operator();
turn = vecnorm(u);
r = zeros(3, N); D = zeros(3, 3, N); variance = zeros(1, N);
Y = start; S = zeros(4);
r(:,1) = Y(:,1); D(:,:,1) = Y(:,2:4);
for i = 2:N
    h = s(i) - s(i-1);
    K = max(2, ceil(h*max(turn(i-1:i))/0.02)); dt = h/K;
    c = ppval(curve, s(i-1) + (0:2*K)*dt/2);
    Q = C(:,:,i)*C(:,:,i).'/scale^2;
    noise = reshape(operator*Q(:), 16, 16);
    for k = 1:K
        A0 = rod_matrix(c(1:3,2*k-1), c(4:6,2*k-1));
        A1 = rod_matrix(c(1:3,2*k), c(4:6,2*k));
        A2 = rod_matrix(c(1:3,2*k+1), c(4:6,2*k+1));
        [Y1, S1] = rates(Y, S, A0, noise, scale);
        [Y2, S2] = rates(Y + Y1*dt/2, S + S1*dt/2, A1, noise, scale);
        [Y3, S3] = rates(Y + Y2*dt/2, S + S2*dt/2, A1, noise, scale);
        [Y4, S4] = rates(Y + Y3*dt, S + S3*dt, A2, noise, scale);
        Y = Y + (Y1 + 2*Y2 + 2*Y3 + Y4)*dt/6;
        S = S + (S1 + 2*S2 + 2*S3 + S4)*dt/6;
    end
    r(:,i) = Y(:,1); D(:,:,i) = Y(:,2:4); variance(i) = S(1,1);
end
rms_error = scale*sqrt(max(variance, 0));
end

function [dY, dS] = rates(Y, S, A, noise, scale)
P = scale^2*S + Y.'*Y;                                             % S is divided by scale^2
dY = Y*A.';
dS = A*S + S*A.' + reshape(noise*P(:), 4, 4);
end

function operator = noise_operator()
% The noise term of Eq. (42), sum_j B_j*P*B_j.', is linear in Q = C*C.' and in P. This
% 256x36 matrix turns Q(:) into the 16x16 matrix that acts on P(:).
unit = eye(6); G = zeros(4, 4, 6);
for k = 1:6, G(:,:,k) = rod_matrix(unit(1:3,k), unit(4:6,k)); end
operator = zeros(256, 36);
for k = 1:6
    for l = 1:6, operator(:, k + 6*(l-1)) = reshape(kron(G(:,:,l), G(:,:,k)), [], 1); end
end
end
