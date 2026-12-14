function Z = weak_rk_step(Z, A0, A1, B0, B1, dW, V, dt)
% One step of the weak order 2.0 Runge-Kutta scheme (Eqs. C.1 and C.2).
%
% The rod equations are linear, so the support values R and U can be eliminated:
%   R+ + R- = 2(Y + AY dt),   R+ - R- = 2 BjY sqrt(dt),
%   U+ + U- - 2Y = 0,         U+ - U- = 2 BrY sqrt(dt),
% which leaves the form below. A0, B0 hold at the start of the step and A1, B1 at its end.
n = size(B0, 3);
AY = Z*A0.';
BY = zeros([size(Z), n]);
w = repmat(dW, 3, 1);                                              % same noise for x, y and z rows
noise = zeros(size(Z));
for j = 1:n
    BY(:,:,j) = Z*B0(:,:,j).';
    noise = noise + BY(:,:,j).*w(:,j);
end
Y_end = Z + AY*dt + noise;                                         % Eq. C.2a
Z_new = Z + (Y_end*A1.' + AY)*dt/2;
for j = 1:n
    double_sum = zeros(size(Z));
    for r = 1:n
        double_sum = double_sum + BY(:,:,r).*(w(:,j).*w(:,r) + repmat(V(:,r,j), 3, 1));
    end
    Z_new = Z_new + (((Z + AY*dt)*B1(:,:,j).' + BY(:,:,j)).*w(:,j) + double_sum*B0(:,:,j).')/2;
end
Z = Z_new;
end
