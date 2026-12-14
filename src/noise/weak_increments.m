function [dW, V] = weak_increments(M, n, dt)
% Random numbers of the weak order 2.0 scheme for M samples and n noise sources.
% dW (Mxn) takes the values -sqrt(3*dt), 0, sqrt(3*dt) with probability 1/6, 2/3, 1/6 (Eq. C.3).
% V (Mxnxn) is +-dt above the diagonal, -dt on it, and antisymmetric otherwise (Eq. C.4).
p = rand(M, n);
dW = sqrt(3*dt)*((p > 5/6) - (p < 1/6));
V = zeros(M, n, n);
for j = 1:n
    V(:,j,j) = -dt;
    for r = j+1:n
        V(:,j,r) = dt*sign(rand(M, 1) - 0.5);
        V(:,r,j) = -V(:,j,r);
    end
end
end
