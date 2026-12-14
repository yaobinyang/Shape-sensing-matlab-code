function u0 = initial_strains(s, D)
% Bending and twist strains of the undeformed rod, from the change of its directors.
N = numel(s);
dD = reshape(derivative(reshape(D, 9, N), s), 3, 3, N);
u0 = zeros(3, N);
for p = 1:N
    W = D(:,:,p).'*dD(:,:,p);                                      % [0 -u3 u2; u3 0 -u1; -u2 u1 0]
    u0(:,p) = [W(3,2) - W(2,3); W(1,3) - W(3,1); W(2,1) - W(1,2)]/2;
end
end
