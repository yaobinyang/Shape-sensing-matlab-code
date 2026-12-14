function D = initial_frame(s, axis, reference_director)
% Directors of the undeformed rod, one 3x3 matrix per point with columns d1, d2, d3.
% d3 is the tangent. d1 and d2 are carried along the axis without twisting (parallel
% transport), so the initial twist u3 is zero and straight sections cause no problem.
% reference_director sets d1 at the first point; [] picks a horizontal direction.
N = numel(s);
T = derivative(axis, s);
T = T./vecnorm(T);
if isempty(reference_director)
    up = [0;0;1];
    if abs(T(:,1).'*up) > 0.99, up = [1;0;0]; end
    d1 = cross(T(:,1), up);
else
    d1 = reference_director(:) - (T(:,1).'*reference_director(:))*T(:,1);
end
assert(norm(d1) > 1e-8, 'initial_frame:director', 'reference_director is parallel to the rod axis.');
d1 = d1/norm(d1);
D = zeros(3, 3, N);
D(:,:,1) = [d1, cross(T(:,1), d1), T(:,1)];
for i = 2:N
    c = cross(T(:,i-1), T(:,i));
    K = [0, -c(3), c(2); c(3), 0, -c(1); -c(2), c(1), 0];
    d1 = D(:,1,i-1) + K*D(:,1,i-1) + K*(K*D(:,1,i-1))/(1 + T(:,i-1).'*T(:,i));
    d1 = d1 - (T(:,i).'*d1)*T(:,i);
    d1 = d1/norm(d1);
    D(:,:,i) = [d1, cross(T(:,i), d1), T(:,i)];
end
end
