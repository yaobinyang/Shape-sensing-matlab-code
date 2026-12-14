function band = elongation_band(s, D, gain, noise_std, direction, fixed)
% Standard deviation of the position along a direction, when only the elongation v3 is solved.
%
% With u fixed the directors have no random part, so the position error is the integral of
% the v3 noise along d3. Its standard deviation, exact for equal gauge spacing, is
%   band(s)^2 = integral from s(fixed) to s of C3^2 (direction(s).d3)^2
%   s, D        arc length (1xN) and directors (3x3xN), from shape_sensing
%   gain        6xnxN, from solve_rod_strains; row 6 turns strain errors into errors of v3
%   noise_std   standard deviation of the strain readings [-]
%   direction   3xN unit vectors, one per point
%   fixed       index of the point that is held in place
% This is the noise of one survey. The noise of a reference survey is not included.
N = numel(s);
strength = noise_std^2*gradient(s).*reshape(sum(gain(6,:,:).^2, 2), 1, N);
d3 = reshape(D(:,3,:), 3, N);
pairs = [1 1; 2 2; 3 3; 1 2; 1 3; 2 3]; weight = [1 1 1 2 2 2].';  % entries of a symmetric matrix
moment = zeros(6, N);
for p = 1:6, moment(p,:) = cumtrapz(s, strength.*d3(pairs(p,1),:).*d3(pairs(p,2),:)); end
moment = (moment - moment(:,fixed)).*sign((1:N) - fixed);          % positive on both sides
band = sqrt(max(sum(weight.*direction(pairs(:,1),:).*direction(pairs(:,2),:).*moment, 1), 0));
end
