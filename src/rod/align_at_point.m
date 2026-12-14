function [r, D] = align_at_point(r, D, r_ref, D_ref, i)
% Move a shape rigidly so that its position and directors at point i match a reference.
%
% This moves one shape only. The error bound of shape_sensing (rms_error) still belongs to
% the first gauge as the fixed point. For a bound about point i, use a sampling method, align
% every sample (samples.r(:,:,m), samples.D(:,:,:,m)) with r0 and D0 at point i, and take
% sqrt(sum(var(aligned, 0, 3), 1)).
Q = D_ref(:,:,i)*D(:,:,i).';
r = Q*(r - r(:,i)) + r_ref(:,i);
D = reshape(Q*reshape(D, 3, []), size(D));
end
