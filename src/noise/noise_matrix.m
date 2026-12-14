function C = noise_matrix(s, gain, strains, noise_std, unresolved_error)
% Noise strength of the rod strains, C in d[u; v] = C dW (Eqs. 32 and 33), 6 x sources x N.
% C(:,:,i) holds on the segment that ends at gauge i, as the strains do in integrate_rod.
%
% The first columns belong to the cables: independent strain errors of noise_std in each
% gauge act as white noise of strength noise_std*sqrt(h), where h is the gauge pitch.
%
% The last columns, present if unresolved_error > 0, belong to the strains that the cables
% cannot resolve. Their error is unknown, so a fixed value is put in their rows of C
% (Section 4.2), with an independent source for each. A value of 0.01 means 1 % when
% averaged over one metre of rod.
N = numel(s);
C = noise_std*gain.*reshape(sqrt(segment_length(s)), 1, 1, N);
if unresolved_error > 0
    missing = setdiff(1:6, strain_index(strains));
    extra = zeros(6, numel(missing));
    extra(sub2ind(size(extra), missing, 1:numel(missing))) = unresolved_error;
    C = cat(2, C, repmat(extra, 1, 1, N));
end
end
