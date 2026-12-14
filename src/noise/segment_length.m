function h = segment_length(s)
% Length of the segment that ends at each gauge. The first gauge gets that of the second.
h = [s(2) - s(1), diff(s)];
end
