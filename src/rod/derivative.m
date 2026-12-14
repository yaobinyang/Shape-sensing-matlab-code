function dy = derivative(y, s)
% Second-order derivative of the rows of y with respect to s, also at both ends and for
% uneven spacing. (gradient is only first order at the ends, which would halve the initial
% curvature of a curved rod there.)
N = numel(s); h = diff(s);
if N == 2, dy = repmat((y(:,2) - y(:,1))/h, 1, 2); return, end
a = h(1:end-1); b = h(2:end);
dy = zeros(size(y));
dy(:,2:end-1) = -b./(a.*(a+b)).*y(:,1:end-2) + (b-a)./(a.*b).*y(:,2:end-1) + a./(b.*(a+b)).*y(:,3:end);
a = h(1); b = h(2);
dy(:,1) = -(2*a+b)/(a*(a+b))*y(:,1) + (a+b)/(a*b)*y(:,2) - a/(b*(a+b))*y(:,3);
a = h(end); b = h(end-1);
dy(:,N) = (2*a+b)/(a*(a+b))*y(:,N) - (a+b)/(a*b)*y(:,N-1) + a/(b*(a+b))*y(:,N-2);
end
