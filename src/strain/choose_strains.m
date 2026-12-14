function strains = choose_strains(cables, s, u0, requested)
% Decide which Darboux strains the cables can resolve.
%
% "auto" takes the first set below that the cables resolve well at every gauge:
%   u1 u2 u3 v1 v2 v3   bending, twist, shear, elongation; six or more cables, e.g. three
%                       straight and three helical ones
%   u1 u2 u3 v3         no shear; four or more cables, straight and helical ones mixed
%   u1 u2 v3            no shear or twist; e.g. three straight cables
%   u1 u2               bending only, elongation taken as zero
%   v3                  elongation only
% A list of names is used as given. It is an error if the cables cannot resolve it, and a
% warning is given if they barely can.
%
% The measure is the smallest singular value of the chosen columns of the strain gradient,
% relative to the size of the whole gradient. It is the factor by which noise is amplified.
if isequal(requested, "auto")
    sets = {["u1","u2","u3","v1","v2","v3"], ["u1","u2","u3","v3"], ["u1","u2","v3"], ["u1","u2"], "v3"};
    for k = 1:numel(sets)
        strains = sets{k};
        q = resolution(cables, s, u0, strains);
        if min(q) > max(1e-3, median(q)/20), break, end
        assert(k < numel(sets), 'choose_strains:unresolved', 'The cables cannot resolve any strain.');
    end
    if isequal(strains, "v3") && numel(cables) > 1
        warning('choose_strains:bending', ['These cables cannot resolve bending in both directions, ' ...
            'so only v3 is solved for. Name the strains in opts.strains to get bending in one plane.']);
    end
else
    strains = reshape(requested, 1, []);
    [q, i] = min(resolution(cables, s, u0, strains));
    assert(q > 1e-6, 'choose_strains:unresolved', 'The cables cannot resolve: %s.', strjoin(strains, ', '));
    if q < 1e-3
        warning('choose_strains:weak', 'The cables barely resolve %s at s = %g.', strjoin(strains, ', '), s(i));
    end
end
end

function q = resolution(cables, s, u0, strains)
index = strain_index(strains);
q = zeros(size(s));
if numel(index) > numel(cables), return, end
R = max([cables.R]); if R == 0, R = 1; end
scale = [1/R, 1/R, 1/R, 1, 1, 1];                                  % make all columns dimensionless
for i = 1:numel(s)
    H = cable_strain_gradient(cables, s(i), u0(:,i), u0(:,i), [0;0;1]).*scale;
    q(i) = min(svd(H(:,index)))/norm(H);
end
end
