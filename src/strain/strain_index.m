function index = strain_index(strains)
% Positions of the named strains in [u1 u2 u3 v1 v2 v3].
[found, index] = ismember(strains, ["u1","u2","u3","v1","v2","v3"]);
assert(all(found), 'strain_index:name', 'Unknown strain: %s', strjoin(strains(~found), ', '));
end
