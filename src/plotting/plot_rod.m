function plot_rod(result, varargin)
% Plot a reconstructed rod: axis, directors (d1 red, d2 green, d3 blue) and random samples.
%   plot_rod(result)                        result from shape_sensing
%   plot_rod(result, 'Arrows', 20, 'ArrowLength', 0.1, 'Color', 'm')
p = inputParser;
p.addParameter('Arrows', 15);
p.addParameter('ArrowLength', []);
p.addParameter('Color', 'm');
p.parse(varargin{:});
r = result.r;
if isempty(p.Results.ArrowLength)
    len = max(max(r, [], 2) - min(r, [], 2))/15;
else
    len = p.Results.ArrowLength;
end
held = ishold; hold on
if ~isempty(result.samples)
    for m = 1:size(result.samples.r, 3)
        q = result.samples.r(:,:,m);
        plot3(q(1,:), q(2,:), q(3,:), 'Color', [0 0 0 0.1], 'HandleVisibility', 'off');
    end
end
plot3(r(1,:), r(2,:), r(3,:), 'Color', p.Results.Color, 'LineWidth', 1.5);
k = unique(round(linspace(1, size(r, 2), p.Results.Arrows)));
colors = {'r', 'g', 'b'};
for i = 1:3
    d = len*reshape(result.D(:,i,k), 3, []);
    quiver3(r(1,k), r(2,k), r(3,k), d(1,:), d(2,:), d(3,:), 0, colors{i}, 'HandleVisibility', 'off');
end
axis equal; grid on; view(3)
xlabel('x [m]'); ylabel('y [m]'); zlabel('z [m]')
if ~held, hold off, end
end
