function plot_cables(cables, length_shown)
% Plot the cable layout on a straight rod. Helical cables are red, straight ones green.
s = linspace(0, length_shown, 400);
held = ishold; hold on
for c = cables
    color = 'g'; if c.omega ~= 0, color = 'r'; end
    phase = 2*pi*c.omega*s + c.theta;
    plot3(c.R*cos(phase), c.R*sin(phase), s, color, 'LineWidth', 1.5);
end
grid on; view(3)
xlabel('x^1 [m]'); ylabel('x^2 [m]'); zlabel('s [m]')
if ~held, hold off, end
end
