% Buried water pipeline crossing the Hayward Fault (Jasiak et al., Geophysical Research Letters).
%
% Reconstructs the pipe from the strain of three cables in every survey and reports how far
% it moved since the first survey, along and across the fault and along and across the pipe.
%
% On this branch u is fixed: the pipe keeps its initial bending and twist, and only the
% elongation v3 is solved for (default_options, strains = "v3").
%
% Results go to outputmedia/. Takes about four minutes, or two without videos.
here = fileparts(mfilename('fullpath'));
run(fullfile(here, '..', 'setup_paths.m'));
folder = fullfile(here, '..', 'data', 'claremont');
output = fullfile(here, '..', 'outputmedia');
if ~isfolder(output), mkdir(output); end

%% Settings
gauge_pitch = 0.1;                                                 % [m]
oversampling = 10;                                                 % points per gauge
smoothing = 0.1;                                                   % csaps parameter for the pipe axis
noise_std = 40e-6;                                                 % strain noise per gauge [-]
fault_position = 66;                                               % along the pipe [m]
strike = 130*pi/180;                                               % fault direction from east (x) towards north (y) [rad]; N40W
n_surveys = 31;                                                    % later columns are projections
make_videos = true;
cables = make_cables(0.45, 0, -[pi/4, 3*pi/4, pi/2]);              % north, south, top; d2 points down

%% Pipe axis and strains
xyz = readmatrix(fullfile(folder, 'pipe_coords_xyz_36pipe.csv'));
gauge = gauge_pitch*(0:size(xyz,1)-1);
point = linspace(0, gauge(end), (numel(gauge)-1)*oversampling + 1);
axis0 = interp1(gauge, xyz - xyz(1,:), point, 'spline').';
for i = 1:3, axis0(i,:) = csaps(point, axis0(i,:), smoothing, point); end
axis0 = axis0 - axis0(:,1);
s = [0, cumsum(vecnorm(diff(axis0, 1, 2)))];
names = ["N", "S", "Z"];
strain = zeros(numel(point), n_surveys, 3);
for c = 1:3
    file = fullfile(folder, "Pipe_Strain_" + names(c) + "_pipe_temp_comp.csv");
    table_ = readmatrix(file);                                     % first row: survey dates
    strain(:,:,c) = interp1(gauge, 1e-6*table_(2:end,1:n_surveys), point, 'spline');
end
dates = string(table_(1,1:n_surveys));

%% Reconstruction
opts = default_options();
opts.method = "piecewise";                                         % exact for constant strain per point
point_noise = noise_std*sqrt(oversampling);                        % same noise per metre as the gauges
[~, fault] = min(abs(s - fault_position));
clear result
for k = n_surveys:-1:1
    result(k) = shape_sensing(s, axis0, cables, squeeze(strain(:,k,:)).', opts);
end
first = result(1);
assert(max(abs(first.u - first.u0), [], 'all') == 0, 'u must be fixed on this branch.');

%% Displacement since the first survey, with the fault as the fixed point
along = [cos(strike); sin(strike); 0].*ones(1, numel(s));
across = [-sin(strike); cos(strike); 0].*ones(1, numel(s));
name = ["fault_parallel", "fault_perpendicular", "pipe_parallel", "pipe_perpendicular"];
label = ["parallel to the fault", "perpendicular to the fault", "parallel to the pipe", "perpendicular to the pipe"];
direction = {along, across, squeeze(first.D(:,3,:)), squeeze(first.D(:,1,:))};
displacement = zeros(n_surveys, numel(s), 4); band = zeros(4, numel(s));
for k = 1:n_surveys
    r = align_at_point(result(k).r, result(k).D, first.r, first.D, fault);
    for j = 1:4, displacement(k,:,j) = sum(direction{j}.*(r - first.r), 1); end
end

% Error band of the paper: the noise of v3 is the one of the fit of u1, u2 and v3 together,
% so the band leaves room for bending. The fit of v3 alone would give a narrower band.
[~, ~, gain] = solve_rod_strains(cables, s, squeeze(strain(:,1,:)).', first.u0, ["u1","u2","v3"], false);
for j = 1:4, band(j,:) = elongation_band(s, first.D, gain, point_noise, direction{j}, fault); end
fprintf('%-22s %-24s %s\n', 'displacement [mm]', 'range, last survey', 'largest error band (1 std)');
for j = 1:4
    fprintf('%-22s %6.2f to %5.2f %22.2f\n', name(j), 1e3*min(displacement(end,:,j)), 1e3*max(displacement(end,:,j)), 1e3*max(band(j,:)));
end

%% Tables, one per survey
for k = 1:n_surveys
    d = squeeze(displacement(k,:,:));
    T = array2table([s.', result(k).v(3,:).' - 1, d, band.'], ...
        'VariableNames', ["s", "elongation", "displacement_" + name, "std_" + name]);
    writetable(T, fullfile(output, sprintf('claremont_%02d_%s.csv', k, dates(k))));
end

%% Figures and videos
colors = turbo(n_surveys);
for j = 1:4
    figure('Name', label(j), 'Position', [100 100 960 540]); hold on
    for k = 1:n_surveys, draw_line(s, displacement(k,:,j), band(j,:), colors(k,:), dates(k)); end
    finish_axes(label(j)); legend('Location', 'eastoutside', 'NumColumns', 2);
    exportgraphics(gcf, fullfile(output, "displacement_" + name(j) + ".png"), 'Resolution', 200);
    if make_videos
        video = VideoWriter(fullfile(output, "displacement_" + name(j) + ".avi")); video.FrameRate = 1/0.6; open(video);
        fig = figure('Position', [100 100 960 540]);
        for k = 1:n_surveys
            clf(fig); hold on
            draw_line(s, displacement(k,:,j), band(j,:), colors(k,:), dates(k)); finish_axes(label(j)); legend('Location', 'northeast')
            writeVideo(video, getframe(fig));
        end
        close(video); close(fig);
    end
end
figure('Name', 'Elongation', 'Position', [100 100 960 540]);
r = result(end).r; e = result(end).v(3,:) - 1;
surface([r(1,:); r(1,:)], [r(2,:); r(2,:)], [r(3,:); r(3,:)], [e; e], 'FaceColor', 'none', 'EdgeColor', 'interp', 'LineWidth', 5);
axis equal; grid on; colorbar; clim([-2e-4 2e-4]); xlabel('x [m]'); ylabel('y [m]'); title("Elongation v_3 - 1, survey " + dates(end))
exportgraphics(gcf, fullfile(output, 'elongation.png'), 'Resolution', 200);

function draw_line(s, y, band, color, name)
fill([s, fliplr(s)], [y + band, fliplr(y - band)], color, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
plot(s, y, 'Color', color, 'LineWidth', 1.5, 'DisplayName', name);
end

function finish_axes(name)
set(gca, 'XDir', 'reverse'); xlim([0 200]); ylim([-8e-3 8e-3]); box on
xlabel('distance along the pipe s [m]'); ylabel('displacement [m]'); title("Displacement " + name)
end
