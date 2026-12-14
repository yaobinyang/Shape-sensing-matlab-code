% Laboratory test on a commercial 3D sensor, filmed while it is bent by hand (Section 4.2).
%
% Reads the OFDR strain files in data/lab_rod, reconstructs the six shapes of Fig. 13 and, if
% the video file is there, draws them over the matching video frames.
%
% Only straight cables are used, so twist and shear cannot be measured (see choose_strains).
% They are taken as zero in the mean shape, and an error of 1 % is assumed for each of them
% in the error bound (unresolved_error). Takes about a minute, mostly to read the files.
here = fileparts(mfilename('fullpath'));
run(fullfile(here, '..', 'setup_paths.m'));
folder = fullfile(here, '..', 'data', 'lab_rod');

%% Settings
s = 0:0.0026:4;                                                    % gauge positions [m]
noise_std = 20e-6;                                                 % strain noise [-]
unresolved_error = 0.01;                                           % assumed error of twist and shear, 1 %
show_at = [82.637 149.771 248.202 291.312 326.781 359.747];        % times of the six shapes [s]
video_file = fullfile(folder, '00000.MTS');                        % '' to skip the video
width = 4.745e-3; height = 5.031e-3;                               % distances between cables [m]
angle = atan(height/width);
cables = make_cables(hypot(width, height)/2, 0, [pi/2 - angle, pi/2 + angle, angle - pi/2]);

%% Measured strain
name = "shapesensing_video_2024-11-19_02-59-48_ch%d_gages.tsv";    % Luna channel of each cable
first = [477, 469, 475]; last = [2005, 1997, 2006];                % gauges on the rod
channel = [1, 2, 4];
for c = 1:3
    [cable_data{c}, times] = read_luna(fullfile(folder, sprintf(name, channel(c))), first(c), last(c), s); %#ok<SAGROW>
end

%% Reconstruction
opts = default_options();
opts.noise_std = noise_std;
opts.unresolved_error = unresolved_error;
opts.reference_director = [1, 0, 0];
straight = [0*s; 0*s; s];
clock = seconds(times - times(1)) + 1;                             % the video starts 1 s earlier
use_video = isfile(video_file) && dir(video_file).bytes > 1e6 ...   % a small file is a Git LFS pointer
    && ~isempty(which('imwarp'));                                  % Image Processing Toolbox
if use_video
    try
        video = VideoReader(video_file);
    catch problem
        use_video = false; warning('lab_rod:video', 'Shown without video: %s', problem.message);
    end
end
figure('Name', 'Shapes', 'Position', [50 100 1500 550]); tiledlayout(1, numel(show_at));
for t = show_at
    [~, k] = min(abs(clock - t));
    strain = [cable_data{1}(k,:); cable_data{2}(k,:); cable_data{3}(k,:)];
    result = shape_sensing(s, straight, cables, strain, opts);
    fprintf('t = %6.1f s: tip at [%6.3f %6.3f %6.3f] m, error bound %.1f mm\n', ...
        t, result.r(:,end), 1e3*result.rms_error(end));
    nexttile
    if use_video, video.CurrentTime = t; draw_frame(readFrame(video)); end
    draw_shape(result); title(sprintf('t = %.1f s', t)); drawnow
end
legend({'mean shape', 'error bound'}, 'Location', 'northeast')

function [strain, times] = read_luna(file, first, last, s)
% Strain of one cable at the gauge positions s, relative to the second reading.
data = readmatrix(file, 'FileType', 'text', 'Delimiter', '\t', 'Range', [35 6]);
position = readmatrix(file, 'FileType', 'text', 'Delimiter', '\t', 'Range', [34 6 34 5+size(data, 2)]);
times = readtable(file, 'FileType', 'text', 'Delimiter', '\t', 'ReadVariableNames', false, ...
    'Range', [35 1 34+size(data, 1) 1]).Var1;
data = data(:,first:last) - data(2,first:last);
data = fillmissing(data, 'linear', 2, 'EndValues', 'nearest');
position = position(first:last) - position(first);
strain = 1e-6*interp1(position, data.', s*position(end)/s(end)).';
end

function draw_frame(frame)
% Remove the perspective of the camera and draw the video frame in metres.
width = 456; height = width*540/87;                                % white strip under the rod, pixels
from = [702 1048; 1158 1053; 1057 133; 871 131];
to = [702 1048; 702+width 1048; 702+width 1048-height; 702 1048-height];
frame = imcrop(imwarp(frame, fitgeotform2d(from, to, "projective")), [2510 1602 851 2673]);
image([-0.8124 0.8054], [-0.3533 4.694], flip(frame, 1)); hold on
end

function draw_shape(result)
y = result.r(2,:); z = result.r(3,:);
dy = squeeze(result.D(2,2,:)).'.*result.rms_error;                 % bound drawn along d2
dz = squeeze(result.D(3,2,:)).'.*result.rms_error;
plot(y, z, 'm-', 'LineWidth', 2); hold on
plot(y + dy, z + dz, 'k--', y - dy, z - dz, 'k--'); hold off
set(gca, 'YDir', 'normal')
axis equal; xlim([-1 1]); ylim([-0.5 4.5]); xlabel('y [m]'); ylabel('z [m]')
end
