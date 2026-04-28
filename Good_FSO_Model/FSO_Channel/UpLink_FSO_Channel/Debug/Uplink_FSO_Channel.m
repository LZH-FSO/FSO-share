%% Uplink_FSO_Channel.m
% Debug uplink split-step FSO channel model.
% Run UpLink_Phase_Screen_Generator.m first to create the atmospheric screens.
clear; clc; close all;

global FSO_SIM;

%% Scenario parameters
wvl     = 1550e-9;      % wavelength [m]
deltax  = 4e-2;         % sample pitch [m]
N       = 512;          % grid size
P0      = 5.4;          % transmitted optical power in simulation units
w0      = 0.5;          % transmitter Gaussian waist [m]
elevation_deg = 30;     % link elevation angle [deg]

% Set a finite value to model a receiver aperture. Inf uses the full grid.
rx_aperture_radius = Inf;  % [m]
useRotated = true;

% Vertical layer edges. The 25-600 km segment is vacuum propagation.
layer_edges = [ ...
      0,   100,   300,   500,  1000,  2000,  3000,  5000, ...
   7000, 10000, 12000, 15000, 18000, 22000, 25000, 600000];  % [m]

dz_vertical = diff(layer_edges);
dz_list = dz_vertical ./ sind(elevation_deg);  % slant path length in each segment [m]
nSegments = numel(dz_list);
nTurbulent = nSegments - 1;                    % no phase screen above 25 km

%% Grids and global simulation state
k  = 2*pi/wvl;
nn = (-N/2:N/2-1);
[X, Y] = meshgrid(nn*deltax);
deltaf = 1/(N*deltax);
[fx, fy] = meshgrid(nn*deltaf, nn*deltaf);
fsq = fx.^2 + fy.^2;

FSO_SIM = struct();
FSO_SIM.wvl = wvl;
FSO_SIM.deltax = deltax;
FSO_SIM.N = N;
FSO_SIM.deltaf = deltaf;
FSO_SIM.fsq = fsq;
FSO_SIM.X = X;
FSO_SIM.Y = Y;
FSO_SIM.elevation_deg = elevation_deg;
FSO_SIM.layer_edges = layer_edges;
FSO_SIM.dz_list = dz_list;

% Conservative angular-spectrum step limit for fixed sampling.
FSO_SIM.maxPropStep = 0.5 * N * deltax^2 / wvl;

%% Transmitter Gaussian beam at the waist plane
r2 = X.^2 + Y.^2;
I0 = 2*P0/(pi*w0^2);
E0 = sqrt(I0);
Uin = E0 * exp(-r2/w0^2);

%% Phase-screen paths
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir)
    scriptDir = pwd;
end
phaseDir = fullfile(scriptDir, 'UpLink_Phase_Screen', ...
    sprintf('%gdeg_40mmx512', elevation_deg), 'set_001');

phaseFiles = repmat({''}, 1, nSegments);
for idx = 1:nTurbulent
    phaseFiles{idx} = fullfile(phaseDir, sprintf('Up_Link_Phase_Screen_40mmx512_%02d.txt', idx));
end

missing = phaseFiles(1:nTurbulent);
missing = missing(~cellfun(@isfile, missing));
if ~isempty(missing)
    error(['Missing phase screen file:\n  %s\nRun Debug/UpLink_Phase_Screen_Generator.m first, ' ...
        'or update phaseDir/elevation_deg so the files match this channel model.'], missing{1});
end

%% Split-step propagation
U = Uin;
for idx = 1:nSegments
    U = Phase_Screen_Propagation(dz_list(idx), phaseFiles{idx}, U);
end
Uout = U;

% Vacuum Gaussian reference mode at the receiver plane. This is the modal
% basis used for the Gaussian energy fraction calculation.
Uref = Phase_Screen_Propagation(sum(dz_list), '', Uin);

%% Gaussian modal energy fraction
if isfinite(rx_aperture_radius)
    rxMask = r2 <= rx_aperture_radius^2;
else
    rxMask = true(size(r2));
end

[eta00, a00, rxPower, refPower] = gaussian_mode_fraction(Uout, Uref, rxMask, deltax);

%% Measurements and plots
Asq = abs(Uout).^2;
p = angle(Uout);
x0 = nn*deltax;
y0 = x0;

if useRotated
    Asq_plot = rot90(Asq, 1);
    p_plot = rot90(p, 1);
    x_plot = -y0;
    y_plot = flip(x0);
    ttl_suf = ' (rotated 90 deg CCW)';
else
    Asq_plot = Asq;
    p_plot = p;
    x_plot = x0;
    y_plot = y0;
    ttl_suf = '';
end

figure; imagesc(x_plot, y_plot, Asq_plot);
axis image; set(gca,'YDir','normal'); colormap(jet);
cb = colorbar; ylabel(cb,'Intensity |E|^2 (a.u.)');
title(['Rx Intensity' ttl_suf]);

figure; imagesc(x_plot, y_plot, p_plot);
axis image; set(gca,'YDir','normal'); colormap(hsv);
cb = colorbar; ylabel(cb,'Phase (rad)');
title(['Rx Phase' ttl_suf]);

fprintf('Done. Elevation=%.1f deg, segments=%d, total slant distance=%.3f km\n', ...
    elevation_deg, nSegments, sum(dz_list)/1e3);
fprintf('meanI=%.3g, varI=%.3g, rxPower=%.6e, refPower=%.6e\n', ...
    mean(Asq(:)), var(Asq(:)), rxPower, refPower);
fprintf('Gaussian fundamental mode fraction eta00=%.8f, projection amplitude |a00|=%.6e\n', ...
    eta00, abs(a00));

function [eta, coeff, signalPower, modePower] = gaussian_mode_fraction(U, modeField, mask, dx)
    idx = mask & isfinite(real(U)) & isfinite(imag(U)) & ...
        isfinite(real(modeField)) & isfinite(imag(modeField));
    dA = dx^2;

    signalPower = sum(abs(U(idx)).^2) * dA;
    modePower = sum(abs(modeField(idx)).^2) * dA;

    if signalPower <= 0 || modePower <= 0
        eta = NaN;
        coeff = NaN;
        return;
    end

    overlap = sum(conj(modeField(idx)) .* U(idx)) * dA;
    eta = abs(overlap)^2 / (signalPower * modePower);
    coeff = overlap / modePower;
end
