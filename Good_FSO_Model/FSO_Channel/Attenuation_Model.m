%% fso_atmos_loss_satlink.m
% FSO atmospheric attenuation (no turbulence) for satellite-to-ground links
% - Extinction/attenuation coefficient from Kim model (visibility-based)
% - Total loss from Beer–Lambert idea: Loss(dB) = alpha_dB_per_km * L_atm_km
%
% References (textbook):
% - Beer–Lambert law / transmittance: T = exp(-gamma_t * L)  (Eq. 3.50 etc.)
% - Kim model + MATLAB code: Program 3.5
% - Typical visibility ranges by weather: Table 3.11

clear; clc;

%% ---------------- User parameters ----------------
lambda_nm     = 1550;    % wavelength [nm]
visibility_km = 50;      % visibility [km] (e.g., very clear: 23~50 km per Table 3.11)
elev_deg      = 30;      % elevation angle [deg] (0~90)
h_sat_km      = 500;     % satellite altitude above sea level [km]

% Geometry / atmosphere-layer parameters
Re_km   = 6371;   % Earth radius [km]
hg_km   = 0;      % ground station altitude [km]
h_toa_km = 20;    % "effective" atmosphere thickness contributing to visibility loss [km]
                 % You may set 10~20 km depending on how you define the aerosol/fog layer.

%% ---------------- Calculations ----------------
alpha_dB_per_km = kim_alpha_dB_per_km(lambda_nm, visibility_km);  % Kim model (Program 3.5)

[L_atm_km, L_total_km, geom_ok] = slant_paths_km(elev_deg, h_sat_km, Re_km, hg_km, h_toa_km);

loss_atm_dB = alpha_dB_per_km * L_atm_km;         % total atmospheric loss in dB
T_power     = 10^(-loss_atm_dB/10);               % power transmittance (equiv. to Beer–Lambert form)

%% ---------------- Display ----------------
fprintf('--- FSO atmospheric loss (no turbulence) ---\n');
fprintf('lambda = %.1f nm, visibility = %.3f km\n', lambda_nm, visibility_km);
fprintf('elevation = %.2f deg, satellite altitude = %.1f km\n', elev_deg, h_sat_km);
fprintf('alpha (Kim) = %.6f dB/km\n', alpha_dB_per_km);
fprintf('Atmospheric slant path L_atm = %.3f km (h_toa = %.1f km)\n', L_atm_km, h_toa_km);
if geom_ok
    fprintf('Total link range (ground->sat along LOS) L_total = %.3f km\n', L_total_km);
else
    fprintf('NOTE: Given (elev, h_sat) is geometrically inconsistent for a real satellite.\n');
    fprintf('      (You can still use L_atm based on elevation to estimate atmosphere loss.)\n');
end
fprintf('Total atmospheric loss = %.3f dB\n', loss_atm_dB);
fprintf('Power transmittance T = %.6f\n', T_power);

%% ---------------- Optional sweep example ----------------
% Sweep elevation angle to see how loss increases at low elevation.
doSweep = true;
if doSweep
    el = linspace(5, 90, 200);
    L_atm = arrayfun(@(e) slant_path_in_atmos_km(e, Re_km, hg_km, h_toa_km), el);
    loss = alpha_dB_per_km * L_atm;

    figure;
    plot(el, loss, 'LineWidth', 1.5);
    grid on;
    xlabel('Elevation angle (deg)');
    ylabel('Atmospheric loss (dB)');
    title(sprintf('Atmospheric loss vs elevation (Kim), V=%.1f km, \\lambda=%.0f nm', visibility_km, lambda_nm));
end

%% ======================= Functions =======================

function alpha_dB_km = kim_alpha_dB_per_km(wavl_nm, V_km)
% Kim model attenuation coefficient in dB/km (from textbook Program 3.5)
% Att_coeff = (3.91/V) * (lambda/550)^(-q)      [km^-1]
% Att_coeff_dB_km = 10*Att_coeff/log(10)

    if any(V_km <= 0)
        error('Visibility V_km must be > 0.');
    end
    if any(wavl_nm <= 0)
        error('Wavelength wavl_nm must be > 0.');
    end

    q = zeros(size(V_km));

    % Piecewise q (as in Program 3.5)
    q(V_km >= 50)                    = 1.6;
    q((V_km >= 6) & (V_km < 50))     = 1.3;
    q((V_km >= 1) & (V_km < 6))      = 0.16 .* V_km((V_km >= 1) & (V_km < 6)) + 0.34;
    q((V_km >= 0.5) & (V_km < 1))    = V_km((V_km >= 0.5) & (V_km < 1)) - 0.5;
    q(V_km < 0.5)                    = 0;

    Att_coeff = (3.91 ./ V_km) .* (wavl_nm/550) .^ (-q);     % [km^-1]
    alpha_dB_km = 10 .* Att_coeff ./ log(10);               % [dB/km]
end

function L_atm_km = slant_path_in_atmos_km(elev_deg, Re_km, hg_km, h_toa_km)
% Compute LOS path length inside atmosphere shell (ground radius -> R_toa).
% Simple spherical-Earth geometry: intersect ray with sphere of radius Re+h_toa.
%
% Ground station at radius Rg = Re+hg.
% Ray direction defined by elevation angle above local horizon.
% Return L_atm_km >= 0.

    if elev_deg <= 0 || elev_deg > 90
        error('Elevation elev_deg must be in (0, 90].');
    end
    if h_toa_km <= 0
        error('h_toa_km must be > 0.');
    end

    Rg  = Re_km + hg_km;
    Rtoa = Re_km + h_toa_km;

    % Place ground at (Rg,0,0). Local up is +x.
    % Elevation E: u = [sinE, cosE, 0].
    E = deg2rad(elev_deg);
    r0 = [Rg, 0, 0];
    u  = [sin(E), cos(E), 0];

    r0u = dot(r0, u);
    c   = dot(r0, r0) - Rtoa^2;

    disc = r0u^2 - c;
    if disc < 0
        % Should not happen for typical values; return 0 for robustness
        L_atm_km = 0;
        return;
    end

    s_exit = -r0u + sqrt(disc);  % positive root
    L_atm_km = max(s_exit, 0);
end

function [L_atm_km, L_total_km, ok] = slant_paths_km(elev_deg, h_sat_km, Re_km, hg_km, h_toa_km)
% Returns:
% - L_atm_km : path length inside atmosphere shell (to Re+h_toa)
% - L_total_km: total range to satellite sphere (Re+h_sat) along same LOS, if feasible
% - ok: whether (elev, h_sat) is geometrically feasible

    L_atm_km = slant_path_in_atmos_km(elev_deg, Re_km, hg_km, h_toa_km);

    % Total range to satellite sphere (useful for link budget; not needed for loss itself)
    Rg   = Re_km + hg_km;
    Rsat = Re_km + h_sat_km;

    E = deg2rad(elev_deg);
    r0 = [Rg, 0, 0];
    u  = [sin(E), cos(E), 0];

    r0u = dot(r0, u);
    c   = dot(r0, r0) - Rsat^2;
    disc = r0u^2 - c;

    if disc < 0
        ok = false;
        L_total_km = NaN;
    else
        ok = true;
        s_sat = -r0u + sqrt(disc);     % positive root
        L_total_km = max(s_sat, 0);
    end

    % If satellite is below top-of-atmosphere (rare), atmosphere path should not exceed total
    if ok && (L_atm_km > L_total_km)
        L_atm_km = L_total_km;
    end
end
