%% UpLink_FSO_Channel.m
clear; clc; close all;

% ===== Global / scenario params =====
global flag FSO_SIM;

Lin = 1e-3; Lout = 100; flag = 'mvK'; %#ok<NASGU>  % 这里保留你原有变量习惯
deltax = 4e-2;                 % sample pitch [m]
wvl    = 1550e-9;              % wavelength [m]
N      = 512;                  % grid size

% ===== Precompute grids (same as your code) =====
k  = 2*pi/wvl;
nn = (-N/2:N/2-1);

[X, Y] = meshgrid(nn*deltax);                % space [m]
deltaf = 1/(N*deltax);                       % freq pitch [1/m]
[fx, fy] = meshgrid(nn*deltaf, nn*deltaf);
fsq = fx.^2 + fy.^2;

% ===== pack into global struct for Phase_Screen_Propagation =====
FSO_SIM = struct();
FSO_SIM.wvl    = wvl;
FSO_SIM.deltax = deltax;
FSO_SIM.N      = N;
FSO_SIM.deltaf = deltaf;
FSO_SIM.fsq    = fsq;
FSO_SIM.X      = X;
FSO_SIM.Y      = Y;

%% ===== Tx Gaussian beam (keep your original beam definition) =====
r2 = X.^2 + Y.^2;
w0 = 0.5;                                % beam waist [m]  (你后续可改大以适配长距离)
Dz_total_for_curv = Inf;                  % 仅用于你原来的曲率项示例（不影响分段Dz）
z0 = Dz_total_for_curv;
zR = pi*w0^2/wvl;
Rz = z0*(1 + (zR/z0)^2);

P0 = 5.4;                              % 
I0 = 2*P0/(pi*w0^2);
E0 = sqrt(I0);

Uin = E0 * exp(-r2/w0^2) .* exp(-1i*k*r2/(2*Rz));

%% ===== Define NON-uniform segments + phase screen files =====
% 方案A：你可以手动指定不等距 dz_list（单位 m）
% dz_list = [100, 200, 200, 500, 1000];  % 例子：5段
%
% 方案B：直接用 layer_edges（例如 0-25km 的层边界）
%% ===== Define NON-uniform segments (14 layers) + phase screen files =====
layer_edges = [ ...
      0,   100,   300,   500,  1000,  2000,  3000,  5000, ...
   7000, 10000, 12000, 15000, 18000, 22000, 25000, 600000];   % [m]

dz_list = diff(layer_edges)   *   (1 / cosd(90 - 30));  % 14 segments ;   (1 / cosd(90 - 90))的含义是上行链路的不同仰角对传输距离的放大系数，90所减去的后者是仰角

phaseDir = 'C:\Users\LI\Desktop\LEE\MatlabCoding\FSO\AAA_PhaseScreen\Good_FSO_Model\FSO_Channel\UpLink_FSO_Channel\UpLink_Phase_Screen\30_angle_40mm×512\9';

%phaseDir = 'C:\Users\LI\Desktop\LEE\MatlabCoding\FSO\AAA_PhaseScreen\Good_FSO_Model\FSO_Channel\UpLink_FSO_Channel\UpLink_Circle\Uplink_Circle_Phase_Screens\90_angle_40mm×512\set_001';

% 14个相位屏文件（按 TF1~TF14 命名）
phaseFile_1  = fullfile(phaseDir, 'Up_Link_Phase_Screen_20mm×512_1.txt');
phaseFile_2  = fullfile(phaseDir, 'Up_Link_Phase_Screen_20mm×512_2.txt');
phaseFile_3  = fullfile(phaseDir, 'Up_Link_Phase_Screen_20mm×512_3.txt');
phaseFile_4  = fullfile(phaseDir, 'Up_Link_Phase_Screen_20mm×512_4.txt');
phaseFile_5  = fullfile(phaseDir, 'Up_Link_Phase_Screen_20mm×512_5.txt');
phaseFile_6  = fullfile(phaseDir, 'Up_Link_Phase_Screen_20mm×512_6.txt');
phaseFile_7  = fullfile(phaseDir, 'Up_Link_Phase_Screen_20mm×512_7.txt');
phaseFile_8  = fullfile(phaseDir, 'Up_Link_Phase_Screen_20mm×512_8.txt');
phaseFile_9  = fullfile(phaseDir, 'Up_Link_Phase_Screen_20mm×512_9.txt');
phaseFile_10 = fullfile(phaseDir, 'Up_Link_Phase_Screen_20mm×512_10.txt');
phaseFile_11 = fullfile(phaseDir, 'Up_Link_Phase_Screen_20mm×512_11.txt');
phaseFile_12 = fullfile(phaseDir, 'Up_Link_Phase_Screen_20mm×512_12.txt');
phaseFile_13 = fullfile(phaseDir, 'Up_Link_Phase_Screen_20mm×512_13.txt');
phaseFile_14 = fullfile(phaseDir, 'Up_Link_Phase_Screen_20mm×512_14.txt');
phaseFile_15 = fullfile(phaseDir, 'Up_Link_Phase_Screen_20mm×512_15.txt');

%% ===== 14段显式相位屏传播（不使用循环）=====
U_0  = Uin;

% 第1段：0–100 m
U_1  = Phase_Screen_Propagation(dz_list(1),  phaseFile_1,  U_0);

% 第2段：100–300 m
U_2  = Phase_Screen_Propagation(dz_list(2),  phaseFile_2,  U_1);

% 第3段：300–500 m
U_3  = Phase_Screen_Propagation(dz_list(3),  phaseFile_3,  U_2);

% 第4段：500–1000 m
U_4  = Phase_Screen_Propagation(dz_list(4),  phaseFile_4,  U_3);

% 第5段：1000–2000 m
U_5  = Phase_Screen_Propagation(dz_list(5),  phaseFile_5,  U_4);

% 第6段：2000–3000 m
U_6  = Phase_Screen_Propagation(dz_list(6),  phaseFile_6,  U_5);

% 第7段：3000–5000 m
U_7  = Phase_Screen_Propagation(dz_list(7),  phaseFile_7,  U_6);

% 第8段：5000–7000 m
U_8  = Phase_Screen_Propagation(dz_list(8),  phaseFile_8,  U_7);

% 第9段：7000–10000 m
U_9  = Phase_Screen_Propagation(dz_list(9),  phaseFile_9,  U_8);

% 第10段：10000–12000 m
U_10 = Phase_Screen_Propagation(dz_list(10), phaseFile_10, U_9);

% 第11段：12000–15000 m
U_11 = Phase_Screen_Propagation(dz_list(11), phaseFile_11, U_10);

% 第12段：15000–18000 m
U_12 = Phase_Screen_Propagation(dz_list(12), phaseFile_12, U_11);

% 第13段：18000–22000 m
U_13 = Phase_Screen_Propagation(dz_list(13), phaseFile_13, U_12);

% 第14段：22000–25000 m
U_14 = Phase_Screen_Propagation(dz_list(14), phaseFile_14, U_13);

% 第15段：25000–500000 m
U_15 = Phase_Screen_Propagation(dz_list(15), phaseFile_15, U_14);

Uout = U_15;

%U_vacuum  = Phase_Screen_Propagation(max(layer_edges)*(1 / cosd(90 - 90)) ,  phaseFile_15,  Uin);
%% ===== Measurements & plots =====
Asq  = abs(Uout).^2;
p    = angle(Uout);

% 与OptiSystem一致的旋转视角（保留你原习惯）
useRotated = true;
x0 = nn*deltax;  y0 = x0;

if useRotated
    Asq_plot = rot90(Asq,1);
    p_plot   = rot90(p,1);
    x_plot = -y0;
    y_plot = flip(x0);
    ttl_suf = ' (rotated 90° CCW)';
else
    Asq_plot = Asq;
    p_plot   = p;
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

fprintf('Done. Segments=%d, Total distance=%.1f m, meanI=%.3g, varI=%.3g\n', ...
    numel(dz_list), sum(dz_list), mean(Asq(:)), var(Asq(:)));




%figure; imagesc(x_plot, y_plot, abs(Uout).^2);axis image; set(gca,'YDir','normal'); colormap(jet);cb = colorbar; ylabel(cb,'Intensity |E|^2 (a.u.)');title(['Rx Intensity' ttl_suf]);