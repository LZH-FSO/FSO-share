%% phase_resample_to_mat.m  —— 读取VPI相位屏并重采样为FSO模型所需格式
clear; clc;

%% ========= 配置区（按需修改） =========
inFile   = 'C:\Users\LI\Desktop\LEE\MatlabCoding\FSO\AAA_PhaseScreen\LEEEEEE_3\Phase Screen\Turbulence Phase Mask data.txt';   % 源相位屏文件(.txt 或 .dat)
outMat   = 'C:\Users\LI\Desktop\LEE\MatlabCoding\FSO\AAA_PhaseScreen\LEEEEEE_3\Phase Screen\Turbulence Phase Mask data_1mm×512.txt';             % 输出mat文件
savePng  = true;                                   % 是否保存图像
srcL_m   = 8.0;                                    % 源相位屏物理口径(米)，若非8m请改对！

% 目标网格(用于FSO仿真)：N与dx决定物理口径 L = N*dx
N_tgt    = 512;          % 目标网格点数
dx_tgt   = 1e-3;      % 目标网格间距(米)，例：0.25 mm
wrapToPi = false;        % 如需把相位限制到[-pi,pi]可设为true；否则保持原值

% 当目标口径小于源口径时：取源相位屏的**中心裁剪**并重采样；当更大时：超出部分以0相位外延
extrapVal = 0;           % 插值越界的填充值（0表示无相位）

%% ========= 读取相位屏 =========
% 兼容：1) 纯矩阵(每行很多列数字)；2) 三列(x,y,phi)散点
raw = readmatrix(inFile, 'FileType','text', 'CommentStyle',{'//','#'});
if isempty(raw)
    error('无法读取文件：%s', inFile);
end

isTriplet = (size(raw,2) == 3);  % 三列形式？
if isTriplet
    % --- 三列(x,y,phi) → 规整网格 ---
    x = raw(:,1);  y = raw(:,2);  p = raw(:,3);
    [xu,~,ix] = unique(x);  [yu,~,iy] = unique(y);  % 升序唯一
    Zsrc = accumarray([iy ix], p, [numel(yu) numel(xu)], @mean, NaN);
    % 去除全NaN的行列
    goodRow = ~all(isnan(Zsrc),2);  goodCol = ~all(isnan(Zsrc),1);
    Zsrc = Zsrc(goodRow, goodCol);
    xu = xu(goodCol);  yu = yu(goodRow);
    % 源坐标使用文件自带坐标；如果文件没有物理坐标而是索引，请把srcL_m改成真实口径并改用下面两行
    % xu = linspace(-srcL_m/2, srcL_m/2, size(Zsrc,2));
    % yu = linspace(-srcL_m/2, srcL_m/2, size(Zsrc,1));
else
    % --- 纯矩阵(二维网格的相位值) ---
    Zsrc = raw;
    % 去掉全NaN边缘（保险）
    Zsrc = Zsrc(~all(isnan(Zsrc),2), :);
    Zsrc = Zsrc(:, ~all(isnan(Zsrc),1));
    % 构造源物理坐标（假定口径srcL_m，为中心对称）
    Nx = size(Zsrc,2);  Ny = size(Zsrc,1);
    xu = linspace(-srcL_m/2, srcL_m/2, Nx);
    yu = linspace(-srcL_m/2, srcL_m/2, Ny);
end

% 可选相位包裹
if wrapToPi
    Zsrc = angle(exp(1j*Zsrc));
end

%% ========= 目标网格与重采样 =========
L_tgt = N_tgt * dx_tgt;                   % 目标口径
xt = linspace(-L_tgt/2, L_tgt/2, N_tgt);  % 目标x
yt = linspace(-L_tgt/2, L_tgt/2, N_tgt);  % 目标y
[Xt, Yt] = meshgrid(xt, yt);

% 源网格
[Xs, Ys] = meshgrid(xu, yu);

% 以中心对齐的物理坐标做二维插值（裁剪或外延）
phz = interp2(Xs, Ys, Zsrc, Xt, Yt, 'linear', extrapVal);
phz(~isfinite(phz)) = extrapVal;

%% ========= 可视化 =========
figure('Color','w'); 
imagesc(xu, yu, Zsrc); axis image; set(gca,'YDir','normal');
cb = colorbar; ylabel(cb,'Phase (rad)'); title('Source phase (raw)');

figure('Color','w');
imagesc(xt, yt, phz); axis image; set(gca,'YDir','normal');
cb2 = colorbar; ylabel(cb2,'Phase (rad)');
title(sprintf('Target phase (N=%d, \\Delta x=%.3g mm, L=%.1f mm)', ...
    N_tgt, dx_tgt*1e3, L_tgt*1e3));

if savePng
    exportgraphics(gcf, sprintf('phase_target_N%d_dx%gmm.png', N_tgt, dx_tgt*1e3), 'Resolution', 200);
end

%% ========= 保存为FSO主程序可直接使用的.mat =========
xg = Xt;   % 目标网格X（与FSO主程序meshgrid一致）
yg = Yt;   % 目标网格Y
dx = dx_tgt; 
N  = N_tgt;
L  = L_tgt;
save(outMat, 'phz','xg','yg','dx','N','L');

fprintf('完成：已将相位屏重采样为 N=%d, dx=%.3g mm（口径 L=%.1f mm），保存到：%s\n', ...
    N_tgt, dx_tgt*1e3, L_tgt*1e3, outMat);
