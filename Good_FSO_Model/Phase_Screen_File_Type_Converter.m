%% convert_matrixTF_to_tripletTF.m
% 把仅含相位矩阵的相位屏文件（无 x/y 列）转换为三列表(x y phase)文本，
% 以便后续用你现有的“重采样脚本”直接读取处理。
clear; clc;

%% ===== 用户配置 =====
% ① 输入：矩阵型相位屏（每行若干浮点数，空格/Tab 分隔；可为 .dat/.txt）
inFile_mat = 'C:\Users\LI\Desktop\LEE\MatlabCoding\FSO\AAA_PhaseScreen\LEEEEEE_3\Phase Screen\Turbulence Phase Mask data.txt';

% ② 输出：三列表 (x  y  phase) 文本（与你现有重采样脚本期望的格式一致）
outFile_txt = 'C:\Users\LI\Desktop\LEE\MatlabCoding\FSO\AAA_PhaseScreen\LEEEEEE_3\Phase Screen\Turbulence Phase Mask data333.txt';

% ③ 源栅格参数（必须给出 Δx；若只知道窗口宽度 W 也可填 W/N）
deltax_src = 2e-3;   % 源相位屏的网格间距 Δx（米），请按实际修改
roiCenter  = [0, 0];   % 坐标中心（米），一般为 [0,0]

% ④ 方向校正（很多 VPI/OptiSystem 矩阵首行对应图像“上方”，
%    为了与你之前的三列表坐标系一致（y 从小到大、imagesc+YDir normal），
%    通常需要上下翻转：flipY = true）
flipY = true;          % 是否对相位矩阵做上下翻转
flipX = false;         % 如发现左右镜像可把这里设为 true

% ⑤ 可视化
doPreview = true;

%% ===== 读入矩阵型相位屏 =====
% 尝试用 readmatrix 直接读为数值矩阵；若文件中有非规则字符会自动转 NaN
Z = readmatrix(inFile_mat, 'FileType', 'text');
% 去掉全 NaN 行/列（防止文件尾部有空列/空行）
Z = Z(~all(isnan(Z),2), :);
Z = Z(:, ~all(isnan(Z),1));
% NaN 用邻域线性插值/边界外推补齐（罕见情况）
if any(isnan(Z(:)))
    Z = fillmissing(Z,'linear',2,'EndValues','nearest');
    Z = fillmissing(Z,'linear',1,'EndValues','nearest');
end

[Ny, Nx] = size(Z);
assert(Nx>=2 && Ny>=2, '读入的相位矩阵尺寸异常。');

% 方向修正
if flipY, Z = flipud(Z); end
if flipX, Z = fliplr(Z); end

% 源窗口与坐标（为了与你现有脚本一致，采用 W = N*Δx 的定义）
W  = Nx * deltax_src;         % 假设方阵，Nx≈Ny；若不是方阵也可分别用 Nx/Ny
x0 = roiCenter(1);  y0 = roiCenter(2);
xs = linspace(x0 - W/2, x0 + W/2, Nx);
ys = linspace(y0 - W/2, y0 + W/2, Ny);
[Xs, Ys] = meshgrid(xs, ys);  % 注意行→y，列→x

%% ===== 预览（可选）=====
if doPreview
    figure('Color','w'); 
    imagesc(xs, ys, Z); axis image; set(gca,'YDir','normal');
    cb=colorbar; ylabel(cb,'Phase (rad)');
    title(sprintf('Source matrix → oriented (Ny=%d, Nx=%d, \\Deltax=%.3g mm)', ...
        Ny, Nx, 1e3*deltax_src));
end

%% ===== 写出三列表 (x y phase) =====
fid = fopen(outFile_txt, 'w');
fprintf(fid, '// Converted from matrix TF by MATLAB\n');
fprintf(fid, '// Source Ny=%d, Nx=%d, deltax=%.9g m, window=%.9g m\n', Ny, Nx, deltax_src, W);
fprintf(fid, '# x (m)\t y (m)\t phase (rad)\n');
for j = 1:Ny        % y 从小到大（与 imagesc + YDir normal 一致）
    for i = 1:Nx    % x 从小到大
        fprintf(fid, '%.9e\t%.9e\t%.9e\n', Xs(j,i), Ys(j,i), Z(j,i));
    end
end
fclose(fid);

fprintf('Done. Wrote triplet TF to:\n  %s\n', outFile_txt);
