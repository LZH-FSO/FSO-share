%% === 3-column (x y phase) -> 2D grid .dat (OptiSystem style) ===
% - 读取三列表相位屏（x y phase，支持 // 或 # 注释）
% - 栅格化为 Ny×Nx 的二维矩阵（y 行、x 列）
% - 画图并打印分辨率/步距/窗口/极值
% - 按 OptiSystem 习惯（首行是 y 最大）写出 .dat

clear; clc;

%% 选项
wrap_to_pi       = false;   % true: 写出/显示前把相位包裹到 [-pi,pi]
flip_for_optisys = true;    % true: 写文件前 flipud，使首行对应 y 最大
out_precision    = '%.9e';  % 输出精度

%% 选择输入文件
[fn, fp] = uigetfile({'*.txt;*.dat;*.csv','Phase screen (3-column)';'*.*','All files'}, ...
                     '请选择三列表相位屏文件');
if isequal(fn,0), error('已取消。'); end
inFile = fullfile(fp, fn);

%% 读取（忽略注释行）
fprintf('Loading: %s\n', inFile);
try
    data = readmatrix(inFile, 'FileType','text', 'CommentStyle',{'//','#'});
catch
    % 旧版 MATLAB 兜底
    fid = fopen(inFile,'r'); 
    C = textscan(fid,'%f%f%f','CommentStyle',{'//','#'},'CollectOutput',true);
    fclose(fid);
    data = C{1};
end
if size(data,2) < 3, error('文件不是 3 列 (x y phase) 格式。'); end
data = data(:,1:3);
data = data(all(isfinite(data),2),:);  % 去掉 NaN 行
x = data(:,1); y = data(:,2); p = data(:,3);

%% 栅格化到规则网格（x、y 升序）
[xu, ~, ix] = unique(x);          % Nx
[yu, ~, iy] = unique(y);          % Ny
Nx = numel(xu); Ny = numel(yu);

Z = accumarray([iy ix], p, [Ny Nx], @mean, NaN);   % 行=y，列=x

% 如有零星 NaN，用邻近插值补齐
if any(~isfinite(Z(:)))
    [Xg,Yg] = meshgrid(xu, yu);
    good = isfinite(Z);
    Z = griddata(Xg(good), Yg(good), Z(good), Xg, Yg, 'nearest');
end

% 可选：包裹相位
if wrap_to_pi
    Z = angle(exp(1i*Z));
end

%% 基本信息
if Nx>1, dx = median(diff(xu)); else, dx = NaN; end
if Ny>1, dy = median(diff(yu)); else, dy = NaN; end
zmin = min(Z(:)); zmax = max(Z(:));

fprintf('Grid size: Ny x Nx = %d x %d\n', Ny, Nx);
fprintf('Δx ≈ %.6g m, Δy ≈ %.6g m, window_x ≈ %.6g m, window_y ≈ %.6g m\n', ...
        dx, dy, (Nx-1)*dx, (Ny-1)*dy);
fprintf('Phase min/max: [%.6g, %.6g] rad\n', zmin, zmax);

%% 画图（y 轴向上）
figure('Color','w','Name','Phase screen');
imagesc(xu, yu, Z); axis image; set(gca,'YDir','normal');
cb = colorbar;
if wrap_to_pi
    ylabel(cb,'Phase (rad) wrapped [-\pi,\pi]');
else
    ylabel(cb,'Phase (rad)');
end
xlabel('x (m)'); ylabel('y (m)');
[~, base] = fileparts(inFile);
title(['Phase screen: ' base]);

%% 保存 .dat（行从 y 最大到 y 最小）
[pth, base] = fileparts(inFile);
outFile = fullfile(pth, [base '_grid.dat']);

Zwrite = Z;
if flip_for_optisys
    % OptiSystem 的图像首行位于上方 → 写前翻转
    Zwrite = flipud(Zwrite);
end

fid = fopen(outFile,'w');
if fid<0, error('无法写出文件：%s', outFile); end
fmt = [repmat([out_precision ' '],1,Nx-1) out_precision '\n'];
for r = 1:Ny
    fprintf(fid, fmt, Zwrite(r,:));
end
fclose(fid);

fprintf('Done. Wrote grid file: %s\n', outFile);
