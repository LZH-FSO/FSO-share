%% === 用户仅需修改这一行：相位屏文件路径 ===
filePath = 'C:\Users\LI\Desktop\Phase_Sceen_VPI\PS_2.25km\TF10.txt';

doPlot = true;      % 是否绘图

%% 读取三列数据（支持 // 与 # 注释）
try
    data = readmatrix(filePath, 'FileType','text', 'CommentStyle',{'//','#'});
catch
    % 兼容旧版 MATLAB
    fid = fopen(filePath,'r');
    C = textscan(fid,'%f%f%f','CommentStyle',{'//','#'},'CollectOutput',true);
    fclose(fid);
    data = C{1};
end
if isempty(data) || size(data,2) < 3
    error('文件格式应为三列：x  y  phase(rad)。文件：%s', filePath);
end
x = data(:,1);  y = data(:,2);  p = data(:,3);

%% 统计唯一坐标 → 网格尺寸与像素间距
tol = 1e-12;                             % 数值容差（必要时可调大 1e-9 等）
xu  = uniquetol(x, tol);                 % 唯一 x（升序）
yu  = uniquetol(y, tol);                 % 唯一 y（升序）
Nx  = numel(xu);
Ny  = numel(yu);

dx = (Nx>1) * median(diff(sort(xu)));
dy = (Ny>1) * median(diff(sort(yu)));

isRect = (numel(x) == Nx*Ny);            % 行数是否等于 Nx*Ny（完整规则网格）

%% 打印结果
fprintf('文件: %s\n', filePath);
fprintf('Grid size : %d (y) × %d (x)\n', Ny, Nx);
fprintf('Pixel size: dx = %.6g m, dy = %.6g m\n', dx, dy);
fprintf('x-range   : [%.6g, %.6g] m\n', min(xu), max(xu));
fprintf('y-range   : [%.6g, %.6g] m\n', min(yu), max(yu));
fprintf('Row count : %d (expect %d) -> %s\n', numel(x), Nx*Ny, ...
        tern(isRect,'OK','可能缺失/重复样本'));

%% 可选：重建为规则栅格并绘图
if doPlot
    % 用索引重建规则网格（对无序/重复样本更稳健）
    [xu_sorted, ~, ix] = unique(x);      % 升序 x 及每行对应的列索引
    [yu_sorted, ~, iy] = unique(y);      % 升序 y 及每行对应的行索引
    Z = accumarray([iy ix], p, [numel(yu_sorted) numel(xu_sorted)], @mean, NaN);

    figure('Color','w');
    imagesc(xu_sorted, yu_sorted, Z);
    set(gca,'YDir','normal'); axis image;
    cb = colorbar; ylabel(cb,'Phase (rad)');
    xlabel('x (m)'); ylabel('y (m)');
    title(sprintf('Phase screen (rebinned): %d\\times%d', numel(yu_sorted), numel(xu_sorted)));
end

%% 小工具：三目字符串
function s = tern(cond,a,b), if cond, s=a; else, s=b; end, end
