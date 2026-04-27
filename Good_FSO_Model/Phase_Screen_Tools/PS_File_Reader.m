%% view_phase_screen.m  显示相位屏并报告分辨率与最大值
% 支持:
%   - .txt / .dat :  自动判断二维矩阵(网格) 或 三列表 x y phase
%   - .mat        :  自动寻找二维相位矩阵(优先常见字段名)
% 说明:
%   - 对“二维矩阵”格式，很多 OptiSystem 导出行序与图像坐标相反，
%     可将 flipY_on_grid = true 以匹配常见显示方向。

clear; clc;

%% ===== 用户参数 =====
wrapToPi      = false;  % 显示时是否包裹到 [-pi,pi]
flipY_on_grid = true;   % 对“二维矩阵”格式是否做 flipud
flipX_on_grid = false;  % 如需左右翻转可置 true
filePath = '';          % 留空则弹窗选择文件

%% ===== 选择文件 =====
if isempty(filePath)
    [fn,fp] = uigetfile({'*.dat;*.txt;*.mat','Phase files (*.dat,*.txt,*.mat)'}, '选择相位屏文件');
    if isequal(fn,0), error('未选择文件。'); end
    filePath = fullfile(fp,fn);
end
[~, base, ext] = fileparts(filePath);
fprintf('Loading: %s\n', filePath);

%% ===== 读取数据 =====
Z = [];           % 相位矩阵 (rad)
fmt = '';         % 'grid' 或 '3col' 或 'mat'
x_axis = [];      % 若为三列表，使用文件自带坐标
y_axis = [];

switch lower(ext)
    case '.mat'
        S = load(filePath);
        % 优先尝试常见字段名
        cand = {'Z','phase','phz','Phase','TF','phaseScreen','phz_all','phase_matrix'};
        for k = 1:numel(cand)
            if isfield(S, cand{k})
                V = S.(cand{k});
                if isnumeric(V)
                    if ndims(V) == 2
                        Z = V; fmt = 'mat'; break;
                    elseif ndims(V) > 2
                        % 取第一张
                        Z = squeeze(V(:,:,1)); fmt = 'mat'; break;
                    end
                end
            end
        end
        % 若未命中，遍历挑一个元素最多的二维矩阵
        if isempty(Z)
            fns = fieldnames(S);
            bestN = 0;
            for i = 1:numel(fns)
                V = S.(fns{i});
                if isnumeric(V) && ndims(V) == 2
                    if numel(V) > bestN, bestN = numel(V); Z = V; fmt = 'mat'; end
                end
            end
        end
        if isempty(Z), error('MAT 文件中未找到二维相位矩阵。'); end

    otherwise % .txt / .dat
        T = readmatrix(filePath, 'FileType','text', 'CommentStyle',{'//','#'});
        % 去掉全 NaN 的行列（某些 ragged 文本会产生）
        if ~isempty(T)
            T(all(isnan(T),2),:) = [];
            T(:,all(isnan(T),1)) = [];
        end
        [NyT, NxT] = size(T);

        % 判别：三列表 (x y phase)
        is3col = (NxT == 3) && NyT > 3 && ...
                 (numel(unique(T(:,1))) > 2) && (numel(unique(T(:,2))) > 2);

        if is3col
            fmt = '3col';
            x = T(:,1); y = T(:,2); p = T(:,3);
            [xu, ~, ix] = unique(x);
            [yu, ~, iy] = unique(y);
            Z = accumarray([iy ix], p, [numel(yu) numel(xu)], @mean, NaN);
            % 保存原始坐标（用于轴刻度）
            x_axis = xu(:).';     % 1×Nx
            y_axis = yu(:);       % Ny×1
        else
            % 视为“二维矩阵网格”
            fmt = 'grid';
            Z = T;
            if flipY_on_grid, Z = flipud(Z); end
            if flipX_on_grid, Z = fliplr(Z); end
        end
end

%% ===== 基本统计 =====
Zfinite = Z(isfinite(Z));
Zmax = max(Zfinite(:));
Zmin = min(Zfinite(:));
[Ny, Nx] = size(Z);

fprintf('格式: %s | 分辨率: %d × %d (Ny × Nx)\n', fmt, Ny, Nx);
fprintf('相位最大值: %.6g rad | 最小值: %.6g rad\n', Zmax, Zmin);

%% ===== 可视化 =====
Zshow = Z;
if wrapToPi
    Zshow = angle(exp(1i*Z));
end

figure('Color','w','Name','Phase screen');
if strcmp(fmt,'3col')
    imagesc(x_axis, y_axis, Zshow);  % 使用原坐标
else
    imagesc(Zshow);  % 用像素索引
end
axis image; set(gca,'YDir','normal');
cb = colorbar; ylabel(cb, wrapToPi * "Phase (rad) wrapped[-\pi,\pi]" + ~wrapToPi * "Phase (rad)");
xlabel(strcmp(fmt,'3col') * "x (m)" + ~strcmp(fmt,'3col') * "pixel (x)");
ylabel(strcmp(fmt,'3col') * "y (m)" + ~strcmp(fmt,'3col') * "pixel (y)");
title(sprintf('Phase screen: %s', strrep(base,'_','\_')));

% 在标题下方打印一行信息
annotation('textbox',[0.15 0.01 0.7 0.05], 'String', ...
    sprintf('Resolution: %d×%d  |  max: %.6g rad  |  min: %.6g rad  |  format: %s', Ny, Nx, Zmax, Zmin, fmt), ...
    'EdgeColor','none','HorizontalAlignment','center','FontSize',9);
