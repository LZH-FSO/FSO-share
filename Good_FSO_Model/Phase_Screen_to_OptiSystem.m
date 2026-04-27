%% convert_resampled_phase_txt_to_optisystem_dat.m
% 读取重采样后的三列表 TXT（x y phase[rad]，可带 // 或 # 注释）
% 按 OptiSystem 习惯：y 轴向下（翻转 y），并以 “y 为快轴” 写出 .dat
clear; clc;

%% --- 配置 ---
in_txt  = 'C:\Users\LI\Desktop\LEE\MatlabCoding\FSO\AAA_PhaseScreen\LEEEEEE_3\Phase Screen\TF1_Turbulence Phase Mask data_1mm×512';   % 你的重采样后 TXT（三列：x y phase）
out_dat = 'C:\Users\LI\Desktop\LEE\MatlabCoding\FSO\AAA_PhaseScreen\LEEEEEE_3\Phase Screen\Turbulence Phase Mask data_1mm×512.dat';   % 目标 .dat
wrap_to_pi = false;                          % 是否包裹到 [-pi,pi]（一般保持 false）

%% --- 读取 TXT（忽略 // 与 # 注释行）---
data = readmatrix(in_txt, 'FileType','text', 'CommentStyle',{'//','#'});
if size(data,2) < 3
    error('输入文件应为三列：x  y  phase(rad)。');
end
x = data(:,1);  y = data(:,2);  ph = data(:,3);

%% --- 栅格化到规则网格（行对应 y，列对应 x）---
[xu, ~, ix] = unique(x);            % 升序唯一 x
[yu, ~, iy] = unique(y);            % 升序唯一 y（数学坐标，向上为正）
Z = accumarray([iy ix], ph, [numel(yu) numel(xu)], @mean, NaN);

if wrap_to_pi
    Z = angle(exp(1i*Z));
end

%% --- 写出给 OptiSystem：翻转 y（向下为正），并以 y 为快轴 ---
yu_write = yu(end:-1:1);            % y 轴翻转
Z_write  = Z(end:-1:1, :);          % 相位矩阵随之翻转

fid = fopen(out_dat,'w');
assert(fid>0, '无法打开输出文件：%s', out_dat);

% 头部（与官方示例一致的注释风格，OptiSystem 会忽略以 // 或 # 开头的行）
fprintf(fid, '// SLM_PhaseTF\n');
fprintf(fid, '# x    y    Phase\n');
fprintf(fid, '# (m)  (m)  (rad)\n');

% 按 “y 为快轴（先扫 y，再换 x）” 顺序写出：
% 这与官方样例文件的行序相符，可避免读取后上下颠倒。
for ix = 1:numel(xu)
    for iy = 1:numel(yu_write)
        fprintf(fid, '%.9g %.9g %.9e\r\n', xu(ix), yu_write(iy), Z_write(iy, ix));
    end
end
fclose(fid);
fprintf('已写出：%s\n', out_dat);

%% --- 可视化自检 ---
% 图1：原始（数学坐标，y 向上）
figure('Color','w'); 
imagesc(xu, yu, Z); axis image; set(gca,'YDir','normal'); colormap(jet);
cb=colorbar; ylabel(cb,'Phase (rad)'); title('Target phase (resampled, y up)');

% 图2：写出给 OptiSystem 的内容（y 已翻转，等效于显示时 y 向下）
figure('Color','w'); 
imagesc(xu, yu_write, Z_write); axis image; set(gca,'YDir','normal'); colormap(jet);
cb=colorbar; ylabel(cb,'Phase (rad)'); title('Phase to be written to .dat (y flipped for OptiSystem)');

