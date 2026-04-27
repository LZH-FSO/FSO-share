%% Run_Uplink_90deg_100times.m  (SCRIPT VERSION)
% 循环读取 90° 仰角 set_001 ~ set_100 的相位屏，做 100 次上行链路仿真，
% 输出每次的高斯模态占比（LG(0,0) vs total）

clear; clc;

baseDir = 'C:\Users\LI\Desktop\LEE\MatlabCoding\FSO\AAA_PhaseScreen\Good_FSO_Model\FSO_Channel\UpLink_FSO_Channel\UpLink_Circle\Uplink_Circle_Phase_Screens\70_angle_40mm×512';

nSet = 100;
gaussian_list = zeros(nSet,1);

% 关闭图窗可见性，避免 100 次弹窗（不改动原函数内部绘图代码）
oldVis = get(0,'DefaultFigureVisible');
set(0,'DefaultFigureVisible','off');

for s = 1:nSet
    setDir = fullfile(baseDir, sprintf('set_%03d', s));

    % --- 1) 上行链路仿真：读本次 set 的 15 张相位屏 ---
    [Uout, deltax, wvl] = UpLink_FSO_Channel_func(setDir);

    % --- 2) LG 模态分析：取 LG(0,0) vs total 的占比 ---
    % 用 evalc 吃掉原脚本的 fprintf 输出，最终只输出你要的列表
    [~, share_total] = evalc('plot_LG_spectrum_relTotal_func(Uout, deltax, wvl)');

    gaussian_list(s) = 100 * share_total;

    % （可选）释放大变量，避免内存逐步增大
    clear Uout;
end

% 恢复图窗可见性
set(0,'DefaultFigureVisible',oldVis);

% --- 按你指定格式输出 ---
for s = 1:nSet
    fprintf('%d.   %.6f%%\n', s, gaussian_list(s));
end


