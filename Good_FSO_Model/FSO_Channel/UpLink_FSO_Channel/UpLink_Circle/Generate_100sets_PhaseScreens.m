%% Generate_100sets_PhaseScreens.m
% 循环生成 100 份（同一仰角参数、每份 15 张）的相位屏
clear; clc;

% 必须与函数内部 outDir 完全一致（用于搬运文件，避免覆盖）
baseOutDir = 'C:\Users\LI\Desktop\LEE\MatlabCoding\FSO\AAA_PhaseScreen\Good_FSO_Model\FSO_Channel\UpLink_FSO_Channel\UpLink_Circle\Uplink_Circle_Phase_Screens\70_angle_40mm×512';

nSet = 100;
nScreen = 15;

for s = 1:nSet
    fprintf('\n===== Generating set %d / %d =====\n', s, nSet);

    % 生成 15 张（写入 baseOutDir，文件名固定 _1~_15）
    UpLink_Phase_Screen_Generator_func();

    % 为本次生成创建独立子文件夹，避免下一次覆盖
    setDir = fullfile(baseOutDir, sprintf('set_%03d', s));
    if ~exist(setDir, 'dir')
        mkdir(setDir);
    end

    % 将 15 个文件搬运到子文件夹
    for n = 1:nScreen
        src = fullfile(baseOutDir, sprintf('Up_Link_Phase_Screen_20mm×512_%d.txt', n));
        dst = fullfile(setDir,     sprintf('Up_Link_Phase_Screen_20mm×512_%d.txt', n));

        if ~isfile(src)
            error('找不到生成文件：%s', src);
        end

        movefile(src, dst, 'f');
    end

    fprintf('Set %d saved to:\n  %s\n', s, setDir);
end

fprintf('\nDone. Generated %d sets under:\n  %s\n', nSet, baseOutDir);