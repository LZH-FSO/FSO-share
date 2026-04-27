%% cn2_profile_hv57_and_layers.m
% 计算 HV5/7 大气折射率结构常数 Cn^2(h) 并用分层阶梯近似“相位屏”表示

clear; clc;

%% --------- 模型与高度网格 ----------
lambda  = 1550e-9;         %#ok<NASGU> % 仅示例，脚本未直接用到
A0      = 1.7e-14;                   % 地面项 A (m^(-2/3))
V       = 21;                        % 高空气流速度 (m/s)
h_max   = 25e3;                      % 最大高度 (m)
dh      = 10;                        % 连续曲线计算的高度采样步长 (m)

h  = (0:dh:h_max).';                 % 高度向量 (m)
Cn2 = hv57_cn2(h, A0, V);            % 连续 HV5/7 曲线

%% --------- 相位屏“分层”设置（可按需要自定义层边界） ----------
% 下面给出一组常用的层边界（m），覆盖 0~25 km；可按需要增删
layer_edges = [ ...
      0,   100,   300,   500, ...
   1e3,  2e3,  3e3,  5e3,  7e3, ...
  10e3, 12e3, 15e3, 18e3, 22e3, 25e3];

% —— 计算每层平均 Cn^2（保持 ∫Cn^2 dh 不变）——
nL = numel(layer_edges)-1;
Cn2_layer   = zeros(nL,1);
h_layer_mid = zeros(nL,1);
dhi         = zeros(nL,1);
Wi          = zeros(nL,1);   % 每层权重 Wi = ∫layer Cn^2(h) dh

for i = 1:nL
    h1 = layer_edges(i);  h2 = layer_edges(i+1);
    mask = (h>=h1 & h<=h2);
    % 用梯形积分求 ∫ Cn^2 dh，并取平均
    Wi(i)        = trapz(h(mask), Cn2(mask));
    dhi(i)       = h2 - h1;
    Cn2_layer(i) = Wi(i) / max(dhi(i),eps);
    h_layer_mid(i) = 0.5*(h1+h2);
end

% —— 生成“阶梯曲线”用于可视化 —— 
Cn2_step = zeros(size(h));
for i = 1:nL
    Cn2_step(h>=layer_edges(i) & h<layer_edges(i+1)) = Cn2_layer(i);
end
Cn2_step(h==layer_edges(end)) = Cn2_layer(end); % 右端点

% 总强度对比（应非常接近）
Itot_cont = trapz(h, Cn2);
Itot_step = sum(Wi);
fprintf('∫ Cn^2 dh（连续） = %.3e  |  （阶梯） = %.3e  |  比例= %.4f\n', ...
        Itot_cont, Itot_step, Itot_step/Itot_cont);

%% --------- 绘图：HV5/7 vs 分层阶梯 ----------
figure('Color','w');
semilogy(h, Cn2, 'LineWidth',1.6, 'Color',[0 0.6 0]); hold on;
stairs(layer_edges, [Cn2_layer; Cn2_layer(end)], ...
       'LineWidth',1.4, 'Color',[0 0.6 0], 'LineStyle','-'); 
grid on; box on;
xlabel('Altitude h (m)'); ylabel('C_n^2 (m^{-2/3})');
legend('Hufnagel-Valley 5/7', 'Phase screens (layer-avg)', ...
       'Location','southwest');
title('Cn^2 profile: HV5/7 and its phase-screen discretization');

%% --------- 输出：每层参数表（便于仿真） ----------
T = table((1:nL).', layer_edges(1:end-1).', layer_edges(2:end).', ...
          h_layer_mid, dhi, Cn2_layer, Wi, ...
    'VariableNames',{'Layer','h_low_m','h_high_m','h_mid_m','Delta_h_m','Cn2_avg','Weight_int'});
disp('Phase-screen layers (HV5/7 layer-averaged):');
disp(T);

% （可选）若你的仿真需要把每层的“等效 Cn^2 * Δz”作为屏权重，直接用 Wi；
% 若需要屏间距等，可再结合几何分布给出每块屏的位置。

%% --------- 函数：HV5/7 模型 ----------
function C = hv57_cn2(h, A, V)
% Hufnagel–Valley 5/7 模型
% 输入:
%   h : 高度 (m)
%   A : 地面项常数，典型 1.7e-14 (m^{-2/3})
%   V : 高空气流速度，典型 21 (m/s)
% 输出:
%   C : Cn^2(h) (m^{-2/3})
%
% 公式（h 以 m 计）：
% Cn^2(h) = 0.00594*(V/27)^2 * (10^-5*h)^(10) * exp(-h/1000) ...
%           + 2.7e-16 * exp(-h/1500) ...
%           + A * exp(-h/100);

    h = double(h(:));
    C = 0.00594*(V/27).^2 .* (1e-5*h).^10 .* exp(-h/1000) ...
        + 2.7e-16 .* exp(-h/1500) ...
        + A .* exp(-h/100);
end
