%% gaussian_beam_turbulence_relations.m
% 关系互算（高斯束）：Cn2、Fried 参数 r0、Rytov 方差 sigma_R^2 与距离 L
% 假设：路径上 Cn2 均匀（工程近似），弱~中等湍流。
% Rytov 方差采用平面/球面波系数（η=1 或 0.5），并基于高斯束参数自动判别。

clear; clc;

%% ================= 用户区：配置与输入 =================
cfg.lambda   = 1550e-9;      % 波长 [m]
cfg.L        = 5000;         % 传播距离 [m]
cfg.airmass  = 1.0;          % 空气质量因子

% ---- 高斯束参数（两种方式二选一） ----
% 方式 A：发射面束宽 wTx（1/e^2）与曲率 RTx（腰/准直=Inf）
cfg.wTx = [] ; %0.004;              % [m]
cfg.RTx = [] ; %5.000210332464240e+03;               % [m]

% 方式 B：腰半径 w0 与“腰->发射面”距离 zTx（若用方式A，下面留空）
cfg.w0  = 0.004 ;
cfg.zTx = cfg.L ;

% ---- Rytov 计算中波型选择：'auto' | 'plane' | 'spherical'
cfg.waveType = 'auto';

% ---- 互算模式：'given_Cn2' | 'given_r0' | 'given_sigmaR2'
cfg.mode     = 'given_Cn2';

% 把对应的已知量填入，其他留空
cfg.Cn2      = 5.1e-17;           % [m^(-2/3)]
cfg.r0       = [];         % [m]
cfg.sigmaR2  = [];           % [-]

%% ================= 计算 =================
res = solve_gaussian_beam_relations(cfg);

%% ================= 打印结果 =================
fprintf('=== Inputs ===\n');
fprintf('lambda = %.4g m | L = %.2f m | airmass = %.2f\n', cfg.lambda, cfg.L, cfg.airmass);
if ~isempty(cfg.wTx)
    fprintf('Beam @Tx: wTx = %.4g m (1/e^2), RTx = %s m\n', cfg.wTx, num2str(cfg.RTx));
elseif ~isempty(cfg.w0)
    fprintf('Beam waist: w0 = %.4g m (1/e^2), zTx = %.4g m (waist->Tx)\n', cfg.w0, cfg.zTx);
else
    fprintf('Beam params not provided → Rytov uses plane/spherical per cfg.waveType only.\n');
end
fprintf('waveType used: %s\n', res.waveType_used);
if isfield(res,'mid') && ~isempty(res.mid) && ~isempty(res.mid.w)
    fprintf('Mid-path (z=L/2): w=%.4g m, R=%s m, Δφ=%.3f rad\n', ...
        res.mid.w, num2str(res.mid.R), res.mid.deltaPhi);
end
fprintf('mode: %s\n', cfg.mode);

fprintf('\n=== Results (uniform Cn^2) ===\n');
fprintf('Cn2      = %.3e  [m^(-2/3)]\n', res.Cn2);
fprintf('r0       = %.3f  [cm]\n', 100*res.r0);
fprintf('sigma_R^2 = %.3f  [-]\n', res.sigmaR2);
fprintf('Rytov regime hint: weak(<0.3) | moderate(0.3~1) | strong(>1)\n');



%% ================= 函数区 =================
function out = solve_gaussian_beam_relations(cfg)
    %--- 基本参数 ---
    lambda  = cfg.lambda;
    L       = cfg.L;
    airmass = cfg.airmass;
    k       = 2*pi/lambda;
    L_eff   = L * airmass;

    %--- 计算发射面 q0（若提供了高斯束参数） ---
    haveBeamA = isfield(cfg,'wTx') && ~isempty(cfg.wTx);
    haveBeamB = isfield(cfg,'w0')  && ~isempty(cfg.w0);
    q0 = []; infoMid = struct('w',[],'R',[],'deltaPhi',[]);

    if haveBeamA
        wTx = cfg.wTx; RTx = cfg.RTx;
        invq0 = (isinf(RTx)*0) + (~isinf(RTx))*(1/RTx) - 1i*lambda/(pi*wTx^2);
        q0 = 1/invq0;
    elseif haveBeamB
        w0 = cfg.w0; zTx = cfg.zTx;
        zR = pi*w0^2/lambda;         % Rayleigh length
        q_at_waist = 1i*zR;          % waist plane
        q0 = q_at_waist + zTx;       % to Tx plane
    end

    %--- 自动/手动选择 Rytov 波型系数 η ---
    if strcmpi(cfg.waveType,'auto') && ~isempty(q0)
        [w_mid, R_mid, deltaPhi] = beam_w_R_at_z(q0, lambda, L/2);
        % >>> 修复：用 if/else，而不是字符串相乘 <<<
        if deltaPhi < 0.1
            waveType_used = 'plane';
        else
            waveType_used = 'spherical';
        end
        infoMid.w = w_mid; infoMid.R = R_mid; infoMid.deltaPhi = deltaPhi;
    elseif any(strcmpi(cfg.waveType,{'plane','spherical'}))
        % 统一为 char，避免 string/char 混用
        if isstring(cfg.waveType), waveType_used = char(cfg.waveType); else, waveType_used = cfg.waveType; end
    else
        % 无束参数且 waveType='auto' 时，保守按球面波处理
        waveType_used = 'spherical';
    end

    % η 系数
    if strcmpi(waveType_used,'plane')
        eta = 1.0;
    else
        eta = 0.5;
    end

    %--- 互算 ---
    switch lower(cfg.mode)
        case 'given_cn2'
            Cn2 = mustpos(cfg.Cn2, 'Cn2');
            r0  = (0.423 * k^2 * Cn2 * L_eff)^(-3/5);
            sigmaR2 = eta * 1.23 * k^(7/6) * Cn2 * L_eff^(11/6);

        case 'given_r0'
            r0  = mustpos(cfg.r0, 'r0');
            Cn2 = r0^(-5/3) / (0.423 * k^2 * L_eff);
            sigmaR2 = eta * 1.23 * k^(7/6) * Cn2 * L_eff^(11/6);

        case 'given_sigmar2'
            sigmaR2 = mustpos(cfg.sigmaR2, 'sigmaR2');
            Cn2 = sigmaR2 / (eta * 1.23 * k^(7/6) * L_eff^(11/6));
            r0  = (0.423 * k^2 * Cn2 * L_eff)^(-3/5);

        otherwise
            error('cfg.mode 必须为 given_Cn2 / given_r0 / given_sigmaR2 之一。');
    end

    out = struct('Cn2',Cn2,'r0',r0,'sigmaR2',sigmaR2, ...
                 'k',k,'L_eff',L_eff,'eta',eta, ...
                 'waveType_used',waveType_used,'mid',infoMid);
end

function [w_z, R_z, deltaPhi] = beam_w_R_at_z(q0, lambda, z)
    % 从发射面复光束参数 q0 推进 z，返回该处束宽 w_z（1/e^2）、曲率 R_z 与离焦相位幅值 Δφ
    qz = q0 + z;            % 自由空间 [1 L;0 1]
    invq = 1/qz;
    R_z  = 1/real(invq);    % 可能为 Inf
    w_z  = sqrt(-lambda/(pi*imag(invq)));
    k = 2*pi/lambda;
    if isinf(R_z), deltaPhi = 0; else, deltaPhi = k*w_z^2/(2*abs(R_z)); end
end

function x = mustpos(x, name)
    if isempty(x) || ~isfinite(x) || x<=0
        error('%s 必须为正数。', name);
    end
end
