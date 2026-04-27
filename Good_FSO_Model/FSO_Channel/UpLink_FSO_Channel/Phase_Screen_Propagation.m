function U_out = Phase_Screen_Propagation(Dz, phaseFile, U_in)
%PHASE_SCREEN_PROPAGATION
%   U_out = Phase_Screen_Propagation(Dz, phaseFile, U_in)
%
% 功能：
%   输入复光场 U_in，先在真空中用角谱法传播 Dz/2，
%   然后施加相位屏 exp(1i*phz)，再传播 Dz/2，输出 U_out。
%
% 输入：
%   Dz        : 本段传播距离 [m]
%   phaseFile : 相位屏文件（包含路径+文件名），例如 fullfile(dir,'TF1_....txt')
%               若 phaseFile 为空 '' 或 []，则本段只做 Dz 的真空传播（不施加相位屏）
%   U_in      : 输入复光场 (N×N)
%
% 依赖（由主程序 UpLink_FSO_Channel 预先设置）：
%   全局结构体 FSO_SIM，字段：
%     .wvl, .deltax, .N, .deltaf, .fsq, .X, .Y
%
% 注意：
%   - 保持与你原代码一致的 FFT 归一化（deltax^2 与 (N*deltaf)^2）
%   - 相位屏文件读取后会按 (X,Y) 插值到仿真网格
%   - 内置缓存：同一个相位屏文件只读一次（加速多段/多trial复用）

    global FSO_SIM;

    % ---- sanity checks ----
    if isempty(FSO_SIM) || ~isstruct(FSO_SIM)
        error('FSO_SIM is not initialized. Run UpLink_FSO_Channel first.');
    end
    req = {'wvl','deltax','N','deltaf','fsq','X','Y'};
    for i = 1:numel(req)
        if ~isfield(FSO_SIM, req{i})
            error('FSO_SIM.%s is missing.', req{i});
        end
    end

    wvl    = FSO_SIM.wvl;
    deltax = FSO_SIM.deltax;
    N      = FSO_SIM.N;
    deltaf = FSO_SIM.deltaf;
    fsq    = FSO_SIM.fsq;

    % ---- your original propagator normalization ----
    prop_once = @(u,Q) ifftshift(ifft2(ifftshift( ...
        Q .* (fftshift(fft2(fftshift(u))) * deltax^2) ))) * (N*deltaf)^2;

    % ---- half-step kernel ----
    dz2 = Dz/2;
    Qh  = exp(-1i*pi*wvl*dz2*fsq);

    % ---- propagate Dz/2 ----
    g = prop_once(U_in, Qh);

    % ---- apply phase screen (optional) ----
    if ~isempty(phaseFile) && ~(isstring(phaseFile) && strlength(phaseFile)==0)
        phz = get_phase_from_file(phaseFile, FSO_SIM.X, FSO_SIM.Y);
        g = g .* exp(1i * phz);
    end

    % ---- propagate Dz/2 ----
    U_out = prop_once(g, Qh);
end

% ================= local helpers =================

function phz = get_phase_from_file(phaseFile, X, Y)
% 读取并插值到 (X,Y)，并对同一路径做缓存避免重复IO

    persistent phz_cache;
    if isempty(phz_cache)
        phz_cache = containers.Map('KeyType','char','ValueType','any');
    end

    key = char(phaseFile);
    if isKey(phz_cache, key)
        phz = phz_cache(key);
        return;
    end

    phz = read_tf_phase(key, X, Y);
    phz_cache(key) = phz;
end

function phz = read_tf_phase(fpath, X, Y)
% READ_TF_PHASE: read "x y phase(rad)" text with // or # comments, resample to (X,Y)

    data = readmatrix(fpath, 'FileType','text', 'CommentStyle',{'//','#'});
    if size(data,2) < 3
        error('File "%s" format error: expect 3 columns (x y phase).', fpath);
    end

    x = data(:,1);  y = data(:,2);  p = data(:,3);

    [xu,~,ix] = unique(x);
    [yu,~,iy] = unique(y);

    Z = accumarray([iy ix], p, [numel(yu) numel(xu)], @mean, NaN);

    phz = interp2(xu, yu, Z, X, Y, 'linear', 0);
    phz(~isfinite(phz)) = 0;
end
