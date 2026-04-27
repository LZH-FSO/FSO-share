function share_total = plot_LG_spectrum_relTotal_func(Uout, deltax, wvl)
% plot_LG_spectrum_relTotal.m (functionized)
% 返回：share_total = LG(0,0) 相对整幅场总能量(Etot) 的占比

% plot_LG_spectrum_relTotal.m
% 计算并绘制湍流/像差后光束的 LG(p,l) 空间模态谱（相对总功率 dB）
% 关键点：在 LG 基底中引入最佳曲率 R_ref；颜色以"相对总功率"计 dB，
% 只有无畸变时 (p,l)=(0,0) 才会显示 0 dB（红色）。

%% ---------- 配置 ----------
p_max  = 10;                 % 最大径向阶 p
l_max  = 5;                  % 最大 |l|
matFile = '';                % 若变量不在工作区，可指定 .mat：含 Uout, deltax, wvl
dbg_plot_metric = false;     % 设 true 可看曲率搜索曲线
floor_dB = -30;              % 颜色下限（dB）


%% ---------- 获取 Uout / deltax / wvl ----------
if ~exist('Uout','var') || ~exist('deltax','var') || ~exist('wvl','var')
    if ~isempty(matFile) && isfile(matFile)
        S = load(matFile,'Uout','deltax','wvl');
        Uout   = S.Uout;
        deltax = S.deltax;
        wvl    = S.wvl;
    else
        error('未找到 Uout/deltax/wvl。请先运行仿真，或设置 matFile 路径。');
    end
end

[Nx,Ny] = size(Uout);  assert(Nx==Ny,'Uout 必须为方阵');
N = Nx;  dx = deltax;  k = 2*pi/wvl;

x = (-N/2:N/2-1)*dx;
[X,Y] = meshgrid(x,x);
r2  = X.^2 + Y.^2;
r   = sqrt(r2);
phi = atan2(Y,X);
area = dx^2;
I    = abs(Uout).^2;

%% ================== 光斑居中处理（新增，仅此处新增） ==================
% 基于强度质心估计漂移量，并用频域相位斜坡实现亚像素平移（能量守恒）

Itot = sum(I(:)) + eps;
x_c = sum(sum(I .* X)) / Itot;   % meter
y_c = sum(sum(I .* Y)) / Itot;   % meter

nn = (-N/2:N/2-1);
deltaf = 1/(N*dx);
[fx, fy] = meshgrid(nn*deltaf, nn*deltaf);

F = fftshift(fft2(fftshift(Uout)));
phaseRamp = exp(+1i*2*pi*(fx*x_c + fy*y_c));   % 平移方向：把质心移回(0,0)
Uout = ifftshift(ifft2(ifftshift(F .* phaseRamp)));

% 更新强度（后续所有计算继续用原变量名 I / Uout，不改原逻辑）
I = abs(Uout).^2;
%% =====================================================================

%% ---------- 估计参考腰宽 w_ref（用二阶矩，避免失配） ----------
w_ref = sqrt( 2*sum(I(:).*r2(:)) / sum(I(:)) );   % 等效 w

%% ---------- 自动估计最佳曲率（无需 unwrap） ----------
% 思想：找 a 使 |sum( Uout .* exp(+j*a*r^2) * 权重 )| 最大
mask = I > 0.1*max(I(:));                % 只用中心区，稳健
W = zeros(size(I));  W(mask) = I(mask);
S = Uout .* sqrt(W);                     % 加权后的场

a_span = linspace(-3e4, 3e4, 241);       % a 的粗扫范围（rad/m^2）
metric = zeros(size(a_span));
for i = 1:numel(a_span)
    metric(i) = abs(sum(sum(S .* exp(1i*a_span(i)*r2))));
end
[~,i0] = max(metric);  a0 = a_span(i0);
obj = @(a) -abs(sum(sum(S .* exp(1i*a*r2))));
a_opt = fminsearch(obj, a0, optimset('Display','off'));
R_ref = k / (2*a_opt);                   % 估计的曲率半径（m）

if dbg_plot_metric
    figure; plot(a_span,metric); hold on; xline(a_opt,'r--'); grid on;
    xlabel('a (rad/m^2)'); ylabel('|sum|'); title('Curvature search metric');
end

%% ---------- LG 基底（含曲率 R_ref 的 z 面表达式） ----------
LGmode = @(r,phi,p,l,w,R) (1/w) .* ...
    sqrt(2*factorial(p)/(pi*factorial(p+abs(l)))) .* ...
    (sqrt(2)*r/w).^abs(l) .* exp(-r.^2/w.^2) .* ...
    genlaguerre(p,abs(l), 2*r.^2/w.^2) .* ...
    exp(1i*l*phi) .* exp(-1i*k*r.^2/(2*R));

%% ---------- 计算 (p,l) 展开系数 ----------
Ls = -l_max:l_max;   Ps = 0:p_max;
Pmat = zeros(numel(Ps), numel(Ls));

for ip = 1:numel(Ps)
    pOrder = Ps(ip);
    for il = 1:numel(Ls)
        lOrder = Ls(il);

        LG = LGmode(r, phi, pOrder, lOrder, w_ref, R_ref);

        % 单位能量归一化（提升数值正交性）
        normLG = sqrt(sum(abs(LG(:)).^2) * area) + eps;
        LG = LG / normLG;

        c = sum(sum(conj(LG) .* Uout)) * area;  % 直接在 Uout 上做内积
        Pmat(ip,il) = abs(c)^2;                 % 模态功率
    end
end

%% ---------- 相对"总功率"的 dB 标度（核心改动） ----------
Ptot_num = sum(Pmat(:)) + eps;              % 投影到当前 (p,l) 网格捕获的功率
LGdB = 10*log10(Pmat / Ptot_num);           % 每格功率 / 总功率
LGdB(LGdB < floor_dB) = floor_dB;

%% ---------- 可视化 ----------
figure('Color','w');
imagesc(Ls, Ps, LGdB);                      % 横轴 l，纵轴 p
set(gca,'YDir','normal'); axis image;
colormap(jet); caxis([floor_dB 0]);
cb = colorbar; ylabel(cb,'(dB rel. total)');  % 相对总功率
xlabel('l'); ylabel('p');
title('LG spectrum (relative to total power)');
hold on; contour(Ls, Ps, LGdB, [-3 -6 -10 -20], 'k:'); hold off;

%% ---------- 诊断信息 ----------
[~,idxMax] = max(Pmat(:));
[ipMax, ilMax] = ind2sub(size(Pmat), idxMax);
P00_dB = 10*log10( (Pmat(Ps==0, Ls==0)+eps) / Ptot_num );
captured = Ptot_num / (sum(I(:))*area);     % 被 (p,l) 网格捕获到的能量占比
fprintf('峰值模态：p=%d, l=%d；(0,0) 模态=%.2f dB（相对总功率）；捕获能量=%.2f%%\n', ...
    Ps(ipMax), Ls(ilMax), P00_dB, 100*captured);

%% ====== LG(0,0) 的功率与占比 ======
% 找到 (p,l) = (0,0) 在 Pmat 中的行列索引
ip0 = find(Ps==0, 1, 'first');
il0 = find(Ls==0, 1, 'first');

if isempty(ip0) || isempty(il0)
    error('当前 p_max / l_max 未包含 (p,l)=(0,0)。请增大 p_max 或 l_max。');
end

% LG(0,0) 的功率（注意：我们已把每个 LG 基归一到单位能量）
P00 = Pmat(ip0, il0);                % 绝对功率（与 |Uout|^2*area 一致的单位）

% 整幅场的总能量（积分 |Uout|^2）
Etot = sum(I(:)) * area;             % 总能量/总功率（同一平面的）

% 两种占比
share_captured = P00 / (Ptot_num + eps);    % 相对于"当前 (p,l) 栅格捕获的总功率"
share_total    = P00 / (Etot     + eps);    % 相对于"整幅场总能量（含未捕获部分）"

% dB 表示
P00_dB_rel_captured = 10*log10(share_captured + eps);   % dB rel. captured
P00_dB_rel_total    = 10*log10(share_total    + eps);   % dB rel. total

% 打印结果
fprintf('\n=== LG(0,0) 统计 ===\n');
fprintf('Power(LG00)          = %.6e (arb. units)\n', P00);
fprintf('Share vs. captured   = %6.2f %%   (%6.2f dB rel. captured)\n', ...
        100*share_captured, P00_dB_rel_captured);
fprintf('Share vs. total      = %6.2f %%   (%6.2f dB rel. total)\n', ...
        100*share_total,    P00_dB_rel_total);

% （可选）再回显：本次 (p,l) 网格一共捕获了整幅场的多少能量
captured_total = Ptot_num / (Etot + eps);
fprintf('Captured by (p,l) grid = %6.2f %% of total\n\n', 100*captured_total);
end