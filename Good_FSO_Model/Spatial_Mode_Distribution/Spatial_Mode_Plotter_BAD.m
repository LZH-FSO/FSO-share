% ===== Spatial_Mode_Distribution_Printer_fix.m =====
% 能量守恒 + 与 (p,l) 一一对应 的 LG 模态谱（相对总能量 dB）

assert(exist('Uout','var')==1 && exist('deltax','var')==1 && exist('wvl','var')==1, ...
    '请先把 Uout, deltax, wvl 放到工作区。');


%Uout = U_vacuum;      %用真空传输后的原高斯光束对该空间模态分析脚本进行基础测试


% --- 基本网格 ---
[Nx,Ny] = size(Uout);  assert(Nx==Ny,'Uout 必须为方阵');  N = Nx;
dx = deltax;  k = 2*pi/wvl;
x = (-N/2:N/2-1)*dx;  [X,Y] = meshgrid(x,x);
r2 = X.^2 + Y.^2;  r = sqrt(r2);  phi = atan2(Y,X);


% ===== Beam recentering (remove beam wander) =====
I = abs(Uout).^2;

% 计算强度质心
Itot = sum(I(:)) + eps;
x_c = sum(sum(I .* X)) / Itot;   % meter
y_c = sum(sum(I .* Y)) / Itot;   % meter

% 构造频率网格
nn = (-N/2:N/2-1);
deltaf = 1/(N*deltax);
[fx, fy] = meshgrid(nn*deltaf, nn*deltaf);

% 频域平移（亚像素）
F = fftshift(fft2(fftshift(Uout)));
phaseRamp = exp(+1i*2*pi*(fx*x_c + fy*y_c));
F_shifted = F .* phaseRamp;
Uout_2 = ifftshift(ifft2(ifftshift(F_shifted)));

I_2  = abs(Uout_2).^2;



% --- 口径（建议开）---
useAperture = true;
if useAperture
    R_ap = 0.45*max(x);             % 可按需要调整
    apMask = double(r <= R_ap);
else
    apMask = ones(N);
end
U = Uout .* apMask;
u = U(:);                           % 向量化场
E_tot = norm(u)^2;                  % 总能量（比值不受 dx 常数因子影响）

% --- 估计 w_ref / R_ref（曲率用相关峰搜索）---
w_ref = sqrt( 2*sum(I(:).*r2(:)) / sum(I(:)) );
maskC = I > 0.1*max(I(:));  W = zeros(size(I));  W(maskC) = I(maskC);
S = Uout .* sqrt(W);
a_span = linspace(-3e4,3e4,241);
metric = arrayfun(@(a) abs(sum(sum(S .* exp(1i*a*r2)))), a_span);
[~,i0] = max(metric);  a0 = a_span(i0);
a_opt  = fminsearch(@(a)-abs(sum(sum(S.*exp(1i*a*r2)))), a0, optimset('Display','off'));
R_ref  = k/(2*a_opt);

% --- LG 基底 ---
p_max = 10; l_max = 5;
Ps = 0:p_max;  Ls = -l_max:l_max;
Pnum = numel(Ps); Lnum = numel(Ls); M = Pnum*Lnum;

% 兼容 genlaguerre / laguerreL
if exist('genlaguerre','file')
    Lfun = @(p,a,x) genlaguerre(p,a,x);
else
    Lfun = @(p,a,x) laguerreL(p,a,x);
end

LG_fun = @(r,phi,p,l,w,R) (1/w) .* ...
    sqrt(2*factorial(p)/(pi*factorial(p+abs(l)))) .* ...
    (sqrt(2)*r/w).^abs(l) .* exp(-r.^2/w.^2) .* ...
    Lfun(p,abs(l), 2*r.^2/w.^2) .* ...
    exp(1i*l*phi) .* exp(-1i*k*r.^2/(2*R));

B  = zeros(N*N, M);
col = 0;
for ip = 1:Pnum
    for il = 1:Lnum
        col = col + 1;
        LG = LG_fun(r, phi, Ps(ip), Ls(il), w_ref, R_ref) .* apMask;
        B(:,col) = LG(:);
    end
end

% --- Löwdin/Cholesky 正交化（与列标签对齐，能量守恒）---
G = B' * B;
lambda = 1e-8 * trace(G) / M;            % 轻微正则防病态
G = G + lambda * eye(M);

try
    L = chol(G,'lower');                  % G 正定优先
    Q = B / L.';                          % 正交基，列与 (p,l) 标签一一对应
catch
    [V,S] = eig((G+G')/2);                % 后备：对称本征分解
    s = real(diag(S));  s(s<0)=0;
    Gmhalf = V * diag(1./sqrt(s + eps)) * V';
    Q = B * Gmhalf;
end

% --- 投影并按 (p,l) 正确回填矩阵（关键：不要 reshape）---
c = Q' * u;                  % 一维系数，顺序与构建 B 的循环一致
pow_pl = abs(c).^2;          % 每个 (p,l) 的能量（可加，≤ E_tot）

pow_mat = zeros(Pnum, Lnum); % 正确映射：行 p，列 l
col = 0;
for ip = 1:Pnum
    for il = 1:Lnum
        col = col + 1;
        pow_mat(ip, il) = pow_pl(col);
    end
end

captured = sum(pow_mat(:)) / (E_tot + eps);    % ≤ 1（≤100%）
pow_rel_dB = 10*log10( pow_mat / (E_tot + eps) );
pow_rel_dB(pow_rel_dB < -30) = -30;

% --- 可视化 ---
figure('Color','w');
imagesc(Ls, Ps, pow_rel_dB);
set(gca,'YDir','normal'); axis image;
colormap(jet); caxis([-30 0]);
cb = colorbar; ylabel(cb,'(dB rel. total for proj)');
xlabel('l'); ylabel('p');
title('LG spectrum (relative to total power)');
hold on; contour(Ls, Ps, pow_rel_dB, [-3 -6 -10 -20], 'k:'); hold off;

% --- 诊断输出 ---
[maxv, idxMax] = max(pow_mat(:));
[ipMax, ilMax] = ind2sub(size(pow_mat), idxMax);
fprintf('峰值模态：p=%d, l=%d；峰值=%.2f dB（相对总能量）\n', Ps(ipMax), Ls(ilMax), 10*log10(maxv/(E_tot+eps)));
fprintf('Captured by (p,l) span = %.2f %% of total\n', 100*captured);

ip0 = find(Ps==0,1); il0 = find(Ls==0,1);
LG00_share = 100 * pow_mat(ip0,il0) / (E_tot + eps);
fprintf('LG(0,0) vs total = %.2f %%\n', LG00_share);
