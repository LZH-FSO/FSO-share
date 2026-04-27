%% ======================= LG coupling-efficiency spectrum (Version 2) =======================
% Output: eta_mat(p,l) = |<LG_pl, u>|^2 / ||u||^2  (interpretable coupling efficiency)
% Note: because aperture makes modes non-orthogonal, sum(eta_mat(:)) may exceed 1 (this is expected).

assert(exist('Uout','var')==1 && exist('deltax','var')==1 && exist('wvl','var')==1, ...
    '请先把 Uout, deltax, wvl 放到工作区。');

% --- 基本网格 ---
[Nx,Ny] = size(Uout);  assert(Nx==Ny,'Uout 必须为方阵');  N = Nx;
dx = deltax;  k = 2*pi/wvl;
x = (-N/2:N/2-1)*dx;  [X,Y] = meshgrid(x,x);
r2 = X.^2 + Y.^2;  r = sqrt(r2);  phi = atan2(Y,X);

% --- 频率网格（角谱法用） ---
nn = (-N/2:N/2-1);
deltaf = 1/(N*dx);
[fx, fy] = meshgrid(nn*deltaf, nn*deltaf);
fsq = fx.^2 + fy.^2;

% --- 口径（建议开）---
useAperture = true;
if useAperture
    R_ap = 0.45*max(x);             % 可按需要调整
    apMask = double(r <= R_ap);
else
    apMask = ones(N);
end

% ======================= 1) Beam recentering (remove beam wander) =======================
% 你现在的符号在你的数据上是"有效的"（你打印 centroid after 已接近 0）
I = abs(Uout).^2;
Itot = sum(I(:)) + eps;
x_c = sum(sum(I .* X)) / Itot;   % meter
y_c = sum(sum(I .* Y)) / Itot;   % meter

F = fftshift(fft2(fftshift(Uout)));
phaseRamp = exp(+1i*2*pi*(fx*x_c + fy*y_c));
Uout_c = ifftshift(ifft2(ifftshift(F .* phaseRamp)));

% 被分析的场（同口径）
U = Uout_c .* apMask;
u = U(:);
E_tot = norm(u)^2;

% ======================= 2) Build vacuum reference from Tx Gaussian + distance =======================
% --- Tx Gaussian beam (keep your original beam definition) ---
w0 = 0.5;                                % beam waist [m]
Dz_total_for_curv = Inf;                 % 仅用于你原来的曲率项示例
z0 = Dz_total_for_curv;
zR = pi*w0^2/wvl;
Rz = z0*(1 + (zR/z0)^2);

P0 = 5.4;
I0 = 2*P0/(pi*w0^2);
E0 = sqrt(I0);

Uin = E0 * exp(-r2/w0^2) .* exp(-1i*k*r2/(2*Rz));

% --- Vacuum propagation to 600 km (Angular Spectrum, same normalization style) ---
Dz_vac = 600e3;
Qvac = exp(-1i*pi*wvl*Dz_vac*fsq);

prop_once = @(uu,Q) ifftshift(ifft2(ifftshift( Q .* (fftshift(fft2(fftshift(uu))) * dx^2) ))) * (N*deltaf)^2;

Uref_vac = prop_once(Uin, Qvac);
Uref_vac = Uref_vac .* apMask;           % 与分析一致：同口径
qref = Uref_vac(:);  qref = qref/(norm(qref)+eps);

% --- Use theory for w(z), |R(z)|, and pick the correct SIGN of R by matching Uref_vac ---
w_ref = w0 * sqrt(1 + (Dz_vac/zR)^2);     % no estimation
Rmag  = Dz_vac * (1 + (zR/Dz_vac)^2);     % no estimation

% ======================= 3) LG basis (same functional form as your original) =======================
p_max = 10; l_max = 5;
Ps = 0:p_max;  Ls = -l_max:l_max;
Pnum = numel(Ps); Lnum = numel(Ls);

% 兼容 genlaguerre / laguerreL
if exist('genlaguerre','file')
    Lfun = @(p,a,x) genlaguerre(p,a,x);
else
    Lfun = @(p,a,x) laguerreL(p,a,x);
end

LG_fun = @(rr,pp,p,l,w,R) (1/w) .* ...
    sqrt(2*factorial(p)/(pi*factorial(p+abs(l)))) .* ...
    (sqrt(2)*rr/w).^abs(l) .* exp(-rr.^2/w.^2) .* ...
    Lfun(p,abs(l), 2*rr.^2/w.^2) .* ...
    exp(1i*l*pp) .* exp(-1i*k*rr.^2/(2*R));

% --- pick sign of R by overlap with vacuum reference (LG00 vs Uref_vac) ---
LG00_pos = (LG_fun(r, phi, 0, 0, w_ref, +Rmag) .* apMask);  q00p = LG00_pos(:); q00p = q00p/(norm(q00p)+eps);
LG00_neg = (LG_fun(r, phi, 0, 0, w_ref, -Rmag) .* apMask);  q00n = LG00_neg(:); q00n = q00n/(norm(q00n)+eps);

ov_p = abs(q00p' * qref);
ov_n = abs(q00n' * qref);

if ov_p >= ov_n
    R_ref = +Rmag;
else
    R_ref = -Rmag;
end

% ======================= 4) Coupling-efficiency spectrum (interpretable) =======================
eta_mat = zeros(Pnum, Lnum);   % eta(p,l) = |<LG_pl,u>|^2 / ||u||^2

for ip = 1:Pnum
    for il = 1:Lnum
        p = Ps(ip);  l = Ls(il);

        LG = LG_fun(r, phi, p, l, w_ref, R_ref) .* apMask;
        q = LG(:);
        q = q / (norm(q) + eps);          % unit-norm mode inside aperture

        c = q' * u;                       % overlap (discrete inner product)
        eta_mat(ip, il) = (abs(c)^2) / (E_tot + eps);
    end
end

eta_dB = 10*log10(eta_mat + eps);
eta_dB(eta_dB < -30) = -30;

% ======================= 5) Visualization =======================
figure('Color','w');
imagesc(Ls, Ps, eta_dB);
set(gca,'YDir','normal'); axis image;
colormap(jet); caxis([-30 0]);
cb = colorbar; ylabel(cb,'(dB rel. total power)');
xlabel('l'); ylabel('p');
title('LG coupling-efficiency spectrum (relative to total power)');
hold on; contour(Ls, Ps, eta_dB, [-3 -6 -10 -20], 'k:'); hold off;

% ======================= 6) Diagnostics =======================
[maxv, idxMax] = max(eta_mat(:));
[ipMax, ilMax] = ind2sub(size(eta_mat), idxMax);

fprintf('centroid before = (%.4g, %.4g) m\n', x_c, y_c);

I2 = abs(Uout_c).^2; It2 = sum(I2(:))+eps;
fprintf('centroid after  = (%.4g, %.4g) m\n', sum(sum(I2.*X))/It2, sum(sum(I2.*Y))/It2);

fprintf('w_ref = %.3g m,  R_ref = %.3g m  (sign chosen by vacuum overlap)\n', w_ref, R_ref);
fprintf('peak eta: p=%d, l=%d ; %.2f dB rel total\n', Ps(ipMax), Ls(ilMax), 10*log10(maxv+eps));

ip0 = find(Ps==0,1); il0 = find(Ls==0,1);
fprintf('LG(0,0) coupling = %.2f %% of total\n', 100*eta_mat(ip0,il0));

sum_eta = sum(eta_mat(:));
fprintf('sum of eta over truncated set = %.2f (can exceed 1 due to non-orthogonality under aperture)\n', sum_eta);