% Tx_GaussianBeam_Maps.m
% 生成发射端高斯光束的光强与相位分布（含功率与曲率）

%clear; clc;

%% —— 数值与物理参数（与主程序一致）——
%wvl   = 1550e-9;          % 波长 [m]
%N     = 512;              % 网格点数
%deltax= 0.02e-3;             % 采样间隔 Δx [m]
%nn    = (-N/2:N/2-1);
[x, y]= deal(nn*deltax, nn*deltax);
[X, Y]= meshgrid(x, y);
%r2    = X.^2 + Y.^2;

%% —— 发射端高斯束参数（功率与曲率）——
%w0      = 4e-3;           % 腰宽(1/e^2 半径) [m]
%Dz      = 1000;           % 设定的传播距离，用于确定曲率 [m]
%zR      = pi*w0^2/wvl;    % 瑞利长度
%Rz      = Dz*(1+(zR/Dz)^2); % 波前曲率 R(z)；若需平面波前可设 Rz=Inf
%Ptx_dBm = 5;              % 发射功率 [dBm]
%Ptx     = 10^((Ptx_dBm-30)/10);       % [W]
E0      = Uin;   %sqrt( 2*Ptx/(pi*w0^2) );    % 使 ∫|E|^2 dA = Ptx
Ptx = P0 ;


k  = 2*pi/wvl;
if isinf(Rz)
    phaseTerm = 1;        % 平面波前
else
    phaseTerm = exp(-1i*k*r2/(2*Rz));
end

%% —— 复场、光强、相位 —— 
Utx  = E0 .* exp(-r2/w0^2) .* phaseTerm;
Itx0 = abs(Utx).^2;       % 物理光强 (W/m^2 的比例常数可省)
ph   = angle(Utx);        % 相位 (rad)

% 功率一致性检查（离散积分）
P_est = sum(Itx0,'all') * (deltax^2);
fprintf('Power check: target = %.3e W, numeric = %.3e W, err = %.2f%%\n', ...
        Ptx, P_est, 100*(P_est-Ptx)/Ptx);

% 为便于显示，归一化到峰值 1
Itx = Itx0 / max(Itx0(:));

%% —— 作图 —— 
figure('Color','w');
imagesc(x*1e3, y*1e3, Itx); axis image; set(gca,'YDir','normal');
xlabel('x (mm)'); ylabel('y (mm)');
title('Tx intensity |U|^2 (normalized)');
cb = colorbar; ylabel(cb,'a.u.');

figure('Color','w');
imagesc(x*1e3, y*1e3, ph); axis image; set(gca,'YDir','normal');
xlabel('x (mm)'); ylabel('y (mm)');
title('Tx phase \angle\{U\} (rad)');
cb = colorbar; ylabel(cb,'rad');

% 可选：中心截面
ix0 = N/2+1;
figure('Color','w');
plot(x*1e3, Itx(ix0,:),'LineWidth',1.2); grid on;
xlabel('x (mm)'); ylabel('Intensity (a.u.)');
title('Center-line intensity (y=0)');

figure('Color','w');
plot(x*1e3, ph(ix0,:),'LineWidth',1.2); grid on;
xlabel('x (mm)'); ylabel('Phase (rad)');
title('Center-line phase (y=0)');
