% ---------- FSO channel with in-path phase screens (Angular Spectrum) ----------
clear; clc;

% ===== Global / scenario params (kept same names as yours) =====
global flag;
Lin = 1e-3; Lout = 100; isave = 2; flag = 'mvK';
deltax = 1e-3;                 % sample pitch [m]
wvl    = 1550e-9;              % wavelength [m]
Dz     = 1000;                 % total path length [m]
N      = 512;                  % grid size
RytovV = 1;                    % not used here, kept for logs
ntrial = 1;                    % #trials
nscreen = 1 + 1;               % = (#screens)+1  --> here: 1 screen
kpowV  = 22/6;                 % kept for your logs
Cn2    = 6e-17;                % for log/consistency

% I/O
if isave > 0
    saveDir = ['Saved/' date() '_' flag];
    [~,~,~] = mkdir(saveDir);
end

% ===== Precompute grids =====
k  = 2*pi/wvl;
nn = (-N/2:N/2-1);
[X, Y] = meshgrid(nn*deltax);                % space [m]
deltaf = 1/(N*deltax);                       % freq pitch [1/m]
[fx, fy] = meshgrid(nn*deltaf, nn*deltaf);
fsq = fx.^2 + fy.^2;

% helper: angular-spectrum single-step propagator with your normalization
prop_once = @(u,Q) ifftshift(ifft2(ifftshift( Q .* (fftshift(fft2(fftshift(u))) * deltax^2) ))) * (N*deltaf)^2;

for kpow = kpowV
    if isave > 0
        fout  = sprintf('%s/Output_%.1f.csv', saveDir, 6*kpow);
        ftype = 'w';
        fileID = fopen(fout, ftype);
        if (ftype == 'w')
            fprintf(fileID,'ntrial, N, Rytov, Cn2, n(I<1%%), n(%%), meanI, varI, 6*kpow\n');
        end
    end

    for Rytov = RytovV
        tic;

        % ------- phase screen placement / dz per hop -------
        Ns = nscreen - 1;                % #screens (here: 1)
        dz = Dz / (Ns + 1);              % equal spacing
        Qdz = exp(-1i*pi*wvl*dz*fsq);    % Fresnel (paraxial) angular-spectrum kernel

        % ------- containers -------
        phz_all = zeros(N, N, Ns);
        AsqS=0; varIS=0; meanIS=0; nIzS=0; nIzpS=0;

        % ------- per-trial loop -------
        if isave == 2
            fileID2 = fopen(sprintf('%s/Output_%.1f_%.1f.csv', saveDir, 6*kpow, Rytov), 'w');
            fprintf(fileID2,'itrial, Rytov, Cn2, n(I<1%%), n(%%), varI, 6*kpow\n');
        end

        for itrial = 1:ntrial
            % ===== Tx Gaussian beam with given power/waist/curvature =====
            r2 = X.^2 + Y.^2;
            w0 = 0.004;                                % beam waist [m]
            z0 = Dz;                                   % set for curvature calc (kept from your code)
            zR = pi*w0^2/wvl;                          % Rayleigh range
            Rz = z0*(1 + (zR/z0)^2);                   % wavefront curvature at z0
            % Power -> amplitude (keep your original formula)
            P0 = 3.16e-3;                              % 5 dBm
            I0 = 2*P0/(pi*w0^2);                       % peak intensity
            E0 = sqrt(I0);

            Uin = E0 * exp(-r2/w0^2) .* exp(-1i*k*r2/(2*Rz));   % complex field at Tx
            g0 = Uin;

            % ===== Load external phase screens (interpolated to this grid) =====
            phaseDir = 'C:\Users\LI\Desktop\LEE\MatlabCoding\FSO\AAA_PhaseScreen\LEEEEEE_3\Phase Screen';
            phz_lib = cell(1, Ns);
            for ii = 1:Ns
                fpath = fullfile(phaseDir, sprintf('TF%d_Turbulence Phase Mask data_1mm×512.txt', ii));
                phz_lib{ii} = read_tf_phase(fpath, X, Y);   % returns phz on (X,Y), rad
            end

            % ===== In-path propagation:  (dz -> screen -> dz -> ... -> dz) =====
            for idx = 1:Ns
                % 到第 idx 张屏
                g1 = prop_once(g0, Qdz);
                % 乘薄相位
                phz = phz_lib{idx};
                phz_all(:,:,idx) = phz;                 % record for plotting/saving
                g2 = g1 .* exp(1i*phz);
            end
            % 屏后到 Rx
            g3 = prop_once(g2, Qdz);
            Uout = g3;

            % ===== Measurements @ Rx =====
            Asq  = abs(Uout).^2;
            varI = var(Asq(:));
            meanI = mean(Asq(:));
            nIz = sum(Asq(:) < max(Asq(:))/100);
            nIzp = 100*nIz/(N*N);

            AsqS = AsqS + Asq;
            varIS = varIS + varI;
            meanIS = meanIS + meanI;
            nIzS = nIzS + nIz;
            nIzpS = nIzpS + nIzp;

            % 简要日志（r0 仅保留你原有接口以打印）
            [~, r0] = Phase_TurbAlpha_Cn2(Cn2, wvl, N, deltax, dz, Lout, Lin, 'wave','plane','z', dz, 'L', Dz);
            fprintf('Trial=%d, Rytov=%.1f, Cn2=%.1e, r0=%.2f, n(I<1%%Imax)=%d (%.2f%%), varI=%.3f\n', ...
                itrial, Rytov, Cn2, r0, nIz, nIzp, varI);
            if isave == 2
                fprintf(fileID2,'%d, %.1f, %.1e, %d, %.2f, %.2f, %.2f\n', ...
                    itrial, Rytov, Cn2, nIz, nIzp, varI, kpow*6);
            end
        end  % trials

        if isave == 2, fclose(fileID2); end

        % ===== Averages over trials (here ntrial=1) =====
        varI  = varIS/ntrial; meanI = meanIS/ntrial;
        nIz   = round(nIzS/ntrial); nIzp = nIzpS/ntrial;

        % ===== Rx plots =====
        p = angle(Uout);  % 注意：包含自由传播的二次相位 + 湍流屏相位的衍射贡献

        figure; imagesc(nn*deltax, nn*deltax, Asq);
        axis image; set(gca,'YDir','normal'); colormap(jet);
        cb = colorbar; ylabel(cb,'Intensity |E|^2 (a.u.)');
        title(sprintf('Rx Intensity, Cn^2=%.1e, Ns=%d, dz=%.1f m', Cn2, Ns, dz));

        figure; imagesc(nn*deltax, nn*deltax, p);
        axis image; set(gca,'YDir','normal'); colormap(hsv);
        colorbar; title('Rx Phase (rad)');

        fprintf('Trials=%d, [Rytov Cn2 r0]=[%.1f %.1e %.2f], n(I<1%%)=[%d, %.2f%%], I[mean=%.3f var=%.3f]\n', ...
            ntrial, Rytov, Cn2, r0, nIz, nIzp, meanI, varI);

        % ===== Save outputs =====
        if isave > 0
            fprintf(fileID,'%d, %d, %.1f, %.1e, %d, %.2f, %.2f, %.2f, %.2f\n', ...
                ntrial, N, Rytov, Cn2, nIz, nIzp, meanI, varI, kpow*6);
            fig1 = figure(1);
            saveas(fig1, sprintf('%s/Rx_Intensity_Rytov_%.1f_k%.1f.jpg', saveDir, Rytov, (kpow*6)), 'jpg');

            s1.Uout=Uout; s1.ntrial=ntrial; s1.Rytov=Rytov; s1.Cn2=Cn2;
            s1.nIz=nIz; s1.meanI=meanI; s1.varI=varI; s1.kpow=kpow; s1.dz=dz;
            save(sprintf('%s/Output_%.1f_%.1f.mat', saveDir, Rytov, (kpow*6)), '-struct', 's1');

            save(fullfile(saveDir,'phase_screens.mat'),'phz_all');
        end

        if isave > 1, fclose(fileID); end
        toc;
    end
end

% ====== helpers ======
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
