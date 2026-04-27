function [phz, r0] = Phase_TurbAlpha_Cn2(Cn2,wvl,N,deltax_PS,dz,L0,l0, varargin)
    p = inputParser;
    addParameter(p,'wave','plane');  % 'plane' or 'spherical'
    addParameter(p,'z',0);
    addParameter(p,'L',1);
    parse(p,varargin{:});
    wave = p.Results.wave; z = p.Results.z; L = p.Results.L;

    k  = 2*pi/wvl;
    df = 1/(N*deltax_PS);
    [Fx,Fy] = meshgrid((-N/2:N/2-1)*df);
    f2 = Fx.^2+Fy.^2;  f0 = 1/L0;  fm = 5.92/l0/(2*pi);

    wz = 1;
    if strcmpi(wave,'spherical')
        wz = max(0, 1 - z/L)^(5/3);
    end

    PSD_phi = 0.023 * k^2 * Cn2 * dz * wz ...
            .* exp(-(f2/fm^2)) ./ (f2 + f0^2).^(11/6);
    PSD_phi(N/2+1,N/2+1) = 0;

    W   = (randn(N)+1i*randn(N)) .* sqrt(PSD_phi) * df;
    phz = real(ifft2(fftshift(W))) * N^2;

    % 计算该层 r0（平面波近似，单层）：
    r0 = (0.423*k^2*Cn2*dz)^(-3/5);
end





