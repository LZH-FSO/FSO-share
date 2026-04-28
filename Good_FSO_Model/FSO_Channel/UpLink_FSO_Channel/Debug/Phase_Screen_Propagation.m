function U_out = Phase_Screen_Propagation(Dz, phaseFile, U_in)
%PHASE_SCREEN_PROPAGATION Split-step propagation through one thin phase screen.
%   U_out = Phase_Screen_Propagation(Dz, phaseFile, U_in)
%
%   The field propagates Dz/2 in vacuum, receives exp(1i*phase), then
%   propagates Dz/2 again. Long vacuum distances are automatically split
%   into shorter angular-spectrum steps to reduce transfer-function sampling
%   aliasing on the fixed grid.

    global FSO_SIM;

    if isempty(FSO_SIM) || ~isstruct(FSO_SIM)
        error('FSO_SIM is not initialized. Run Uplink_FSO_Channel first.');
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

    if ~isequal(size(U_in), [N N])
        error('U_in must be %d x %d, but got %d x %d.', N, N, size(U_in,1), size(U_in,2));
    end

    if isfield(FSO_SIM, 'maxPropStep') && ~isempty(FSO_SIM.maxPropStep)
        maxPropStep = FSO_SIM.maxPropStep;
    else
        maxPropStep = 0.5 * N * deltax^2 / wvl;
    end
    if ~isfinite(maxPropStep) || maxPropStep <= 0
        error('FSO_SIM.maxPropStep must be a positive finite distance.');
    end

    prop_once = @(u,Q) ifftshift(ifft2(ifftshift( ...
        Q .* (fftshift(fft2(fftshift(u))) * deltax^2) ))) * (N*deltaf)^2;

    g = propagate_free_space(U_in, Dz/2, maxPropStep, prop_once, wvl, fsq);

    if has_phase_file(phaseFile)
        phz = get_phase_from_file(phaseFile, FSO_SIM.X, FSO_SIM.Y);
        if ~isequal(size(phz), size(g))
            error('Phase screen size %s does not match field size %s.', mat2str(size(phz)), mat2str(size(g)));
        end
        g = g .* exp(1i * phz);
    end

    U_out = propagate_free_space(g, Dz/2, maxPropStep, prop_once, wvl, fsq);
end

function tf = has_phase_file(phaseFile)
    tf = ~(isempty(phaseFile) || ...
        (isstring(phaseFile) && strlength(phaseFile) == 0) || ...
        (ischar(phaseFile) && isempty(strtrim(phaseFile))));
end

function u = propagate_free_space(u, z, maxPropStep, prop_once, wvl, fsq)
    if z == 0
        return;
    end

    nStep = max(1, ceil(abs(z) / maxPropStep));
    dz = z / nStep;
    Q = exp(-1i*pi*wvl*dz*fsq);

    for iStep = 1:nStep
        u = prop_once(u, Q);
    end
end

function phz = get_phase_from_file(phaseFile, X, Y)
    persistent phz_cache;
    if isempty(phz_cache)
        phz_cache = containers.Map('KeyType','char','ValueType','any');
    end

    key = char(phaseFile);
    info = dir(key);
    if isempty(info)
        error('Phase screen file not found: %s', key);
    end

    cacheKey = sprintf('%s|%.17g|%d', key, info.datenum, info.bytes);
    if isKey(phz_cache, cacheKey)
        phz = phz_cache(cacheKey);
        return;
    end

    phz = read_tf_phase(key, X, Y);
    phz_cache(cacheKey) = phz;
end

function phz = read_tf_phase(fpath, X, Y)
    data = readmatrix(fpath, 'FileType','text', 'CommentStyle',{'//','#'});
    if size(data,2) < 3
        error('File "%s" format error: expect 3 columns (x y phase).', fpath);
    end

    x = data(:,1);
    y = data(:,2);
    p = data(:,3);

    [xu,~,ix] = unique(x);
    [yu,~,iy] = unique(y);
    Z = accumarray([iy ix], p, [numel(yu) numel(xu)], @mean, NaN);

    phz = interp2(xu, yu, Z, X, Y, 'linear', 0);
    phz(~isfinite(phz)) = 0;
end
