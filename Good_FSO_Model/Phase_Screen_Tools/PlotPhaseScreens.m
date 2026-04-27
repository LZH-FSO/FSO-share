%function PlotPhaseScreens(saveDir)


%if nargin < 1
%    error('Please provide the directory where phase_screens.mat is saved.');
%end

f = fullfile(saveDir, 'phz');
if ~exist(f, 'file')
    error('Cannot find %s', f);
end

S = load(f); % Expecting variable phz_all
phz_all = S.phz_all;

nscreen = size(phz_all, 3 );
for idx = 1:nscreen
    figure;
    imagesc(phz_all(:, :, idx));
    axis image; colorbar;
    title(sprintf('Phase Screen %d', idx));
end
%end


