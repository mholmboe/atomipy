%% average_two_pmf.m
% Import PMF .xvg files (columns: X, PMF -- no error bars) from m
% subdirectories. Each subdirectory holds TWO profiles of the same PMF:
%   profile1.xvg  -- NEGATIVE X values -> mirrored (X*-1) onto positive X
%   profile2.xvg  -- positive X values
% Both profiles are interpolated onto a common uniform grid on
% [0.6, 3.5] with step 0.00681, aligned to a common reference, and
% averaged. The uncertainty is computed from the scatter across the
% 2*m replicate curves (SE of the mean + Student-t 95% CI).
%
% Requires import_xvg.m on the MATLAB path:
%   https://github.com/mholmboe/import_plot_xvg
%
% Output: pmf_combined.dat  [X  mean_PMF  SE  lo95  hi95]
%         and a plot with the 95% CI band.

clear; clc;

%% ---- USER SETTINGS ------------------------------------------------------
% Find the simulation subfolders by glob. dir() returns a struct array;
% each match is folders(i).name, with its parent in folders(i).folder.
folderglob = 'kAng*';     % edit path/pattern to match your directories

xvgname1 = 'profile1.xvg';   % PMF with negative X (mirrored) in each folder
xvgname2 = 'profile2.xvg';   % PMF with positive X in each folder

% Common uniform grid: both profiles are interpolated onto this range
minX  = 0.6;
maxX  = 3.5;
stepX = 0.00681;
X = (minX:stepX:maxX)';    % reference grid, same for every curve

% Reference for vertical alignment: each PMF is defined up to a constant,
% so subtract each curve's value at a common, well-sampled X. Set Z=0 at 3.05.
xref = 3.05;               % X value (nm) where PMF is pinned to zero

folders = dir(folderglob);
folders = folders([folders.isdir]);   % keep directories only (drop stray files)

if isempty(folders)
    error('average_two_pmf:noFolders', ...
        'No directories matched "%s".', folderglob);
end

% Unit conversion. gmx wham with -unit kT gives the PMF in units of kT.
% To convert kT -> kJ/mol, multiply by R*T (R = 8.314462618e-3 kJ/mol/K).
% Set the SAME temperature you used in gmx wham (-temp).
Temp    = 298;                       % K, must match gmx wham -temp
kT_to_kJmol = 8.314462618e-3 * Temp; % kJ/mol per kT  (= 2.4777 at 298 K)

unit_label = 'PMF (kJ mol^{-1})';    % y-axis label for the plot
%% ------------------------------------------------------------------------

% keep only folders that contain BOTH profile files
hasboth = arrayfun(@(f) ...
    isfile(fullfile(f.folder, f.name, xvgname1)) && ...
    isfile(fullfile(f.folder, f.name, xvgname2)), folders);
folders = folders(hasboth);

m = numel(folders);
if m == 0
    error('average_two_pmf:noFiles', ...
        'No folder matching "%s" contains both %s and %s.', ...
        folderglob, xvgname1, xvgname2);
end

nprof = 2*m;               % two profiles per folder (10 folders -> 20 curves)
n = numel(X);
W = nan(n, nprof);         % PMF matrix, one replicate curve per column

fprintf('Found %d folders matching "%s" with %s + %s:\n', ...
    m, folderglob, xvgname1, xvgname2);
for i = 1:m, fprintf('  %s\n', folders(i).name); end

for i = 1:m
    for j = 1:2
        if j == 1
            f = fullfile(folders(i).folder, folders(i).name, xvgname1);
        else
            f = fullfile(folders(i).folder, folders(i).name, xvgname2);
        end
        k = 2*(i-1) + j;                  % column index in W

        D = import_xvg(f);                % numeric matrix, comments stripped

        if size(D,2) < 2
            error('average_two_pmf:tooFewCols', ...
                '%s has %d columns, need >=2 (X, PMF).', f, size(D,2));
        end

        % mirror profile1: negative X -> positive X, then sort ascending
        if j == 1
            D(:,1) = -D(:,1);
            [~,ind] = sort(D(:,1));       % mirroring reverses the order
            D = D(ind,:);
        end

        xi = D(:,1);  wi = D(:,2);

        if min(xi) > minX || max(xi) < maxX
            warning('average_two_pmf:coverage', ...
                '%s covers [%.3f, %.3f]; NaNs outside (no extrapolation).', ...
                f, min(xi), max(xi));
        end

        % interpolate onto the common uniform grid (NaN outside coverage)
        W(:,k) = interp1(xi, wi, X, 'linear', NaN);
    end
end

%% ---- vertical alignment: set PMF = 0 at xref (Z=0 at 3.05) --------------
if xref < minX || xref > maxX
    error('average_two_pmf:xrefRange', ...
        'xref = %.3f is outside the grid range [%.3f, %.3f].', ...
        xref, minX, maxX);
end

% Interpolate each curve's value exactly at xref (3.05 may fall between
% grid points), then subtract so every curve passes through zero there.
wref = zeros(1, nprof);
for k = 1:nprof
    wref(k) = interp1(X, W(:,k), xref, 'linear');
end
W = W - wref;                              % broadcast subtract per column

[~, iref] = min(abs(X - xref));
fprintf('Aligned: PMF = 0 at X = %.3f (nearest grid point %.4f)\n', ...
    xref, X(iref));

%% ---- combine (still in kT at this stage) -------------------------------
% The .xvg files carry no error bars, so the uncertainty comes entirely
% from the scatter across the nprof replicate curves.
nrep    = sum(~isnan(W), 2);               % replicates available per X point
meanPMF = mean(W, 2, 'omitnan');

% between-replicate scatter (independent-repeat variance)
s_between = std(W, 0, 2, 'omitnan');       % ddof = 1

% standard error of the mean PMF from the replicates
SE = s_between ./ sqrt(nrep);

% 95% CI with Student-t (nprof-1 dof); falls back to 1.96 without Stats Toolbox
if exist('tinv','file') == 2
    tcrit = tinv(0.975, nprof-1);
else
    tcrit = 1.96;
    warning('average_two_pmf:noTinv', ...
        'Statistics Toolbox not found; using z=1.96 instead of t_%d.', nprof-1);
end
ci = tcrit * SE;

lo95 = meanPMF - ci;
hi95 = meanPMF + ci;

%% ---- convert kT -> kJ/mol ----------------------------------------------
% All quantities scale linearly, so multiply the lot by R*T.
meanPMF   = meanPMF   * kT_to_kJmol;
SE        = SE        * kT_to_kJmol;
lo95      = lo95      * kT_to_kJmol;
hi95      = hi95      * kT_to_kJmol;
W         = W         * kT_to_kJmol;   % per-replicate curves, for the plot
s_between = s_between * kT_to_kJmol;
fprintf('Converted kT -> kJ/mol using R*T = %.4f kJ/mol (T = %g K)\n', ...
    kT_to_kJmol, Temp);

%% ---- save --------------------------------------------------------------
out = [X, meanPMF, SE, lo95, hi95];
writematrix(out, 'pmf_combined.dat', 'Delimiter', 'tab');
fprintf('Wrote pmf_combined.dat  (%d points, %d replicates from %d folders) [kJ/mol]\n', ...
    numel(X), nprof, m);

fprintf('Median between-replicate SD: %.4f | median SE of mean: %.4f  [kJ/mol]\n', ...
    median(s_between,'omitnan'), median(SE,'omitnan'));

%% ---- plot --------------------------------------------------------------
figure('Color','w'); hold on; box on;

% CI band
fill([X; flipud(X)], [lo95; flipud(hi95)], [0.8 0.85 1.0], ...
    'EdgeColor','none', 'FaceAlpha',0.6, 'DisplayName','95% CI');

% individual replicates, faint: mirrored profile1 reddish, profile2 greenish
plot(X, W(:,1:2:end), 'Color',[0.85 0.6 0.6], 'LineWidth',0.5, ...
    'HandleVisibility','off');
plot(X, W(:,2:2:end), 'Color',[0.6 0.75 0.6], 'LineWidth',0.5, ...
    'HandleVisibility','off');

% mean
plot(X, meanPMF, 'b-', 'LineWidth',2, 'DisplayName','Mean PMF');

xlabel('\xi (nm)'); ylabel(unit_label);
xlim([minX maxX]);
legend('Location','best'); set(gca,'FontSize',12);
title(sprintf('Combined PMF: %d replicates from %d folders', nprof, m));
hold off;
copy([X,meanPMF,hi95-meanPMF]);
saveas(gcf, 'pmf_combined.png');
fprintf('Wrote pmf_combined.png\n');
