% plot_angle_strain.m
% Plots the results from extract_angle_energy.m (E, strain, ka, sets).
% Load first:  load('angle_energy_results.mat')

Y      = strain;                 % swap to Ecorr (baseline-subtracted energy
                                 % [kJ/mol]) or E (raw energy) as needed
ylab   = '\langle(\theta-\theta_0)^2\rangle  [rad^2]';
labels = compose('k%d', ka);

% Mineral names, in OPT1..OPT45 order.
names = { ...
    'Kaolinite','Pyrophyllite','Talc','Fosterite','Brucite','Corundum', ...
    'Quartz','Gibbsite','Li2O','Coesite','Cristobalite','Maghemite', ...
    'Quartz','Akdalaite','Bohmite','Diaspore','Periclase','Goethite', ...
    'Hematite','Lepidocrocite','Wustite','Magnetite','CaO','Portlandite', ...
    'CaF2','Nontronite','Montmorillonite','Dickite','Hectorite-F', ...
    'Hectorite-H','Nacrite','Imogolite','Anatase','Rutile', ...
    '8_cis_Oct_Fe2_cis','9_cis_Oct_Fe2_trans','10_cis_Oct_Mg2cis_Fe3cis', ...
    '11_cis_Oct_Mg2cis_Fe3trans','12_cis_Oct_Mg2trans_Fe3cis', ...
    '13_cis_Oct_Mg2trans_Fe3trans','14_cis_Tet_Fe3','15_trans_Oct_Fe2_cis', ...
    '16_trans_Oct_Mg2cis_Fe3cis','17_trans_Tet_Fe3','Muscovite'}';
useNames = true;                 % true -> mineral names; false -> OPT numbers
rowlab = names;
if ~useNames, rowlab = compose('%d', (1:numel(names))'); end

% Drop fully-undefined columns (e.g. k0 for strain is all NaN) so they
% don't leave blank slots on the axes. Energy plots keep every column.
keep   = ~all(isnan(Y), 1);
Y      = Y(:, keep);
labels = labels(keep);
x      = 1:size(Y, 2);           % categorical x (ka spans 60x -> not linear)

%% Option 1 -- spaghetti (one faint line per mineral) + mean +/- std
figure; hold on
plot(x, Y', '-', 'Color', [0.7 0.7 0.7 0.5]);           % 45 minerals, faint
m = mean(Y, 1, 'omitnan');  sd = std(Y, 0, 1, 'omitnan');
errorbar(x, m, sd, '-o', 'LineWidth', 2, 'Color', [0 0.3 0.8]);
set(gca, 'XTick', x, 'XTickLabel', labels);
xlabel('k_a'); ylabel(ylab); title('Angle strain vs k_a  (45 minerals)');
box on; hold off

%% Option 2 -- heatmap (minerals x ka), sorted by the stiffest column
figure;
[~, order] = sort(Y(:, end), 'descend', 'MissingPlacement', 'last');
imagesc(Y(order, :), 'AlphaData', ~isnan(Y(order, :)));
colormap(parula); colorbar;
set(gca, 'XTick', x, 'XTickLabel', labels, ...
         'YTick', 1:numel(order), 'YTickLabel', rowlab(order), ...
         'TickLabelInterpreter', 'none', 'FontSize', 7);
xlabel('k_a'); ylabel('mineral (high strain \rightarrow low)'); title(ylab);

%% Option 3 -- boxplot: distribution across the 45 minerals per ka
figure;
boxplot(Y, 'Labels', labels);
xlabel('k_a'); ylabel(ylab); title('Distribution across 45 minerals');

%% ---- Mineral classes (index groups, in OPT1..45 / names order) ----
cls = strings(numel(names), 1);
cls([6 9 17 19 21 23 33 34])         = "oxide";          % Corundum,Li2O,Periclase,Hematite,Wustite,CaO,Anatase,Rutile
cls(25)                              = "halide";         % CaF2
cls([12 22])                         = "spinel";         % Maghemite,Magnetite
cls([5 8 24])                        = "hydroxide";      % Brucite,Gibbsite,Portlandite
cls([14 15 16 18 20])                = "oxyhydroxide";   % Akdalaite,Bohmite,Diaspore,Goethite,Lepidocrocite
cls(4)                               = "nesosilicate";   % Forsterite
cls([7 10 11 13])                    = "tectosilicate";  % Quartz,Coesite,Cristobalite,Quartz
cls([1 2 3 26 27 28 29 30 31 32 45]) = "phyllosilicate"; % clays, micas, imogolite
cls(35:44)                           = "oct-model";      % cis/trans Fe-Mg octahedral models
assert(~any(cls == ""), 'Unclassified mineral(s): %s', strjoin(names(cls=="")', ', '));

%% ==== Spreadsheet-ready output ==========================================
% Builds MATLAB tables (Trank, Tclass) you can copy straight from the
% Workspace / Variables editor into Excel, AND writes tab-delimited .txt
% + native .xlsx files, AND copies the ranking to the clipboard.
S         = strain;                          % 45 x nka (k0 column = NaN)
kcols     = find(~all(isnan(S), 1));         % usable ka columns
kk        = ka(kcols);                       % e.g. [250 500 1500]
kcolnames = compose('k%d', kk);              % {'k250','k500','k1500'}
ratio     = S(:, kcols(1)) ./ S(:, kcols(end));   % relaxation: >1 -> relaxes with ka
[uc, ~, gi] = unique(cls, 'stable');

% Table 1: per-mineral, one column per ka, low strain first
Trank = [ table(string(names(:)), cls, 'VariableNames', {'Mineral', 'Class'}), ...
          array2table(S(:, kcols), 'VariableNames', kcolnames), ...
          table(ratio, 'VariableNames', {'relaxRatio'}) ];
Trank = sortrows(Trank, kcolnames{1}, 'ascend');

% Table 2: class means, one row per class, one column per ka
cm = zeros(numel(uc), numel(kcols));
for c = 1:numel(uc)
    cm(c, :) = mean(S(gi == c, kcols), 1, 'omitnan');
end
Tclass = [ table(uc, 'VariableNames', {'Class'}), ...
           array2table(cm, 'VariableNames', kcolnames) ];
Tclass = sortrows(Tclass, kcolnames{1}, 'ascend');

fprintf('\n=== Per-mineral angle strain [rad^2] (low strain first) ===\n');  disp(Trank);
fprintf('=== Class-mean angle strain [rad^2] (low strain first) ===\n');     disp(Tclass);

% Files: tab-delimited .txt (drag/paste into Excel) and native .xlsx
writetable(Trank,  'angle_strain_ranking.txt',    'Delimiter', '\t');
writetable(Tclass, 'angle_strain_classmeans.txt', 'Delimiter', '\t');
writetable(Trank,  'angle_strain_ranking.xlsx');
writetable(Tclass, 'angle_strain_classmeans.xlsx');
fprintf('Wrote angle_strain_ranking.{txt,xlsx} and angle_strain_classmeans.{txt,xlsx}\n');

% Also copy the ranking to the clipboard, tab-delimited (paste into Excel)
try
    hdr  = strjoin(Trank.Properties.VariableNames, sprintf('\t'));
    body = strings(height(Trank), 1);
    for r = 1:height(Trank)
        kvals   = strjoin(compose('%g', Trank{r, kcolnames}), sprintf('\t'));
        body(r) = sprintf('%s\t%s\t%s\t%g', Trank.Mineral(r), Trank.Class(r), kvals, Trank.relaxRatio(r));
    end
    clipboard('copy', strjoin([string(hdr); body], newline));
    fprintf('Ranking also copied to clipboard -- paste directly into Excel.\n');
catch
    % clipboard unavailable (e.g. headless): the .txt/.xlsx files still work
end

%% ---- Option 4: relaxation-slope plot (strain vs ka, colored by class) ----
figure; hold on
pal = lines(numel(uc));
h   = gobjects(numel(uc), 1);
for c = 1:numel(uc)
    rows = find(gi == c);
    for r = rows'
        hl = plot(kk, S(r, kcols), '-o', 'Color', pal(c, :), 'MarkerSize', 3);
    end
    h(c) = hl;                               % one handle per class for legend
end
set(gca, 'XScale', 'log', 'YScale', 'log', 'XTick', kk, 'XTickLabel', compose('k%d', kk));
xlabel('k_a'); ylabel(ylab);
title('Angle-strain relaxation vs k_a  (per mineral, by class)');
legend(h, uc, 'Location', 'eastoutside', 'Interpreter', 'none');
box on; hold off
% Flat (near-horizontal) lines = geometry held off theta0 despite stiffer ka
% -> genuine force-field frustration / theta0 mismatch (retune candidates).
