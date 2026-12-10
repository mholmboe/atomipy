% extract_angle_energy.m
% Run from the ParentFolder. For each set/OPT{1..N}/opt.edr, run gmx energy
% to write thermo.xvg (energy TERM), import it, read N_angles from min.itp,
% and compute the ka-independent geometric strain <(theta-theta0)^2> [rad^2]:
%
%     strain = E_angle / (0.5 * ka * N_angles)
%
% ka is parsed from each set folder name (..._k<ka>_...).

sets = { ...
    'Test_ff_multidir_v10i_minff_aniso_k0_v6', ...
    'Test_ff_multidir_v10i_minff_aniso_k250_v6', ...
    'Test_ff_multidir_v10i_minff_aniso_k500_v6', ...
    'Test_ff_multidir_v10i_minff_aniso_k1500_v6'};

term = 'Angle';    % gmx energy term
itpf = 'min.itp';  % topology in each OPT folder (for N_angles)
N    = 45;         % OPT subfolders (minerals)
b    = 0;          % gmx energy -b start time (ps)

% ka (force constant) parsed from each set name: ..._k<number>_...
ka = zeros(1, numel(sets));
for s = 1:numel(sets)
    tok = regexp(sets{s}, '_k(\d+)_', 'tokens', 'once');
    ka(s) = str2double(tok{1});
end

E      = nan(N, numel(sets));   % raw angle-term energy [kJ/mol]
Nang   = nan(N, numel(sets));   % number of angles per mineral
failed = {};                    % log of problematic cases

for s = 1:numel(sets)
    for i = 1:N
        d   = fullfile(sets{s}, 'OPT', sprintf('OPT%d', i));
        edr = fullfile(d, 'opt.edr');
        xvg = fullfile(d, 'thermo.xvg');
        itp = fullfile(d, itpf);
        if ~isfile(edr)
            failed{end+1, 1} = sprintf('%s : missing opt.edr', d); %#ok<SAGROW>
            continue;
        end
        try
            system(sprintf('printf ''%s\\n'' | gmx energy -f "%s" -o "%s" -b %g', ...
                           term, edr, xvg, b));
            data = import_xvg(xvg);
            if isempty(data) || size(data, 2) < 2
                error('no usable data in thermo.xvg');
            end
            E(i, s) = mean(data(:, 2));

            t = import_itp(itp);
            Nang(i, s) = size(t.angles.ai, 1);
        catch err
            failed{end+1, 1} = sprintf('%s : %s', d, err.message); %#ok<SAGROW>
        end
    end
end

% Baseline subtraction: at ka=0 the angle energy is not zero for minerals
% with hydroxide (M-O-H) groups, whose angle terms are independent of ka.
% Subtract each mineral's k0 value from all sets so E_corr isolates the
% ka-dependent contribution.
k0col = find(ka == 0, 1);
if isempty(k0col)
    warning('No k0 set found; skipping baseline subtraction.');
    Ebase = zeros(N, 1);
else
    Ebase = E(:, k0col);                  % per-mineral hydroxide baseline
end
Ecorr = E - Ebase;                        % broadcast across sets

% ka-independent geometric strain <(theta-theta0)^2> [rad^2], from Ecorr.
% k0 has ka=0 -> undefined (Ecorr is ~0 there anyway): left as NaN.
strain = Ecorr ./ (0.5 .* ka .* Nang);    % ka broadcast across rows
strain(:, ka == 0) = NaN;

save('angle_energy_results.mat', 'E', 'Ebase', 'Ecorr', 'Nang', 'strain', ...
     'ka', 'sets', 'term', 'b', 'failed');

if ~isempty(failed)
    fprintf('\n%d problematic case(s):\n', numel(failed));
    fprintf('  %s\n', failed{:});
    writecell(failed, 'angle_energy_failed.txt');
end

labels = compose('k%d', ka);              % short column headers
fprintf('\nRaw angle energy E_angle [kJ/mol]:\n');
disp(array2table(E,      'VariableNames', labels));
fprintf('Baseline-subtracted angle energy E_corr [kJ/mol]:\n');
disp(array2table(Ecorr,  'VariableNames', labels));
fprintf('Geometric strain <(theta-theta0)^2> [rad^2]:\n');
disp(array2table(strain, 'VariableNames', labels));
