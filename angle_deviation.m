function [byType, perAngle] = angle_deviation(mineral, setName, varargin)
%ANGLE_DEVIATION  Per-angle-type (theta - theta0) breakdown for one mineral.
%
%   For a chosen mineral it reads the MINFF topology (theta0 per angle) with
%   import_itp, reads the minimized structure (.gro), computes the actual
%   angle theta for every [angles] triplet with triclinic minimum-image PBC,
%   and reports the deviation grouped by angle type (typeI-typeJ-typeK).
%
%   Usage
%   -----
%     byType = angle_deviation('CaO',   'Test_ff_multidir_v10i_minff_aniso_k250_v6');
%     byType = angle_deviation(44,      'Test_ff_multidir_v10i_minff_aniso_k250_v6');  % Brucite
%     [byType,perAngle] = angle_deviation('Brucite', ..., 'Gro','opt.gro');
%
%   mineral : OPT index (1..45) or a name from the built-in list.
%   setName : the set folder name (which ka), or its index into that list.
%
%   Options (name/value)
%     'Parent' : parent folder                 (default pwd)
%     'Itp'    : topology filename in OPT dir   (default 'min.itp')
%     'Gro'    : minimized coords in OPT dir    (default 'opt.gro')
%
%   Output
%     byType   : table, one row per angle type, sorted by RMS |theta-theta0|
%                (worst first): Type, N, meanTheta, meanTheta0, meanDev,
%                rmsDev [deg], meanSq [rad^2]  (meanSq is the geometric
%                analog of the strain metric, per type).
%     perAngle : table, one row per individual angle triplet.

names = { ...
    'Kaolinite','Pyrophyllite','Talc','Fosterite','Brucite','Corundum', ...
    'Quartz','Gibbsite','Li2O','Coesite','Cristobalite','Maghemite', ...
    'Quartz','Akdalaite','Bohmite','Diaspore','Periclase','Goethite', ...
    'Hematite','Lepidocrocite','Wustite','Magnetite','CaO', ...
    'Portlandite','CaF2','Nontronite','Montmorillonite','Dickite','Hectorite-F', ...
    'Hectorite-H','Nacrite','Imogolite','Anatase','Rutile', ...
    '8_cis_Oct_Fe2_cis','9_cis_Oct_Fe2_trans','10_cis_Oct_Mg2cis_Fe3cis', ...
    '11_cis_Oct_Mg2cis_Fe3trans','12_cis_Oct_Mg2trans_Fe3cis', ...
    '13_cis_Oct_Mg2trans_Fe3trans','14_cis_Tet_Fe3','15_trans_Oct_Fe2_cis', ...
    '16_trans_Oct_Mg2cis_Fe3cis','17_trans_Tet_Fe3','Muscovite'}';

p = inputParser;
p.addParameter('Parent', pwd);
p.addParameter('Itp', 'min.itp');
p.addParameter('Gro', 'opt.gro');
p.parse(varargin{:});
o = p.Results;

% resolve mineral -> OPT index
if ischar(mineral) || isstring(mineral)
    idx = find(strcmpi(names, char(mineral)), 1);
    assert(~isempty(idx), 'Unknown mineral name "%s".', char(mineral));
else
    idx = mineral;
end
mname = names{idx};

d   = fullfile(char(o.Parent), char(setName), 'OPT', sprintf('OPT%d', idx));
itpF = fullfile(d, char(o.Itp));
groF = fullfile(d, char(o.Gro));

% ------------------------------------------------- topology (theta0, types)
itp   = import_itp(itpF);
ai    = itp.angles.ai(:);  aj = itp.angles.aj(:);  ak = itp.angles.ak(:);
th0   = local_theta0(itp);              % [deg], one per angle
types = local_types(itp);               % cellstr, one per atom

% ------------------------------------------------- minimized coords + box
[xyz, H] = local_read_gro(groF);        % xyz [nm], H rows = lattice vectors

% ------------------------------------------------- actual angles with PBC
n     = numel(ai);
theta = zeros(n, 1);
lab   = cell(n, 1);
for a = 1:n
    u = local_mic(xyz(ai(a), :) - xyz(aj(a), :), H);
    v = local_mic(xyz(ak(a), :) - xyz(aj(a), :), H);
    theta(a) = atan2d(norm(cross(u, v)), dot(u, v));
    ends = sort({types{ai(a)}, types{ak(a)}});          % symmetric i<->k
    lab{a} = sprintf('%s-%s-%s', ends{1}, types{aj(a)}, ends{2});
end
dev = theta - th0;                                      % [deg]

perAngle = table(ai, aj, ak, string(lab), theta, th0, dev, ...
    'VariableNames', {'i','j','k','Type','theta','theta0','dev_deg'});

% ------------------------------------------------- aggregate per type
[uTypes, ~, g] = unique(lab, 'stable');
N        = accumarray(g, 1);
meanTh   = accumarray(g, theta) ./ N;
meanTh0  = accumarray(g, th0)   ./ N;
meanDev  = accumarray(g, dev)   ./ N;
rmsDev   = sqrt(accumarray(g, dev.^2) ./ N);
meanSq   = accumarray(g, deg2rad(dev).^2) ./ N;         % [rad^2]

byType = table(string(uTypes(:)), N, meanTh, meanTh0, meanDev, rmsDev, meanSq, ...
    'VariableNames', {'Type','N','meanTheta','meanTheta0','meanDev','rmsDev','meanSq_rad2'});
byType = sortrows(byType, 'rmsDev', 'descend');

% ------------------------------------------------- report
fprintf('\n%s  (%s)\n', mname, char(setName));
fprintf('%d angles, %d types.  Overall <(theta-theta0)^2> = %.4g rad^2\n\n', ...
        n, height(byType), mean(deg2rad(dev).^2));
disp(byType);
end

% ======================================================================
function th0 = local_theta0(itp)
% theta0 [deg] from the import_itp angles struct (tries common field names).
A = itp.angles;
for f = {'theta0','th0','theta','angle','a0','r0'}
    if isfield(A, f{1})
        th0 = double(A.(f{1})(:));
        return;
    end
end
error(['Could not find theta0 in itp.angles. Fields present: %s\n' ...
       'Edit local_theta0 to point at the equilibrium-angle field.'], ...
       strjoin(fieldnames(A), ', '));
end

% ======================================================================
function types = local_types(itp)
% Per-atom type label (tries common field names).
At = itp.atoms;
for f = {'type','atomtype','fftype','atname','name','atom'}
    if isfield(At, f{1})
        v = At.(f{1});
        if iscell(v); types = cellfun(@char, v, 'uni', 0);
        else;         types = cellstr(string(v)); end
        types = types(:);
        return;
    end
end
error('Could not find an atom-type field in itp.atoms. Fields: %s', ...
      strjoin(fieldnames(At), ', '));
end

% ======================================================================
function [xyz, H] = local_read_gro(groF)
% Minimal GROMACS .gro reader -> coords [nm] and box matrix H (rows = a,b,c).
fid = fopen(groF, 'r');
assert(fid > 0, 'Cannot open %s', groF);
c = onCleanup(@() fclose(fid));
fgetl(fid);                              % title
nat = sscanf(fgetl(fid), '%d', 1);
xyz = zeros(nat, 3);
for a = 1:nat
    line = fgetl(fid);
    v = sscanf(line(21:end), '%f', 3);   % cols 1-20 = resid/resname/atom/idx
    xyz(a, :) = v(1:3).';
end
b = sscanf(fgetl(fid), '%f');            % box: 3 (ortho) or up to 9 (triclinic)
b(end+1:9) = 0;                          % pad missing off-diagonals with 0
% gro order: v1x v2y v3z v1y v1z v2x v2z v3x v3y  (v1y=v1z=v2z=0 by convention)
H = [ b(1)  0     0    ; ...             % a = (v1x, 0,   0  )
      b(6)  b(2)  0    ; ...             % b = (v2x, v2y, 0  )
      b(8)  b(9)  b(3) ];                % c = (v3x, v3y, v3z)
end

% ======================================================================
function d = local_mic(d, H)
% Triclinic minimum-image of a displacement (row vector), rows of H = a,b,c.
s = d / H;                               % cart = s*H  ->  s = d*inv(H)
s = s - round(s);
d = s * H;
end
