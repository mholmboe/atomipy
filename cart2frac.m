function atom = cart2frac(atom, Cell, cellType)
% CART2FRAC Converts Cartesian coordinates to fractional coordinates.
%
%   atom = cart2frac(atom, cellParam, cellType)
%
%   Inputs:
%     atom     - Array of structures (as in Holmboe's MATLAB atom library)
%                with each atom having a field 'r' containing a 1x3 
%                Cartesian coordinate.
%     cellParam- Unit cell parameters. Two possible formats:
%                * For cellType 'Cell': [a, b, c, alfa, beta, gamma] 
%                  (angles in degrees)
%                * For cellType 'Box_dim': [lx, ly, lz, xy, xz, yz] 
%                  (GROMACS .gro format)
%     cellType - (Optional) A string specifying the type of cell parameters.
%                Use 'Cell' for [a b c alfa beta gamma] (default) or
%                'Box_dim' for the GROMACS box dimensions.
%
%   Output:
%     atom     - The input structure array with a new (or updated) field 'f'
%                containing the fractional coordinates.
%
%   Example:
%     atom = cart2frac(atom, [10 10 10 90 90 90], 'Cell');

if nargin < 3
    cellType = 'Cell';
end

switch cellType
    case 'Cell'
        A = latticeFromCell(Cell);
    case 'Box_dim'
        A = latticeFromBoxDim(Cell);
    otherwise
        error('Unknown cell type. Use ''Cell'' or ''Box_dim''.');
end

% Compute the inverse lattice matrix
invA = inv(A);

% Loop over atoms and convert Cartesian (r) to fractional (f)
for i = 1:length(atom)
    % Assume atom(i).r is a 1x3 row vector.
    atom(i).f = atom(i).r * invA;
end
end

