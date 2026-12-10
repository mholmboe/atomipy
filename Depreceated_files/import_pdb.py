import math
import numpy as np

def import_pdb(filename):
    """
    Imports a PDB file into a list of atom dictionaries (an "atom struct")
    and extracts the box dimensions if a CRYST line is present.

    Parameters
    ----------
    filename : str
        The name/path of the .pdb file (e.g., "molecule.pdb").

    Returns
    -------
    atom : list of dict
        Each dict has fields similar to the original MATLAB atom struct:
        ['molid', 'resname', 'type', 'fftype', 'index', 'x', 'y', 'z',
         'vx', 'vy', 'vz', 'occupancy', 'B', 'element'].
    box_dim : list
        If the PDB has a CRYST line, returns either a 3-length box 
        [lx, ly, lz] or a 9-length triclinic box 
        [lx, ly, lz, 0, 0, xy, 0, xz, yz] in Angstrom. 
        If none found, returns an empty list.

    Notes
    -----
    - Only lines starting with 'ATOM  ' or 'HETATM' are converted into atoms.
    - We skip any extra features like shifting or centering from the original MATLAB code.
    - Columns are interpreted based on the standard PDB layout:
      - X in columns [31-38], Y in [39-46], Z in [47-54].
      - a, b, c, alpha, beta, gamma in the CRYST line.
    """

    # Ensure the filename ends with .pdb
    if not filename.lower().endswith('.pdb'):
        filename += '.pdb'

    # Read the file into lines
    with open(filename, 'r') as f:
        lines = f.readlines()

    # 1) Parse CRYST line for box info (optional)
    box_dim = []
    for line in lines:
        # PDB "CRYST" lines often start with "CRYST1" in columns 1-6
        if line.startswith('CRYST'):
            parts = line.split()
            try:
                # Typically, columns: a=1, b=2, c=3, alpha=4, beta=5, gamma=6
                a = float(parts[1])
                b = float(parts[2])
                c = float(parts[3])
                alpha = float(parts[4])
                beta  = float(parts[5])
                gamma = float(parts[6])

                # If angles are not all ~90, produce a 9-length triclinic box
                if any(abs(x - 90.0) > 1e-3 for x in (alpha, beta, gamma)):
                    lx = a
                    xy = b * math.cos(math.radians(gamma))
                    ly = math.sqrt(b**2 - xy**2)
                    xz = c * math.cos(math.radians(beta))
                    yz = (b*c*math.cos(math.radians(alpha)) - xy*xz) / ly
                    lz = math.sqrt(c**2 - xz**2 - yz**2)
                    # Clean up near-zero values
                    def close_to_zero(val):
                        return 0.0 if abs(val) < 1e-5 else val
                    lx, ly, lz, xy, xz, yz = map(close_to_zero, 
                                                 [lx, ly, lz, xy, xz, yz])
                    if abs(xy) < 1e-5 and abs(xz) < 1e-5 and abs(yz) < 1e-5:
                        box_dim = [lx, ly, lz]
                    else:
                        box_dim = [lx, ly, lz, 0, 0, xy, 0, xz, yz]
                else:
                    # Orthogonal box
                    box_dim = [a, b, c]
            except (IndexError, ValueError):
                pass
            # Only parse the first CRYST line encountered
            break

    # 2) Parse ATOM/HETATM lines
    atom = []
    for line in lines:
        if (line.startswith('ATOM') or line.startswith('HETATM')):
            # PDB columns are fixed-width
            molid_str    = line[22:26].strip()  # columns 23-26 (1-based)
            resname_str  = line[17:20].strip()  # columns 18-20
            atomtype_str = line[12:17].strip()  # columns 13-17
            index_str    = line[6:11].strip()   # columns 7-11
            x_str        = line[30:38].strip()  # columns 31-38
            y_str        = line[38:46].strip()  # columns 39-46
            z_str        = line[46:54].strip()  # columns 47-54
            occ_str      = line[54:60].strip()  # columns 55-60
            temp_str     = line[60:66].strip()  # columns 61-66
            elem_str     = line[76:78].strip()  if len(line) >= 78 else ''

            try:
                molid  = int(molid_str)
            except ValueError:
                molid  = 1

            try:
                idx    = int(index_str)
            except ValueError:
                idx    = 1

            try:
                x_val  = float(x_str)
                y_val  = float(y_str)
                z_val  = float(z_str)
            except ValueError:
                x_val = y_val = z_val = 0.0

            try:
                occ    = float(occ_str)
            except ValueError:
                occ    = 1.0

            try:
                temp   = float(temp_str)
            except ValueError:
                temp   = 0.0

            # Build dictionary
            atom_dict = {
                'molid': molid,
                'resname': resname_str,
                'type': atomtype_str,
                'fftype': atomtype_str,
                'index': idx,
                'x': x_val,
                'y': y_val,
                'z': z_val,
                'vx': None,
                'vy': None,
                'vz': None,
                'occupancy': occ,
                'B': temp,
                'element': elem_str or ''
            }
            atom.append(atom_dict)

    if not atom:
        print("No ATOM/HETATM lines found in this file. Returning empty list.")

    return atom, box_dim
