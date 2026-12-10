from ..general_functions.box_dim2cell import box_dim2cell

def import_atom_gro(filename, translate=None, center_box=None):
    """
    A Python translation of the MATLAB function import_atom_gro.m.
    
    Parameters
    ----------
    filename : str
        Path to the GROMACS .gro file.
    translate : list/tuple or None
        If provided, apply a translation to all atoms. The MATLAB version
        also does a shift by [0, 0, -medianZ], so we replicate that logic.
        Example: [10, 5, 0]
    center_box : list/tuple or None
        If provided, we call center_atom(...) with these dimensions and
        then apply the translation again.
        Example: [35.24, 24.23, 52.23]
    
    Returns
    -------
    atom : list of dict
        Each dict has keys:
            'molid', 'resname', 'type', 'fftype', 'index',
            'neigh', 'bond', 'angle', 'x', 'y', 'z', 'vx', 'vy', 'vz'
    Box_dim : list of float
        Box dimensions (1x9 or 1x6 in MATLAB). Units in Å if we follow the
        same 10x scaling from .gro (nm -> Å).
        
    Notes
    -----
    - The final line of a GROMACS .gro file typically gives box vectors
      in nm. We convert them to Å by multiplying by 10.
    - If velocity data is missing, it remains NaN in MATLAB; here we use
      None by default (but we also parse as float if present).
    - The optional `translate_atom` and `center_atom` steps are used only
      if `translate` and `center_box` arguments are given, mirroring the
      MATLAB logic.
    """
    import numpy as np
    
    # Open and parse the file
    with open(filename, 'r') as f:
        title_line = f.readline().rstrip('\n')  # Title (unused)
        line2 = f.readline().rstrip('\n')       # Number of atoms
        try:
            nAtoms = int(line2)
        except ValueError:
            raise ValueError(f"Could not read number of atoms from line: '{line2}'")
        
        # Preallocate arrays (for reference; we'll directly build "atom" dicts)
        MolID     = np.zeros(nAtoms, dtype=int)
        Resname   = [None]*nAtoms
        AtomType  = [None]*nAtoms
        X_coord   = np.zeros(nAtoms, dtype=float)
        Y_coord   = np.zeros(nAtoms, dtype=float)
        Z_coord   = np.zeros(nAtoms, dtype=float)
        VeloX     = np.full(nAtoms, np.nan)
        VeloY     = np.full(nAtoms, np.nan)
        VeloZ     = np.full(nAtoms, np.nan)
        
        # We will build a list of dicts for "atom"
        atom = []
        
        # We track molecules
        nmol = 1
        first_in = np.zeros(nAtoms, dtype=int)
        last_in  = np.zeros(nAtoms, dtype=int)
        first_in[0] = 1
        
        for i in range(nAtoms):
            # Read one atom line
            line = f.readline().rstrip('\n')
            # GROMACS .gro has fixed-column format:
            #   Columns:
            #     1-5   -> residue number
            #     6-10  -> residue name
            #    11-15  -> atom name
            #    16-20  -> atom number (sometimes)
            #    21-28  -> x
            #    29-36  -> y
            #    37-44  -> z
            #    45-52  -> vx (if present)
            #    53-60  -> vy
            #    61-68  -> vz
            #
            # We replicate the MATLAB indexing logic carefully:
            MolID[i] = int(line[0:5])
            Resname[i] = line[5:10].strip()
            AtomType[i] = line[10:15].strip()
            
            # Convert nm -> Å by multiplying by 10
            X_coord[i] = 10.0*float(line[20:28])
            Y_coord[i] = 10.0*float(line[28:36])
            Z_coord[i] = 10.0*float(line[36:44])
            
            # Velocity if present
            if len(line) > 44:
                # 45:52 -> vx
                try:
                    VeloX[i] = float(line[44:52])
                    VeloY[i] = float(line[52:60])
                    VeloZ[i] = float(line[60:68])
                except ValueError:
                    # If velocities aren't parseable, remain NaN
                    pass
            
            # Check for new molecule
            if i > 0 and MolID[i] != MolID[i-1]:
                nmol += 1
                first_in[nmol-1] = i+1
                last_in[nmol-2] = i
                current_molid = nmol
            else:
                current_molid = nmol
            
            # Build the dictionary for this atom
            atom_dict = {
                'molid': current_molid,
                'resname': Resname[i],
                'type': AtomType[i],
                'fftype': AtomType[i],  # same as type
                'index': (i+1) % 100000,  # replicate mod(i,100000)
                
                # neighbor info placeholders
                'neigh': {
                    'type': [],
                    'index': [0,0,0,0,0,0],
                    'dist': [0,0,0,0,0,0]
                },
                'bond': {
                    'type': [0,0,0,0,0,0],
                    'index': [0,0,0,0,0,0]
                },
                'angle': {
                    'type': [0,0,0,0,0,0],
                    'index': [0,0,0,0,0,0]
                },
                
                # coordinates, velocities
                'x': X_coord[i],
                'y': Y_coord[i],
                'z': Z_coord[i],
                'vx': VeloX[i],
                'vy': VeloY[i],
                'vz': VeloZ[i]
            }
            
            atom.append(atom_dict)
        
        # For the last molecule
        last_in[nmol-1] = nAtoms
        
        # Finally read the box line
        Box_string = f.readline().strip()
    
    # Close file
    # Parse box dimension, multiply by 10 to convert nm -> Å
    # The line can have up to 9 floats in triclinic .gro
    if Box_string:
        Box_vals = Box_string.split()
        Box_dim = [float(x)*10.0 for x in Box_vals if is_float(x)]
    else:
        Box_dim = []
    
    # If the .gro has fewer than 6 or 9 box values, we might ignore or handle carefully
    # Clean up NaNs if any
    Box_dim = [bd for bd in Box_dim if not np.isnan(bd)]
    
    # Optional translations/centering
    # In MATLAB code:
    #   if nargin >= 2
    #       atom = translate_atom(atom, varargin{1} + [0 0 -median([atom.z])], 'all');
    #   if nargin >= 3
    #       atom = center_atom(atom, varargin{2}, 'all','xyz');
    #       atom = translate_atom(atom, varargin{1} + [0 0 -median([atom.z])], 'all');
    
    # We replicate that:
    if translate is not None:
        # Subtract median z first
        median_z = np.median([a['z'] for a in atom])
        shift_vec = [translate[0], translate[1], translate[2] - median_z]
        atom = translate_atom(atom, shift_vec, selection='all')
    
    if center_box is not None:
        # center_atom(...) with center_box, 'all', 'xyz'
        atom = center_atom(atom, center_box, selection='all', directions='xyz')
        # Then do the same translation again
        median_z = np.median([a['z'] for a in atom])
        shift_vec = [translate[0], translate[1], translate[2] - median_z]
        atom = translate_atom(atom, shift_vec, selection='all')
    
    # Now box_dim2cell will be found
    Cell = box_dim2cell(Box_dim)
    
    print(".gro file imported successfully:", filename)
    # Return the "atom" list (the main struct) and Box_dim
    return atom, Box_dim

# -------------------------------------------------------------------
# Helper / placeholder functions to mimic MATLAB calls
# -------------------------------------------------------------------

def is_float(x):
    """Return True if x can be converted to float, False otherwise."""
    try:
        float(x)
        return True
    except ValueError:
        return False

def translate_atom(atom, shift_vec, selection='all'):
    """
    Placeholder for the MATLAB 'translate_atom' function.
    Typically, you'd add shift_vec to (x, y, z) of selected atoms.
    `shift_vec` should be [dx, dy, dz].
    """
    for a in atom:
        if selection == 'all':
            a['x'] += shift_vec[0]
            a['y'] += shift_vec[1]
            a['z'] += shift_vec[2]
        # else: implement more complex selections if needed
    return atom

def center_atom(atom, box_dims, selection='all', directions='xyz'):
    """
    Placeholder for the MATLAB 'center_atom' function.
    Typically, you'd shift atoms so that they lie in the center of the
    given 'box_dims' in the specified directions.
    """
    # For example, you might want the center to be at half of box_dims in each axis.
    # This is just a stub:
    import numpy as np
    if selection == 'all':
        xs = [a['x'] for a in atom]
        ys = [a['y'] for a in atom]
        zs = [a['z'] for a in atom]
        minx, maxx = min(xs), max(xs)
        miny, maxy = min(ys), max(ys)
        minz, maxz = min(zs), max(zs)
        
        if 'x' in directions:
            shift_x = (box_dims[0]/2) - 0.5*(maxx + minx)
        else:
            shift_x = 0.0
        if 'y' in directions:
            shift_y = (box_dims[1]/2) - 0.5*(maxy + miny)
        else:
            shift_y = 0.0
        if 'z' in directions:
            shift_z = (box_dims[2]/2) - 0.5*(maxz + minz)
        else:
            shift_z = 0.0
        
        # Now shift
        for a in atom:
            a['x'] += shift_x
            a['y'] += shift_y
            a['z'] += shift_z
    return atom

if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1:
        filename = sys.argv[1]
        atoms, box = import_atom_gro(filename)
        print(f"Imported {len(atoms)} atoms")
        print(f"Box dimensions: {box}")
    else:
        print("Please provide a .gro file path")


