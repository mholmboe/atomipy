import math
import os

def export_atom_pdb(atom_list, box_dim, filename_out, bond_index=None, bond_cutoffs=None):
    """
    Writes a PDB file from a list of atom dictionaries (like a MATLAB "atom struct")
    and box dimensions. Optionally, you can provide a bond index or bond cutoffs 
    to write CONECT records.

    Parameters
    ----------
    atom_list : list of dict
        Each dict should have at least:
          'x', 'y', 'z'   (coordinates),
          'type'          (atom type/name),
          'resname'       (residue name),
          'molid'         (molecule/residue ID),
          'index'         (atom serial index),
        optionally 'occupancy', 'B', 'element', etc.
    box_dim : list or array
        Box dimensions. Can be:
          - single scalar [d]: means [d, d, d]
          - length 3: [lx, ly, lz]
          - length 6: [a, b, c, alpha, beta, gamma] (then converted to 9-length with tilt)
          - length 9: [lx, ly, lz, 0, 0, xy, 0, xz, yz]
        Any tilt factors near zero will collapse the box to orthonormal [lx, ly, lz].
    filename_out : str
        Output filename. If it does not end with '.pdb', it will be appended.
    bond_index : list of [i, j] pairs or None
        If provided, writes 'CONECT' records for these atom-atom bonds.
        Alternatively, if you provide bond_cutoffs (see below), it is ignored here
        and bond detection is done in MATLAB style (not implemented in detail).
    bond_cutoffs : list of floats or None
        If provided (e.g., [rmaxshort, rmaxlong]), the code *would* compute 
        bonds automatically. For now, this is a placeholder to mirror the 
        MATLAB function behavior. (Bond detection function not included.)

    Returns
    -------
    None
        Writes a .pdb file to disk.

    Notes
    -----
    - Replicates the MATLAB function `write_atom_pdb.m` in Python.
    - Prints a simple PDB header, 'REMARK', 'MODEL', then a CRYST1 line (assuming P1 space group).
    - Each atom is written in a fixed-width format consistent with typical PDB columns.
    - If bond_index is provided, we also print 'CONECT' records at the end.
    - We do minimal guessing of the element from 'type' (like the original function).
    - Many advanced features from MATLAB (like automatic bond detection with 
      bond_angle_atom) are not fully replicated; you can implement them as needed.

    Example
    -------
    >>> atom_list = [
    ...     {'x': 1.23, 'y': 4.56, 'z': 7.89, 'type': 'Si', 'resname': 'MTL',
    ...      'molid': 1, 'index': 1, 'occupancy': 1.0, 'B': 0.0},
    ...     {'x': 2.34, 'y': 5.67, 'z': 8.90, 'type': 'O', 'resname': 'MTL',
    ...      'molid': 1, 'index': 2, 'occupancy': 1.0, 'B': 0.0},
    ... ]
    >>> box_dim = [10, 20, 30]  # orthonormal
    >>> write_atom_pdb(atom_list, box_dim, "out.pdb")
    """

    # Ensure output filename ends with .pdb
    root, ext = os.path.splitext(filename_out)
    if ext.lower() != '.pdb':
        filename_out = root + '.pdb'

    # 1) Handle box_dim
    #    If single scalar => replicate to [lx, ly, lz].
    #    If length=6 => interpret as [a,b,c,alpha,beta,gamma], convert to 9-length if needed.
    #    If length=9 => check near-zero tilts => reduce to length=3 if effectively orthonormal.
    #    We assume "P1" space group. 
    if isinstance(box_dim, (list, tuple)):
        box_dim = list(box_dim)  # ensure mutable
    else:
        # Suppose it's a single scalar
        box_dim = [float(box_dim)]

    if len(box_dim) == 1:
        # e.g. [d] => [d, d, d]
        d = box_dim[0]
        box_dim = [d, d, d]
    elif len(box_dim) == 6:
        # Possibly a cell vector [a, b, c, alpha, beta, gamma]
        box_dim = cell2box_dim(box_dim)
    elif len(box_dim) not in (3, 9):
        raise ValueError("box_dim must have length 1, 3, 6 or 9.")

    # If we have 9-length, zero out near-zero tilt factors
    if len(box_dim) == 9:
        for i in range(4, 9):
            if abs(box_dim[i]) < 1e-5:
                box_dim[i] = 0.0
        # If effectively no tilt, reduce to 3
        if sum(abs(x) for x in box_dim[3:]) < 1e-4:
            box_dim = box_dim[:3]

    # Compute or extract a, b, c, alpha, beta, gamma for printing
    if len(box_dim) == 3:
        lx, ly, lz = box_dim
        a, b, c = lx, ly, lz
        alpha, beta, gamma = 90.0, 90.0, 90.0
    else:
        # length=9
        lx, ly, lz = box_dim[0], box_dim[1], box_dim[2]
        xy, xz, yz = box_dim[5], box_dim[7], box_dim[8]
        b = math.sqrt(ly**2 + xy**2)
        c = math.sqrt(lz**2 + xz**2 + yz**2)
        a = lx
        # angles
        # watch out for zero denominators
        # alpha = arccos( (ly*yz + xy*xz)/(b*c) ), etc.
        def safe_acos(val):
            if val > 1.0:  val = 1.0
            if val < -1.0: val = -1.0
            return math.degrees(math.acos(val))

        alpha = 90.0
        beta  = 90.0
        gamma = 90.0
        if abs(b*c) > 1e-8:
            alpha = safe_acos((ly*yz + xy*xz)/(b*c))
        if abs(c)   > 1e-8:
            beta  = safe_acos(xz/c)
        if abs(b)   > 1e-8:
            gamma = safe_acos(xy/b)

    # 2) Open file and write header
    with open(filename_out, 'w') as f:
        f.write("REMARK    GENERATED BY PYTHON\n")
        f.write("REMARK    THIS IS A SIMULATION BOX\n")
        f.write("MODEL        1\n")

        # Write CRYST1 line 
        # PDB format expects columns:
        #  1-6   CRYST1
        #  7-15  a
        # 16-24  b
        # 25-33  c
        # 34-40  alpha
        # 41-47  beta
        # 48-54  gamma
        # 56-66  space group
        # We assume 'P1'
        # Example: "CRYST1  117.000   15.000   39.000  90.00  90.00  90.00 P 21 21 21    8"
        # We'll do something simpler:
        f.write(f"CRYST1{a:9.4f}{b:9.4f}{c:9.4f}{alpha:7.2f}{beta:7.2f}{gamma:7.2f} P1\n")

        # 3) Possibly unify or check occupancy
        for atm in atom_list:
            if 'occupancy' not in atm:
                atm['occupancy'] = 1.0
            if atm['occupancy'] < 0.01:
                atm['occupancy'] = 0.01
            # guess element if not present 
            if 'element' not in atm:
                atm['element'] = guess_element_from_type(atm['type'])

        # 4) Write ATOM lines in standard columns
        #    "ATOM  " in columns [0:6], index in [6:11], ...
        #    We'll do an approximate fixed-width PDB style:
        #    e.g.: 
        #    ATOM      1  Si  MMT A   1       2.140   8.380   2.710  1.00  0.00          Si
        #    Format: "%-6s%5i  %-4s%3s %1s%4i    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s\n"
        # 
        #  For safety, we'll truncate atom type to 4 chars if needed.

        for atm in atom_list:
            atom_index = atm.get('index', 1)
            atom_type  = str(atm['type'])[:4]  # truncate to 4 if needed
            resname    = str(atm.get('resname', 'UNK'))[:3]
            chain_id   = 'A'
            molid      = atm.get('molid', 1)
            x          = atm.get('x', 0.0)
            y          = atm.get('y', 0.0)
            z          = atm.get('z', 0.0)
            occ        = atm.get('occupancy', 1.0)
            bfact      = atm.get('B', 0.0)
            elem       = str(atm.get('element', 'X'))[:2].rjust(2)

            f.write((
                f"ATOM  "
                f"{atom_index:5d}  "
                f"{atom_type:<4s}"
                f"{resname:3s} "
                f"{chain_id:1s}"
                f"{molid:4d}"
                f"    {x:8.3f}"
                f"{y:8.3f}"
                f"{z:8.3f}"
                f"{occ:6.2f}"
                f"{bfact:6.2f}"
                f"          {elem}\n"
            ))

        # 5) If bond_index is provided, write CONECT lines
        #    We'll skip implementing bond_cutoffs => bond detection, to mirror the 
        #    original "if ~bond_index => compute bonds" approach in MATLAB.
        if bond_index is not None:
            # We replicate the logic:
            # B = [bond_index; reversed], sort by first column, group, then write.
            # In Python, we can do something simpler.

            # Convert bond_index to a list of (i, j), then add (j, i).
            expanded = []
            for (i, j) in bond_index:
                expanded.append((i, j))
                expanded.append((j, i))
            # Sort by first index 
            expanded.sort(key=lambda x: x[0])

            # Group by atom i
            from itertools import groupby
            for i_atom, group in groupby(expanded, key=lambda x: x[0]):
                js = [pair[1] for pair in group]
                # PDB format: "CONECT i_atom j1 j2 j3..."
                # i_atom, j's up to 4 can be in one line. If more, multiple lines needed. 
                # We'll do a naive approach: up to 6 total connections in the MATLAB code 
                # but let's just do up to 4 per line for PDB standard.

                # i_atom in columns [6:11], then each j in next 5 columns.
                # We'll chunk js in sets of up to 4
                chunk_size = 4
                for start in range(0, len(js), chunk_size):
                    chunk = js[start:start+chunk_size]
                    line = f"CONECT{i_atom:5d}" + "".join(f"{x:5d}" for x in chunk)
                    line += "\n"
                    f.write(line)

            # A MASTER record (optional) 
            # e.g. "MASTER    0    0 ... nAtoms=?? i=??"
            # We'll skip or do a minimal approach:
            n_atoms = len(atom_list)
            last_i  = max(x[0] for x in expanded) if expanded else n_atoms
            f.write(f"MASTER    {0:5d}{0:5d}{0:5d}{0:5d}{0:5d}{0:5d}{0:5d}{0:5d}{n_atoms:5d}{0:5d}{last_i:5d}{0:5d}\n")
            f.write("END\n")
        else:
            # No bonds => just write TER / ENDMDL
            f.write("TER\n")
            f.write("ENDMDL\n")

    print(f".pdb structure file written to '{filename_out}'")


def cell2box_dim(cell_params):
    """
    Minimal replicate of the MATLAB Cell2Box_dim:
      Transform the [a,b,c,alpha,beta,gamma] list to a 9-length 
      [lx, ly, lz, 0, 0, xy, 0, xz, yz] or possibly 3-length if orthonormal.
    """
    if len(cell_params) != 6:
        raise ValueError("cell2box_dim requires [a,b,c,alpha,beta,gamma]")

    import math
    a, b, c, alpha, beta, gamma = cell_params
    alpha_r = math.radians(alpha)
    beta_r  = math.radians(beta)
    gamma_r = math.radians(gamma)

    lx = a
    xy = b*math.cos(gamma_r)
    ly = math.sqrt(b**2 - xy**2)
    xz = c*math.cos(beta_r)
    yz = (b*c*math.cos(alpha_r) - xy*xz)/ly if abs(ly) > 1e-12 else 0.0
    lz = math.sqrt(c**2 - xz**2 - yz**2)

    box = [lx, ly, lz, 0, 0, xy, 0, xz, yz]
    # zero out near-zeros
    for i in range(len(box)):
        if abs(box[i]) < 1e-5:
            box[i] = 0.0
    # if there's effectively no tilt, reduce to 3
    if sum(abs(x) for x in box[3:]) < 1e-4:
        return box[:3]
    return box


def guess_element_from_type(atom_type):
    """
    Minimal heuristic to replicate the 
    element-guessing logic from the MATLAB code.
    """
    t = atom_type.strip().capitalize()
    # Some partial rules from the original code:
    # if t.startswith(('Si','SY','SC')) => 'Si', charge=4
    # if t.startswith(('S', 'AC','Al',...)) => ...
    # We'll do a simpler approach, or replicate fully:
    rules = [
        (('Si','Sy','Sc'), 'Si'),
        (('S',), 'S'),
        (('Ac','Ay','Al'), 'Al'),
        (('Mg',), 'Mg'),
        (('Fe',), 'Fe'),
        (('Fs',), 'F'),
        (('O',),  'O'),
        (('H',),  'H'),
        (('Li',), 'Li'),
        (('K',),  'K'),
        (('Na',), 'Na'),
        (('Ni',), 'Ni'),
        (('N',),  'N'),
        (('Co',), 'Co'),
        (('Cr',), 'Cr'),
        (('Cs',), 'Cs'),
        (('Cu',), 'Cu'),
        (('Cl',), 'Cl'),
        (('Br',), 'Br'),
        (('Ca',), 'Ca'),
        (('C',),  'C'),
    ]
    for prefixes, elem in rules:
        for pre in prefixes:
            if t.startswith(pre):
                return elem
    # fallback
    return t[:2].strip().capitalize()
