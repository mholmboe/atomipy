def export_atom_gro(atom, Box_dim, filename, title=None):
    """
    Exports the given atom list and Box_dim into a GROMACS .gro file.
    
    Parameters
    ----------
    atom : list of dict
        Each dict should contain at least:
            'molid' (int), 'resname' (str), 'type' (str), 'index' (int),
            'x', 'y', 'z' (floats in Å)
    Box_dim : list of float
        Box dimensions in Å
    filename : str
        Output file name
    title : str, optional
        Title for the .gro file (default: "GROMACS .gro file")
    """
    import numpy as np
    import math  # Add this import
    
    if title is None:
        title = "GROMACS .gro file created by write_atom_gro"
    
    n_atoms = len(atom)
    
    # Determine if *all* atoms have velocities defined (and not NaN)
    # GROMACS requires that if velocities are present, they must be for all atoms.
    # So we check if every atom has a valid (vx,vy,vz).
    def valid_vel(v):
        return (v is not None) and (not (isinstance(v, float) and math.isnan(v)))
    
    has_velocities = True
    for a in atom:
        if (not valid_vel(a.get('vx'))) or \
           (not valid_vel(a.get('vy'))) or \
           (not valid_vel(a.get('vz'))):
            has_velocities = False
            break
    
    # Open file for writing
    with open(filename, 'w') as f:
        # 1) Title line
        f.write(f"{title}\n")
        # 2) Number of atoms
        f.write(f"{n_atoms}\n")
        
        # 3) Write each atom line
        for a in atom:
            # Convert coordinates from Å to nm
            x_nm = a['x'] / 10.0
            y_nm = a['y'] / 10.0
            z_nm = a['z'] / 10.0
            
            # residue number, truncated if > 99999
            resnum = a['molid'] % 100000
            # residue name
            resname = a['resname'][:5]  # up to 5 chars
            # atom name
            atomname = a['type'][:5]    # up to 5 chars
            # atom index, truncated if > 99999
            atomindex = a['index'] % 100000
            
            if has_velocities:
                vx_nm = a['vx'] if a['vx'] is not None else 0.0
                vy_nm = a['vy'] if a['vy'] is not None else 0.0
                vz_nm = a['vz'] if a['vz'] is not None else 0.0
                # Write line with velocities
                #  columns: 0-4 resnum, 5-9 resname, 10-14 atomname, 15-19 index
                #           20-27 x, 28-35 y, 36-43 z, 44-51 vx, 52-59 vy, 60-67 vz
                line = (
                    f"{resnum:5d}"
                    f"{resname:>5s}"
                    f"{atomname:>5s}"
                    f"{atomindex:5d}"
                    f"{x_nm:8.3f}"
                    f"{y_nm:8.3f}"
                    f"{z_nm:8.3f}"
                    f"{vx_nm:8.4f}"
                    f"{vy_nm:8.4f}"
                    f"{vz_nm:8.4f}"
                )
            else:
                # Write line without velocities
                line = (
                    f"{resnum:5d}"
                    f"{resname:>5s}"
                    f"{atomname:>5s}"
                    f"{atomindex:5d}"
                    f"{x_nm:8.3f}"
                    f"{y_nm:8.3f}"
                    f"{z_nm:8.3f}"
                )
            
            f.write(line + "\n")
        
        # 4) Write box dimensions in nm
        #    We have Box_dim in Å, so convert by dividing by 10
        box_nm = [bd/10.0 for bd in Box_dim]
        
        # Typically, .gro can have up to 9 numbers for a triclinic box
        # We'll just write them in a single line separated by spaces.
        # You may choose the precision you want (here we use 5 decimals).
        if len(box_nm) == 0:
            # if for some reason there's no box data
            f.write("10.00000 10.00000 10.00000\n")
        else:
            box_str = " ".join(f"{bval: .5f}" for bval in box_nm)
            f.write(box_str.strip() + "\n")

    print(f".gro file exported successfully: {filename}")
