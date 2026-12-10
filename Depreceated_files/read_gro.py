#!/usr/bin/env python3
"""
read_gro.py

Example script to read a GROMACS .gro file including coordinates and velocities,
and store them in a dataclass-based structure.
"""

from dataclasses import dataclass
from typing import List, Tuple

@dataclass
class GroAtom:
    """Dataclass to hold one line of atom information from a GROMACS .gro file."""
    residue_number: int
    residue_name: str
    atom_name: str
    atom_number: int
    x: float
    y: float
    z: float
    vx: float
    vy: float
    vz: float

@dataclass
class GroSystem:
    """Dataclass to hold the entire system described by a .gro file."""
    title: str
    atoms: List[GroAtom]
    box: Tuple[float, float, float]  # Assumes a rectangular box

def read_gro(filename: str) -> GroSystem:
    """
    Reads a GROMACS .gro file and returns a GroSystem containing:
      - title (string)
      - list of GroAtom objects
      - box vectors (tuple of floats, assuming rectangular box)
    """
    with open(filename, 'r') as f:
        # First line is the title
        title = f.readline().rstrip('\n')
        
        # Second line is the number of atoms
        natoms_line = f.readline().strip()
        natoms = int(natoms_line)
        
        atoms = []
        for _ in range(natoms):
            line = f.readline()
            # GROMACS .gro lines typically look like this (fixed columns):
            #   0-4   : residue number (int)
            #   5-9   : residue name (string)
            #   10-14 : atom name (string)
            #   15-19 : atom number (int)
            #   20-27 : x (float)
            #   28-35 : y (float)
            #   36-43 : z (float)
            #   44-51 : vx (float)  -- optional velocities
            #   52-59 : vy (float)  -- optional velocities
            #   60-67 : vz (float)  -- optional velocities

            residue_number = int(line[0:5].strip())
            residue_name   = line[5:10].strip()
            atom_name      = line[10:15].strip()
            atom_number    = int(line[15:20].strip())

            x  = float(line[20:28].strip())
            y  = float(line[28:36].strip())
            z  = float(line[36:44].strip())

            # Check if velocities are present in the line (some .gro files might omit them)
            vx_str = line[44:52].strip()
            vy_str = line[52:60].strip()
            vz_str = line[60:68].strip()

            # If velocity fields are empty, default them to 0.0
            vx = float(vx_str) if vx_str else 0.0
            vy = float(vy_str) if vy_str else 0.0
            vz = float(vz_str) if vz_str else 0.0

            atoms.append(
                GroAtom(
                    residue_number=residue_number,
                    residue_name=residue_name,
                    atom_name=atom_name,
                    atom_number=atom_number,
                    x=x, y=y, z=z,
                    vx=vx, vy=vy, vz=vz
                )
            )

        # Finally, the last line is the box vectors
        box_line = f.readline().strip()
        box_parts = box_line.split()
        # If it's a rectangular box, we expect at least three floats for x, y, z
        if len(box_parts) < 3:
            raise ValueError("Box line does not contain at least three floats. Found: " + box_line)
        box_x = float(box_parts[0])
        box_y = float(box_parts[1])
        box_z = float(box_parts[2])

        # Construct the GroSystem
        gro_system = GroSystem(
            title=title,
            atoms=atoms,
            box=(box_x, box_y, box_z)
        )

    return gro_system

def main():
    """Example of how to use read_gro function."""
    import sys
    if len(sys.argv) < 2:
        print("Usage: python read_gro.py <filename.gro>")
        sys.exit(1)
    
    filename = sys.argv[1]
    system = read_gro(filename)
    
    print(f"Title: {system.title}")
    print(f"Number of atoms: {len(system.atoms)}")
    print(f"Box (x, y, z): {system.box}")
    
    # Print a few atoms for demonstration
    for i, atom in enumerate(system.atoms[:5]):
        print(f"Atom {i+1}/{len(system.atoms)}: {atom}")

if __name__ == "__main__":
    main()
