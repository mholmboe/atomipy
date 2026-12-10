"""
Element-related utility functions for the ATOMIPY library.

This module provides functions for working with chemical elements,
including retrieving element properties such as atomic mass, van der Waals radius,
and element symbols from atom types.
"""

import re
import numpy as np
from typing import Dict, Union, List, Optional, Tuple


# Dictionary of element symbols and their atomic masses
ELEMENT_MASSES = {
    'H': 1.008, 'He': 4.003, 'Li': 6.941, 'Be': 9.012, 'B': 10.811, 'C': 12.011,
    'N': 14.007, 'O': 15.999, 'F': 18.998, 'Ne': 20.180, 'Na': 22.990, 'Mg': 24.305,
    'Al': 26.982, 'Si': 28.086, 'P': 30.974, 'S': 32.065, 'Cl': 35.453, 'Ar': 39.948,
    'K': 39.098, 'Ca': 40.078, 'Sc': 44.956, 'Ti': 47.867, 'V': 50.942, 'Cr': 51.996,
    'Mn': 54.938, 'Fe': 55.845, 'Co': 58.933, 'Ni': 58.693, 'Cu': 63.546, 'Zn': 65.390,
    'Ga': 69.723, 'Ge': 72.640, 'As': 74.922, 'Se': 78.960, 'Br': 79.904, 'Kr': 83.800,
    'Rb': 85.468, 'Sr': 87.620, 'Y': 88.906, 'Zr': 91.224, 'Nb': 92.906, 'Mo': 95.940,
    'Tc': 98.000, 'Ru': 101.070, 'Rh': 102.906, 'Pd': 106.420, 'Ag': 107.868, 'Cd': 112.411,
    'In': 114.818, 'Sn': 118.710, 'Sb': 121.760, 'Te': 127.600, 'I': 126.905, 'Xe': 131.293,
    'Cs': 132.905, 'Ba': 137.327, 'La': 138.905, 'Ce': 140.116, 'Pr': 140.908, 'Nd': 144.240,
    'Pm': 145.000, 'Sm': 150.360, 'Eu': 151.964, 'Gd': 157.250, 'Tb': 158.925, 'Dy': 162.500,
    'Ho': 164.930, 'Er': 167.259, 'Tm': 168.934, 'Yb': 173.040, 'Lu': 174.967, 'Hf': 178.490,
    'Ta': 180.948, 'W': 183.840, 'Re': 186.207, 'Os': 190.230, 'Ir': 192.217, 'Pt': 195.078,
    'Au': 196.967, 'Hg': 200.590, 'Tl': 204.383, 'Pb': 207.200, 'Bi': 208.980, 'Po': 209.000,
    'At': 210.000, 'Rn': 222.000, 'Fr': 223.000, 'Ra': 226.000, 'Ac': 227.000, 'Th': 232.038,
    'Pa': 231.036, 'U': 238.029, 'Np': 237.000, 'Pu': 244.000, 'Am': 243.000, 'Cm': 247.000
}

# Dictionary of element symbols and their van der Waals radii (in Angstroms)
VDW_RADII = {
    'H': 1.20, 'He': 1.40, 'Li': 1.82, 'Be': 1.53, 'B': 1.92, 'C': 1.70,
    'N': 1.55, 'O': 1.52, 'F': 1.47, 'Ne': 1.54, 'Na': 2.27, 'Mg': 1.73,
    'Al': 1.84, 'Si': 2.10, 'P': 1.80, 'S': 1.80, 'Cl': 1.75, 'Ar': 1.88,
    'K': 2.75, 'Ca': 2.31, 'Sc': 2.11, 'Ti': 2.15, 'V': 2.05, 'Cr': 2.05,
    'Mn': 2.05, 'Fe': 2.05, 'Co': 2.00, 'Ni': 2.00, 'Cu': 2.00, 'Zn': 2.10,
    'Ga': 1.87, 'Ge': 2.11, 'As': 1.85, 'Se': 1.90, 'Br': 1.85, 'Kr': 2.02,
    'Rb': 3.03, 'Sr': 2.49, 'Y': 2.40, 'Zr': 2.30, 'Nb': 2.15, 'Mo': 2.10,
    'Tc': 2.05, 'Ru': 2.05, 'Rh': 2.00, 'Pd': 2.05, 'Ag': 2.10, 'Cd': 2.20,
    'In': 2.20, 'Sn': 2.25, 'Sb': 2.20, 'Te': 2.10, 'I': 2.10, 'Xe': 2.16,
    'Cs': 3.43, 'Ba': 2.68, 'La': 2.50, 'Ce': 2.48, 'Pr': 2.47, 'Nd': 2.45,
    'Pm': 2.43, 'Sm': 2.42, 'Eu': 2.40, 'Gd': 2.38, 'Tb': 2.37, 'Dy': 2.35,
    'Ho': 2.33, 'Er': 2.32, 'Tm': 2.30, 'Yb': 2.28, 'Lu': 2.27, 'Hf': 2.25,
    'Ta': 2.20, 'W': 2.10, 'Re': 2.05, 'Os': 2.00, 'Ir': 2.00, 'Pt': 2.05,
    'Au': 2.10, 'Hg': 2.05, 'Tl': 2.20, 'Pb': 2.30, 'Bi': 2.30, 'Po': 2.30,
    'At': 2.25, 'Rn': 2.20, 'Fr': 3.50, 'Ra': 2.80, 'Ac': 2.60, 'Th': 2.40,
    'Pa': 2.30, 'U': 2.30, 'Np': 2.30, 'Pu': 2.30, 'Am': 2.30, 'Cm': 2.30
}

# Dictionary of element symbols and their covalent radii (in Angstroms)
COVALENT_RADII = {
    'H': 0.31, 'He': 0.28, 'Li': 1.28, 'Be': 0.96, 'B': 0.84, 'C': 0.76,
    'N': 0.71, 'O': 0.66, 'F': 0.57, 'Ne': 0.58, 'Na': 1.66, 'Mg': 1.41,
    'Al': 1.21, 'Si': 1.11, 'P': 1.07, 'S': 1.05, 'Cl': 1.02, 'Ar': 1.06,
    'K': 2.03, 'Ca': 1.76, 'Sc': 1.70, 'Ti': 1.60, 'V': 1.53, 'Cr': 1.39,
    'Mn': 1.39, 'Fe': 1.32, 'Co': 1.26, 'Ni': 1.24, 'Cu': 1.32, 'Zn': 1.22,
    'Ga': 1.22, 'Ge': 1.20, 'As': 1.19, 'Se': 1.20, 'Br': 1.20, 'Kr': 1.16,
    'Rb': 2.20, 'Sr': 1.95, 'Y': 1.90, 'Zr': 1.75, 'Nb': 1.64, 'Mo': 1.54,
    'Tc': 1.47, 'Ru': 1.46, 'Rh': 1.42, 'Pd': 1.39, 'Ag': 1.45, 'Cd': 1.44,
    'In': 1.42, 'Sn': 1.39, 'Sb': 1.39, 'Te': 1.38, 'I': 1.39, 'Xe': 1.40,
    'Cs': 2.44, 'Ba': 2.15, 'La': 2.07, 'Ce': 2.04, 'Pr': 2.03, 'Nd': 2.01,
    'Pm': 1.99, 'Sm': 1.98, 'Eu': 1.98, 'Gd': 1.96, 'Tb': 1.94, 'Dy': 1.92,
    'Ho': 1.92, 'Er': 1.89, 'Tm': 1.90, 'Yb': 1.87, 'Lu': 1.87, 'Hf': 1.75,
    'Ta': 1.70, 'W': 1.62, 'Re': 1.51, 'Os': 1.44, 'Ir': 1.41, 'Pt': 1.36,
    'Au': 1.36, 'Hg': 1.32, 'Tl': 1.45, 'Pb': 1.46, 'Bi': 1.48, 'Po': 1.40,
    'At': 1.50, 'Rn': 1.50, 'Fr': 2.60, 'Ra': 2.21, 'Ac': 2.15, 'Th': 2.06,
    'Pa': 2.00, 'U': 1.96, 'Np': 1.90, 'Pu': 1.87, 'Am': 1.80, 'Cm': 1.69
}


def get_element_from_type(atom_type: str) -> str:
    """
    Extract the element symbol from an atom type.
    
    Parameters
    ----------
    atom_type : str
        Atom type string (e.g., 'CA', 'OW', 'HW1')
        
    Returns
    -------
    str
        Element symbol (e.g., 'C', 'O', 'H')
    """
    if not atom_type:
        return ""
    
    # Direct mapping for specific atom types
    type_to_element = {
        'Mgo': 'Mg',  # Magnesium
        'Si': 'Si',   # Silicon
        'Al': 'Al',   # Aluminum
        'Omg': 'O',   # Oxygen (bridging)
        'Op': 'O',    # Oxygen (protonated)
        'Ob': 'O',    # Oxygen (bridging)
        'Oh': 'O',    # Oxygen (hydroxyl)
        'Ohmg': 'O',  # Oxygen (hydroxyl bound to Mg)
        'H': 'H'      # Hydrogen
    }
    
    # Try direct mapping first
    if atom_type in type_to_element:
        return type_to_element[atom_type]
    
    # Handle special cases like 'CA' which is calcium, not carbon
    if atom_type.upper() == 'CA':
        return 'Ca'
    
    # Try to match the first 1 or 2 characters to an element symbol
    match = re.match(r'([A-Z][a-z]?)', atom_type)
    if match:
        element = match.group(1)
        if element in ELEMENT_MASSES:
            return element
    
    # If no match, try the first character only
    if atom_type[0].upper() in ELEMENT_MASSES:
        return atom_type[0].upper()
    
    return ""


def get_mass_from_element(element: str) -> float:
    """
    Get the atomic mass for a given element symbol.
    
    Parameters
    ----------
    element : str
        Element symbol (e.g., 'C', 'O', 'H')
        
    Returns
    -------
    float
        Atomic mass in atomic mass units (amu)
    """
    return ELEMENT_MASSES.get(element, 0.0)


def get_vdw_radius(element: str) -> float:
    """
    Get the van der Waals radius for a given element symbol.
    
    Parameters
    ----------
    element : str
        Element symbol (e.g., 'C', 'O', 'H')
        
    Returns
    -------
    float
        Van der Waals radius in Angstroms
    """
    return VDW_RADII.get(element, 1.5)  # Default to 1.5 Å if element not found


def get_covalent_radius(element: str) -> float:
    """
    Get the covalent radius for a given element symbol.
    
    Parameters
    ----------
    element : str
        Element symbol (e.g., 'C', 'O', 'H')
        
    Returns
    -------
    float
        Covalent radius in Angstroms
    """
    return COVALENT_RADII.get(element, 0.7)  # Default to 0.7 Å if element not found


def assign_masses_from_types(atom_types: List[str]) -> np.ndarray:
    """
    Assign atomic masses based on atom types.
    
    Parameters
    ----------
    atom_types : List[str]
        List of atom type strings
        
    Returns
    -------
    np.ndarray
        Array of atomic masses
    """
    masses = np.zeros(len(atom_types))
    for i, atom_type in enumerate(atom_types):
        element = get_element_from_type(atom_type)
        masses[i] = get_mass_from_element(element)
    return masses


def assign_vdw_radii_from_types(atom_types: List[str]) -> np.ndarray:
    """
    Assign van der Waals radii based on atom types.
    
    Parameters
    ----------
    atom_types : List[str]
        List of atom type strings
        
    Returns
    -------
    np.ndarray
        Array of van der Waals radii
    """
    radii = np.zeros(len(atom_types))
    for i, atom_type in enumerate(atom_types):
        element = get_element_from_type(atom_type)
        radii[i] = get_vdw_radius(element)
    return radii


def mass_atom(system) -> None:
    """
    Assign atomic masses to atoms in an AtomSystem based on their names.
    Similar to the MATLAB mass_atom function in github/mholmboe/atom.
    
    Parameters
    ----------
    system : AtomSystem
        The molecular system containing atoms
    """
    # Define the mapping of atom types to masses
    mass_map = {
        'Mgo': ELEMENT_MASSES['Mg'],  # Magnesium
        'Si': ELEMENT_MASSES['Si'],    # Silicon
        'Al': ELEMENT_MASSES['Al'],    # Aluminum
        'Omg': ELEMENT_MASSES['O'],    # Oxygen (bridging)
        'Op': ELEMENT_MASSES['O'],     # Oxygen (protonated)
        'Ob': ELEMENT_MASSES['O'],     # Oxygen (bridging)
        'Oh': ELEMENT_MASSES['O'],     # Oxygen (hydroxyl)
        'Ohmg': ELEMENT_MASSES['O'],   # Oxygen (hydroxyl bound to Mg)
        'H': ELEMENT_MASSES['H']       # Hydrogen
    }
    
    # Assign masses to each atom
    for atom in system.atoms:
        # Try to get mass from direct mapping first
        mass = mass_map.get(atom.name)
        if mass is None:
            # If not in map, try to get element from name and then mass
            element = get_element_from_type(atom.name)
            mass = get_mass_from_element(element)
        
        # Assign the mass to the atom
        atom.mass = mass
