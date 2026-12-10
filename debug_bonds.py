import atomipy as ap
import numpy as np
from atomipy.bond_angle import bond_angle
from atomipy.element import element as assign_elements

def main():
    # Load replicated structure from GRO file
    print("Loading replicated structure...")
    atoms, box_dim = ap.import_conf.gro("replicated_structure.gro")
    print(f"Loaded {len(atoms)} atoms")
    
    # Assign element information using the element function
    print("\nAssigning element information...")
    assign_elements(atoms)  # This will update each atom with its element type
    
    # Examine the coordinates and element types
    elements = {}
    for atom in atoms:
        element = atom.get('element', 'Unknown')
        elements[element] = elements.get(element, 0) + 1
    
    print("\nElement distribution:")
    for elem, count in elements.items():
        print(f"  {elem}: {count}")
    
    print(f"\nBox dimensions: {box_dim}")
    
    # Print a few example atoms
    print("\nSample atoms (first 3):")
    for i, atom in enumerate(atoms[:3], 1):
        print(f"  Atom {i}: ({atom.get('x', 'N/A')}, {atom.get('y', 'N/A')}, {atom.get('z', 'N/A')}), "
              f"Element: {atom.get('element', 'N/A')}, Type: {atom.get('type', 'N/A')}, "
              f"MolID: {atom.get('molid', 'N/A')}")
    
    # Debug with different parameter combinations to see what works
    print("\nTesting different bond_angle parameter combinations:")
    
    # Test 1: Default parameters
    print("1. Default params (rmaxH=1.2, rmaxM=2.45, same_element_bonds=False, same_molecule_only=True)")
    try:
        atoms1, bonds1, angles1 = bond_angle(atoms, box_dim)
        print(f"   Results: {len(bonds1)} bonds, {len(angles1)} angles")
    except Exception as e:
        print(f"   Error: {e}")
    
    # Test 2: Increased cutoffs
    print("2. Increased cutoffs (rmaxH=1.5, rmaxM=2.8, same_element_bonds=False, same_molecule_only=True)")
    try:
        atoms2, bonds2, angles2 = bond_angle(atoms, box_dim, rmaxH=1.5, rmaxM=2.8)
        print(f"   Results: {len(bonds2)} bonds, {len(angles2)} angles")
    except Exception as e:
        print(f"   Error: {e}")
    
    # Test 3: Allow different molecules
    print("3. Allow different molecules (rmaxH=1.2, rmaxM=2.45, same_element_bonds=False, same_molecule_only=False)")
    try:
        atoms3, bonds3, angles3 = bond_angle(atoms, box_dim, same_molecule_only=False)
        print(f"   Results: {len(bonds3)} bonds, {len(angles3)} angles")
    except Exception as e:
        print(f"   Error: {e}")
    
    # Test 4: Only different element bonds (correct for minerals)
    print("4. Only different element bonds (rmaxH=1.2, rmaxM=2.45, same_element_bonds=False, same_molecule_only=False)")
    try:
        atoms4, bonds4, angles4 = bond_angle(atoms, box_dim, same_element_bonds=False, same_molecule_only=False)
        print(f"   Results: {len(bonds4)} bonds, {len(angles4)} angles")
    except Exception as e:
        print(f"   Error: {e}")
    
    # Test 5: Increased cutoffs for H-O, Si-O, Al-O bonds
    print("5. Increased cutoffs (rmaxH=1.5, rmaxM=2.8, same_element_bonds=False, same_molecule_only=False)")
    try:
        atoms5, bonds5, angles5 = bond_angle(atoms, box_dim, rmaxH=1.5, rmaxM=2.8, 
                                          same_element_bonds=False, same_molecule_only=False)
        print(f"   Results: {len(bonds5)} bonds, {len(angles5)} angles")
        best_bonds = bonds5
        best_atoms = atoms5
    except Exception as e:
        print(f"   Error: {e}")
        best_bonds = []
        best_atoms = atoms
    
    # Additional test with very large cutoffs to see if any bonds can be detected
    print("6. Large cutoffs (rmaxH=2.0, rmaxM=3.5, same_element_bonds=False, same_molecule_only=False)")
    try:
        atoms6, bonds6, angles6 = bond_angle(atoms, box_dim, rmaxH=2.0, rmaxM=3.5, 
                                          same_element_bonds=False, same_molecule_only=False)
        print(f"   Results: {len(bonds6)} bonds, {len(angles6)} angles")
        if len(bonds6) > len(best_bonds):
            best_bonds = bonds6
            best_atoms = atoms6
    except Exception as e:
        print(f"   Error: {e}")
    
    # Check molecule IDs in the replicated structure
    molids = set()
    for atom in atoms:
        molid = atom.get('molid')
        if molid is not None:
            molids.add(molid)
    
    print(f"\nNumber of unique molecule IDs in structure: {len(molids)}")
    print(f"Molecule IDs: {sorted(list(molids)[:10])}{'...' if len(molids) > 10 else ''}")
    
    # If we found bonds, print details of the first few
    if best_bonds:
        print(f"\nDetails of first 5 bonds found in best test (out of {len(best_bonds)} total):")
        for i, bond in enumerate(best_bonds[:5]):
            atom1_idx = int(bond[0])
            atom2_idx = int(bond[1])
            if 0 <= atom1_idx < len(best_atoms) and 0 <= atom2_idx < len(best_atoms):
                atom1 = best_atoms[atom1_idx]
                atom2 = best_atoms[atom2_idx]
                print(f"  Bond {i+1}: {atom1.get('element', 'N/A')}-{atom2.get('element', 'N/A')} "
                      f"(distance: {bond[2]:.3f}Å)")
                print(f"    Atom1: ({atom1.get('x', 'N/A')}, {atom1.get('y', 'N/A')}, {atom1.get('z', 'N/A')})")
                print(f"    Atom2: ({atom2.get('x', 'N/A')}, {atom2.get('y', 'N/A')}, {atom2.get('z', 'N/A')})")
                print(f"    MolIDs: {atom1.get('molid', 'N/A')} and {atom2.get('molid', 'N/A')}")
            else:
                print(f"  Bond {i+1}: Invalid atom indices {atom1_idx}, {atom2_idx}")
    else:
        print("\nNo bonds were found with any parameter combination")

if __name__ == "__main__":
    main()
