def update_atom(atom, new_molid=None):
    """
    Updates or merges atom dictionaries and reassigns the 'molid' and 'index' fields.

    This function can handle:
      1) A single list of atom dictionaries (each dict has at least 'molid' and 'resname').
      2) A list of such lists, which it will merge into one.

    Parameters
    ----------
    atom : list or list of lists
        - Either a single list of atom dictionaries, e.g.:
          [{'molid': 1, 'resname': 'H2O', 'index': 1}, ...]
        - Or a list of such lists to concatenate, e.g.:
          [[{...}, {...}], [{...}, {...}], ...]
    new_molid : int, optional
        If provided, all atoms' 'molid' values are overwritten with this integer.

    Returns
    -------
    merged_atom_list : list
        A single list of atom dictionaries with updated 'molid' and 'index' fields.

    Notes
    -----
    - 'molid' is incremented when consecutive atoms differ in either 'molid' or 'resname'.
    - 'index' is assigned as i % 100000 (1-based) for each atom i.
    - Extra keys in any sublist that do not appear in all sublists are removed.

    Example
    -------
    >>> # Single list of atoms
    >>> atoms = [{'molid': 1, 'resname': 'H2O', 'index': 1},
    ...          {'molid': 1, 'resname': 'H2O', 'index': 2},
    ...          {'molid': 2, 'resname': 'Na', 'index': 3}]
    >>> updated = update_atom(atoms)
    >>> # Merging multiple lists
    >>> atoms_list_1 = [{'molid': 1, 'resname': 'H2O'}, {'molid': 1, 'resname': 'H2O'}]
    >>> atoms_list_2 = [{'molid': 1, 'resname': 'Na'}, {'molid': 1, 'resname': 'Na'}]
    >>> merged = update_atom([atoms_list_1, atoms_list_2])
    >>> print(len(merged))
    4
    """
    # 1) Flatten if we have a list of lists
    if isinstance(atom, list) and len(atom) > 0:
        # Check if first element is itself a list of atoms (nested)
        if all(isinstance(a, list) for a in atom):
            # Flatten the list of lists into a single list
            flat_atoms = []
            for sublist in atom:
                # Skip empty sublists
                if len(sublist) > 0:
                    flat_atoms.extend(sublist)
            atom = flat_atoms

    # If we ended up with an empty list, return immediately
    if not atom:
        return []

    # 2) Ensure all atoms have the same set of keys (take intersection)
    #    Remove fields not in that intersection for each atom
    intersect_keys = set(atom[0].keys())
    for a in atom[1:]:
        intersect_keys &= set(a.keys())
    for a in atom:
        extra_keys = set(a.keys()) - intersect_keys
        for k in extra_keys:
            del a[k]

    # 3) Update molid and index
    #    - If 'molid' or 'resname' changes from one atom to the next, increment molid
    n_atoms = len(atom)
    # Start the 'nmol' counter from 1
    nmol = 1
    atom[0]['molid'] = 1  # First atom belongs to molid=1
    atom[0]['index'] = 1  # (1-based index, mod 100000)

    for i in range(1, n_atoms):
        prev_molid = atom[i - 1].get('molid', 1)
        curr_molid = atom[i].get('molid', prev_molid)
        prev_res = atom[i - 1].get('resname', '')
        curr_res = atom[i].get('resname', '')

        # If either molid or resname changes, increment nmol
        if (curr_molid != prev_molid) or (curr_res != prev_res):
            nmol += 1
            atom[i]['molid'] = nmol
        else:
            # Same 'molid' as previous
            atom[i]['molid'] = prev_molid

        # Update index (use 1-based i, then mod 100000)
        atom[i]['index'] = (i + 1) % 100000

    # 4) If new_molid is specified, overwrite 'molid' for all
    if new_molid is not None:
        for a in atom:
            a['molid'] = new_molid

    return atom
