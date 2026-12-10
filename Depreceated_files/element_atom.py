import re

def element_atom(atom, water_O='Ow', water_H='Hw', revert_to_fftype=False):
    """
    Python version of the MATLAB function element_atom.m
    
    This function attempts to guess the chemical element for each atom
    by examining the atom's 'type' field. 
    It removes digits and quotation marks, then uses a series of 
    if/elif checks to map the 'type' to a chemical symbol (stored in 
    'element'). Finally, it overwrites 'type' with 'element'.
    
    Parameters
    ----------
    atom : list of dict
        Each dict must contain at least 'type' (string).
        This script also sets or uses 'fftype' and 'element'.
    water_O : str, optional
        The symbol to use for water oxygen, default 'Ow'.
    water_H : str, optional
        The symbol to use for water hydrogen, default 'Hw'.
    revert_to_fftype : bool, optional
        If True, each atom's 'type' is first reset to the value in 'fftype'
        (if present). This mimics the MATLAB code's "if nargin>3" branch.
    
    Returns
    -------
    atom : list of dict
        The same list of dicts, but each now has 'element' assigned and 
        'type' overwritten with that element symbol.
    
    Example
    -------
    >>> # Suppose you have imported a .gro file into `atom`,
    >>> # and you want to assign elements:
    >>> atom = element_atom(atom)
    >>> 
    >>> # If you have custom water O and H, do:
    >>> atom = element_atom(atom, water_O='O', water_H='H')
    >>> 
    >>> # If you also want to revert to previously saved fftype before assignment:
    >>> atom = element_atom(atom, revert_to_fftype=True)
    """
    # 1) Save original type to fftype (as the MATLAB code does: [atom.fftype] = atom.type)
    #    Only do this once if fftype isn't already set, to avoid overwriting user data.
    for a in atom:
        if 'fftype' not in a:
            a['fftype'] = a['type']
    
    # 2) If revert_to_fftype is True, set 'type' = 'fftype' before reassigning
    if revert_to_fftype:
        for a in atom:
            a['type'] = a.get('fftype', a['type'])
    
    # 3) Determine what to use as water oxygen or hydrogen if not passed
    #    (the MATLAB code sets default water_O='Ow' and water_H='Hw' if not provided)
    #    Already handled via function defaults water_O, water_H.
    
    # 4) Loop over each atom and assign 'element' based on 'type'
    for i, a in enumerate(atom):
        # a) Remove digits and double quotes from the 'type' string
        #    (MATLAB used regexprep(...,'[\d"]','')
        t = re.sub(r'[\d"]', '', a['type'])
        
        # We'll compare lowercase for strncmpi-like behavior
        t_lower = t.lower()
        
        # b) Check the series of conditions (mirroring the MATLAB code)
        #    We simply do a big chain of if/elif statements.
        
        # --- ALUMINUM (and a few special variants) ---
        if t_lower.startswith('ag'):
            element = 'Ag'
        elif t_lower.startswith('al'):
            element = 'Al'
        elif t_lower.startswith('ac'):
            element = 'Al'
        elif t_lower.startswith('ay'):
            element = 'Al'
        elif t_lower.startswith('at'):
            # The MATLAB code sets 'Alt' for 'at' (lines 37–38).
            element = 'Alt'
        elif t_lower.startswith('ao'):
            element = 'Al'
        elif len(t_lower) >= 1 and t_lower[0] == 'a':
            # If it simply starts with 'a' -> 'Al'
            element = 'Al'
        
        # --- ALL OTHER ELEMENTS ---
        elif t_lower.startswith('br'):
            element = 'Br'
        elif t_lower.startswith('ba'):
            element = 'Ba'
        elif t_lower.startswith('be'):
            element = 'Be'
        elif t_lower.startswith('b'):
            element = 'B'
        elif t_lower.startswith('ca'):
            element = 'Ca'
        elif t_lower.startswith('ce'):
            element = 'Ce'
        elif t_lower.startswith('cd'):
            element = 'Cd'
        elif t_lower.startswith('co'):
            element = 'Co'
        elif t_lower.startswith('cr'):
            element = 'Cr'
        elif t_lower.startswith('cs'):
            element = 'Cs'
        elif t_lower.startswith('cu'):
            element = 'Cu'
        elif t_lower.startswith('cl'):
            element = 'Cl'
        elif t_lower.startswith('c'):
            element = 'C'
        elif t_lower.startswith('dy'):
            element = 'Dy'
        elif t_lower.startswith('eu'):
            element = 'Eu'
        elif t_lower.startswith('er'):
            element = 'Er'
        elif t_lower.startswith('fe'):
            element = 'Fe'
        elif t_lower.startswith('f'):
            element = 'F'
        elif t_lower.startswith('gd'):
            element = 'Gd'
        elif t_lower.startswith('hf'):
            element = 'Hf'
        # The MATLAB code lumps 'H' and 'h' => 'H'
        elif t_lower.startswith('h'):
            element = 'H'
        elif t_lower.startswith('i'):
            element = 'I'
        
        # Water O/H special cases (matching 'OW', 'Wa', 'OHH', 'Ow', 'Hw')
        elif t_lower.startswith('ow'):
            element = water_O
        elif t_lower.startswith('wa'):
            element = water_O
        elif t_lower.startswith('ohh'):
            element = water_O
        elif t_lower.startswith('hw'):
            element = water_H
        
        elif t_lower.startswith('in'):
            element = 'In'
        elif t_lower.startswith('k'):
            element = 'K'
        elif t_lower.startswith('li'):
            element = 'Li'
        elif t_lower.startswith('la'):
            element = 'La'
        elif t_lower.startswith('lu'):
            element = 'Lu'
        elif t_lower.startswith('mg'):
            element = 'Mg'
        elif t_lower.startswith('mn'):
            element = 'Mn'
        elif t_lower.startswith('mo'):
            element = 'Mo'
        elif t_lower.startswith('na'):
            element = 'Na'
        elif t_lower.startswith('nd'):
            element = 'Nd'
        elif t_lower.startswith('ni'):
            element = 'Ni'
        elif t_lower.startswith('nh'):
            element = 'Nh'
        elif t_lower.startswith('nb'):
            element = 'Nb'
        elif t_lower.startswith('ne'):
            element = 'Ne'
        elif t_lower.startswith('no'):
            element = 'No'
        elif t_lower.startswith('n'):
            element = 'N'
        elif t_lower.startswith('o-h'):
            element = 'O'
        elif t_lower.startswith('oh'):
            # 'Oh' => 'O'
            element = 'O'
        elif t_lower.startswith('o'):
            element = 'O'
        elif t_lower.startswith('w'):
            # 'W' => 'W'
            element = 'W'
        elif t_lower.startswith('pb'):
            element = 'Pb'
        elif t_lower.startswith('pr'):
            element = 'Pr'
        elif t_lower.startswith('pu'):
            element = 'Pu'
        elif t_lower.startswith('pd'):
            element = 'Pd'
        elif t_lower.startswith('pt'):
            element = 'Pt'
        elif t_lower.startswith('p'):
            element = 'P'
        elif t_lower.startswith('rb'):
            element = 'Rb'
        elif t_lower.startswith('si'):
            element = 'Si'
        elif t_lower.startswith('sr'):
            element = 'Sr'
        elif t_lower.startswith('sm'):
            element = 'Sm'
        elif t_lower.startswith('sn'):
            element = 'Sn'
        elif t_lower.startswith('sy'):
            element = 'Si'
        elif t_lower.startswith('sc'):
            element = 'Si'
        elif t_lower.startswith('sit'):
            element = 'Si'
        elif t_lower.startswith('st'):
            element = 'Si'
        elif len(t_lower) >= 1 and t_lower[0] == 's':
            # If it starts with 's' => 'Si' in MATLAB logic
            # (But note it *also* checks an uppercase 'S' => 'S' a few lines below,
            #  so to replicate precisely we follow the exact order from the code.)
            element = 'Si'
        elif t_lower.startswith('s'):
            # The line "elseif strncmp(atom(i).type,{'S'},1); -> 'S'"
            # In the MATLAB code, 'S' with uppercase is matched by `strncmpi` anyway.
            element = 'S'
        elif t_lower.startswith('tl'):
            element = 'Tl'
        elif t_lower.startswith('ti'):
            element = 'Ti'
        elif t_lower.startswith('tb'):
            element = 'Tb'
        elif t_lower.startswith('th'):
            element = 'Th'
        elif t_lower.startswith('tm'):
            element = 'Tm'
        elif t_lower.startswith('u'):
            element = 'U'
        elif t_lower.startswith('v'):
            element = 'V'
        elif t_lower.startswith('xx'):
            element = 'XX'
        elif t_lower.startswith('x'):
            element = 'X'
        elif t_lower.startswith('yb'):
            element = 'Yb'
        elif t_lower.startswith('y'):
            element = 'Y'
        elif t_lower.startswith('zr'):
            element = 'Zr'
        elif t_lower.startswith('zn'):
            element = 'Zn'
        
        # c) Default case: 
        #    The MATLAB code sets the first character uppercase, second character (if any) lowercase.
        else:
            if len(t) == 0:
                # Corner case: empty string
                element = ''
            else:
                first_char = t[0].upper()
                if len(t) > 1:
                    second_char = t[1].lower()
                    element = first_char + second_char
                else:
                    element = first_char
        
        # Store the found element
        a['element'] = element
    
    # 5) After the loop, replace each atom's 'type' with 'element'
    for a in atom:
        a['type'] = a['element']
    
    return atom