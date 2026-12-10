import numpy as np

def box_dim2cell(box_dim):
    """
    Transforms a box-dimension list (length 3, 6, or 9) to a cell list 
    [a, b, c, alpha, beta, gamma].

    Parameters:
        box_dim (list or array): 
            - 3 elements: [lx, ly, lz] (orthogonal box)
            - 6 elements: [a, b, c, alpha, beta, gamma] (cell parameters directly)
            - 9 elements: [lx, ly, lz, 0, 0, xy, 0, xz, yz] (triclinic box)

    Returns:
        list: [a, b, c, alpha, beta, gamma] where angles are in degrees.
              Returns an empty list if the input is invalid.

    Example:
        >>> box_dim = [10, 10, 10]
        >>> box_dim2cell(box_dim)
        [10, 10, 10, 90.0, 90.0, 90.0]
    """
    # Convert to numpy array for convenience
    box_dim = np.array(box_dim, dtype=float)

    # If 9 elements, check if we should reduce to 3
    if box_dim.size == 9:
        # Zero out very small values
        box_dim[np.abs(box_dim) < 1e-5] = 0.0
        # If the sum of the absolute values from index 3 onward is small, reduce to 3
        if np.sum(np.abs(box_dim[3:])) < 1e-4:
            box_dim = box_dim[:3]
    
    if box_dim.size == 3:
        # Orthogonal box
        lx, ly, lz = box_dim
        a, b, c = lx, ly, lz
        alpha, beta, gamma = 90.0, 90.0, 90.0
        cell = [a, b, c, alpha, beta, gamma]
    
    elif box_dim.size == 6:
        # Directly [a, b, c, alpha, beta, gamma]
        cell = box_dim.tolist()
    
    elif box_dim.size == 9:
        # Triclinic box
        lx, ly, lz = box_dim[0], box_dim[1], box_dim[2]
        xy, xz, yz = box_dim[5], box_dim[7], box_dim[8]
        
        a = lx
        b = np.sqrt(ly**2 + xy**2)
        c = np.sqrt(lz**2 + xz**2 + yz**2)
        
        # Avoid division by zero
        if b*c == 0:
            return []
        
        alpha = np.degrees(np.arccos((ly*yz + xy*xz) / (b*c)))
        beta  = np.degrees(np.arccos(xz / c)) if c != 0 else 0
        gamma = np.degrees(np.arccos(xy / b)) if b != 0 else 0
        
        cell = [a, b, c, alpha, beta, gamma]
    
    else:
        print("No proper box_dim information provided.")
        return []
    
    return list(cell)
