import numpy as np

def cell2box_dim(cell):
    """
    Transforms a list of cell parameters into box dimensions.

    Parameters:
        cell (list or array): A list with 6 elements [a, b, c, alpha, beta, gamma],
                              where a, b, c are cell lengths and alpha, beta, gamma
                              are angles in degrees.

    Returns:
        list: A list with 3 or 9 elements representing the box dimensions.
              - If the angles result in an orthogonal box, returns [lx, ly, lz].
              - Otherwise, returns [lx, ly, lz, 0, 0, xy, 0, xz, yz].
    
    Example:
        >>> cell = [10, 10, 10, 90, 90, 90]
        >>> cell2box_dim(cell)
        [10, 10, 10]
    """
    a, b, c, alpha, beta, gamma = cell
    lx = a
    xy = b * np.cos(np.radians(gamma))
    ly = np.sqrt(b**2 - xy**2)
    xz = c * np.cos(np.radians(beta))
    yz = (b * c * np.cos(np.radians(alpha)) - xy * xz) / ly
    lz = np.sqrt(c**2 - xz**2 - yz**2)
    
    box_dim = [lx, ly, lz, 0, 0, xy, 0, xz, yz]
    box_dim = [0 if -1e-5 < x < 1e-5 else x for x in box_dim]
    
    if sum(abs(x) for x in box_dim[3:]) < 1e-4:
        return box_dim[:3]
    return box_dim
