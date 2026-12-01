"""Nucleic-acid (DNA / RNA) helix builder.

Builds all-atom, hydrogen-complete, single- or double-stranded DNA and RNA
helices from a one-letter sequence, in the spirit of the "Insert DNA/RNA"
tool of Avogadro 1.x (DNA or RNA, A/B helix presets, adjustable bases per
turn, single or double strand). This is an independent implementation:

* Base geometry: the standard reference-frame base coordinates of
  Olson et al., J. Mol. Biol. 313 (2001) 229-237 (the 3DNA convention:
  origin at the base-pair centre, x toward the major groove, y toward the
  strand-I backbone, z along strand I 5'->3').
* Sugar-phosphate backbone: built from standard bond lengths / angles
  (Parkinson et al., Acta Cryst. D52 (1996) 57-64) and target torsions, then
  refined by least squares so that consecutive nucleotides related by the
  requested helical screw (rise, twist, x-displacement, inclination) are
  joined by a proper O3'-P linkage. Fitted backbones are cached per
  (base, form, helix parameters).
* Hydrogens are placed geometrically.

Atom and residue names follow the PDB v3 conventions (``DA``, ``DT`` ... for
DNA; ``A``, ``U`` ... for RNA; terminal hydrogens ``HO5'`` / ``HO3'``), so a
written PDB goes straight into ``gmx pdb2gmx``, tleap or OpenMM. Termini carry
5'-OH and 3'-OH (no terminal phosphate). With ``periodic=True`` the helix is
infinite along z (see ``atomipy.nucleic_top`` for periodic GROMACS topologies).

Typical use::

    import atomipy as ap
    atoms, Box = ap.build_nucleic('ATGCGCAT')                 # B-DNA duplex
    atoms, Box = ap.build_nucleic('GGCAUC', kind='rna')        # A-RNA duplex
    atoms, Box = ap.build_nucleic('ACGT', double_stranded=False, form='A')
    ap.write_pdb(atoms, Box, 'dna.pdb')
"""
import functools

import numpy as np

# ---------------------------------------------------------------------------
# Standard base geometry (Olson et al. 2001), heavy atoms incl. C1'.
# ---------------------------------------------------------------------------
_BASE_XYZ = {
    'A': {"C1'": (-2.479, 5.346, 0.0), 'N9': (-1.291, 4.498, 0.0), 'C8': (0.024, 4.897, 0.0),
          'N7': (0.877, 3.902, 0.0), 'C5': (0.071, 2.771, 0.0), 'C6': (0.369, 1.398, 0.0),
          'N6': (1.611, 0.909, 0.0), 'N1': (-0.668, 0.532, 0.0), 'C2': (-1.912, 1.023, 0.0),
          'N3': (-2.320, 2.290, 0.0), 'C4': (-1.267, 3.124, 0.0)},
    'G': {"C1'": (-2.477, 5.399, 0.0), 'N9': (-1.289, 4.551, 0.0), 'C8': (0.023, 4.962, 0.0),
          'N7': (0.870, 3.969, 0.0), 'C5': (0.071, 2.833, 0.0), 'C6': (0.424, 1.460, 0.0),
          'O6': (1.554, 0.955, 0.0), 'N1': (-0.700, 0.641, 0.0), 'C2': (-1.999, 1.087, 0.0),
          'N2': (-2.949, 0.139, -0.001), 'N3': (-2.342, 2.364, 0.001), 'C4': (-1.265, 3.177, 0.0)},
    'C': {"C1'": (-2.477, 5.402, 0.0), 'N1': (-1.285, 4.542, 0.0), 'C2': (-1.472, 3.158, 0.0),
          'O2': (-2.628, 2.709, 0.001), 'N3': (-0.391, 2.344, 0.0), 'C4': (0.837, 2.868, 0.0),
          'N4': (1.875, 2.027, 0.001), 'C5': (1.056, 4.275, 0.0), 'C6': (-0.023, 5.068, 0.0)},
    'T': {"C1'": (-2.481, 5.354, 0.0), 'N1': (-1.284, 4.500, 0.0), 'C2': (-1.462, 3.135, 0.0),
          'O2': (-2.562, 2.608, 0.0), 'N3': (-0.298, 2.407, 0.0), 'C4': (0.994, 2.897, 0.0),
          'O4': (1.944, 2.119, 0.0), 'C5': (1.106, 4.338, 0.0), 'C7': (2.466, 4.961, 0.001),
          'C6': (-0.024, 5.057, 0.0)},
    'U': {"C1'": (-2.481, 5.354, 0.0), 'N1': (-1.284, 4.500, 0.0), 'C2': (-1.462, 3.135, 0.0),
          'O2': (-2.562, 2.608, 0.0), 'N3': (-0.298, 2.407, 0.0), 'C4': (0.994, 2.897, 0.0),
          'O4': (1.944, 2.119, 0.0), 'C5': (1.106, 4.338, 0.0), 'C6': (-0.024, 5.057, 0.0)},
}

_BASE_BONDS = {
    'A': [("C1'", 'N9'), ('N9', 'C8'), ('C8', 'N7'), ('N7', 'C5'), ('C5', 'C6'), ('C6', 'N6'),
          ('C6', 'N1'), ('N1', 'C2'), ('C2', 'N3'), ('N3', 'C4'), ('C4', 'C5'), ('C4', 'N9')],
    'G': [("C1'", 'N9'), ('N9', 'C8'), ('C8', 'N7'), ('N7', 'C5'), ('C5', 'C6'), ('C6', 'O6'),
          ('C6', 'N1'), ('N1', 'C2'), ('C2', 'N2'), ('C2', 'N3'), ('N3', 'C4'), ('C4', 'C5'),
          ('C4', 'N9')],
    'C': [("C1'", 'N1'), ('N1', 'C2'), ('C2', 'O2'), ('C2', 'N3'), ('N3', 'C4'), ('C4', 'N4'),
          ('C4', 'C5'), ('C5', 'C6'), ('C6', 'N1')],
    'T': [("C1'", 'N1'), ('N1', 'C2'), ('C2', 'O2'), ('C2', 'N3'), ('N3', 'C4'), ('C4', 'O4'),
          ('C4', 'C5'), ('C5', 'C7'), ('C5', 'C6'), ('C6', 'N1')],
    'U': [("C1'", 'N1'), ('N1', 'C2'), ('C2', 'O2'), ('C2', 'N3'), ('N3', 'C4'), ('C4', 'O4'),
          ('C4', 'C5'), ('C5', 'C6'), ('C6', 'N1')],
}

_SUGAR_BONDS = [("C1'", "O4'"), ("C1'", "C2'"), ("C2'", "C3'"), ("C3'", "C4'"), ("C4'", "O4'"),
                ("C4'", "C5'"), ("C5'", "O5'"), ("O5'", 'P'), ('P', 'OP1'), ('P', 'OP2'),
                ("C3'", "O3'")]

_COMPLEMENT = {'dna': {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'},
               'rna': {'A': 'U', 'U': 'A', 'G': 'C', 'C': 'G'}}

# Ideal internal geometry (Parkinson et al. 1996; Gelbin et al. 1996), deg / Angstrom.
_BOND = {("C1'", "O4'"): 1.420, ("C1'", "C2'"): 1.521, ("C2'", "C3'"): 1.522,
         ("C3'", "C4'"): 1.527, ("C4'", "O4'"): 1.446, ("C4'", "C5'"): 1.510,
         ("C5'", "O5'"): 1.427, ("O5'", 'P'): 1.593, ('P', 'OP1'): 1.485, ('P', 'OP2'): 1.485,
         ("C3'", "O3'"): 1.431, ("C2'", "O2'"): 1.413, ("O3'", 'P+'): 1.607}

# Helix presets: rise (A/bp), twist (deg/bp), x-displacement (A), inclination (deg),
# sugar pucker (pseudorotation phase, amplitude) and backbone torsion targets.
FORMS = {
    'B': dict(rise=3.38, twist=36.0, xdisp=0.0, incl=0.0, pucker=(155.0, 36.0),
              torsions=dict(alpha=-63.0, beta=171.0, gamma=54.0, epsilon=-169.0,
                            zeta=-108.0, chi=-110.0)),
    'A': dict(rise=2.56, twist=32.7, xdisp=-4.5, incl=20.0, pucker=(15.0, 38.0),
              torsions=dict(alpha=-68.0, beta=178.0, gamma=54.0, epsilon=-153.0,
                            zeta=-71.0, chi=-158.0)),
    'RNA': dict(rise=2.81, twist=32.7, xdisp=-4.4, incl=16.0, pucker=(15.0, 38.0),
                torsions=dict(alpha=-68.0, beta=178.0, gamma=54.0, epsilon=-153.0,
                              zeta=-71.0, chi=-158.0)),
}

# Signed-volume chirality, vol(center; a, b, c) = (a-X).((b-X)x(c-X)), checked against
# the AMBER OL15/OL3 residue libraries (D-(deoxy)ribose, beta-anomer).
_CHIRAL = [("C1'", "O4'", 'N*', "C2'", -1), ("C3'", "C4'", "O3'", "C2'", -1),
           ("C4'", "O4'", "C3'", "C5'", -1)]
_CHIRAL_RNA = [("C2'", "C1'", "C3'", "O2'", -1)]


# ---------------------------------------------------------------------------
# Geometry helpers
# ---------------------------------------------------------------------------
def _unit(v):
    return v / np.linalg.norm(v)


def _place(a, b, c, bond, angle, torsion):
    """NeRF: position of d with |cd|=bond, angle(b,c,d)=angle, dihedral(a,b,c,d)=torsion."""
    angle, torsion = np.radians(angle), np.radians(torsion)
    bc = _unit(c - b)
    n = _unit(np.cross(b - a, bc))
    m = np.cross(n, bc)
    d2 = np.array([-bond * np.cos(angle),
                   bond * np.sin(angle) * np.cos(torsion),
                   bond * np.sin(angle) * np.sin(torsion)])
    return c + d2[0] * bc + d2[1] * m + d2[2] * n


def _angle(a, b, c):
    u, v = a - b, c - b
    return np.arctan2(np.linalg.norm(np.cross(u, v)), np.dot(u, v))


def _dihedral(a, b, c, d):
    b0, b1, b2 = a - b, c - b, d - c
    b1n = _unit(b1)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    return np.arctan2(np.dot(np.cross(b1n, v), w), np.dot(v, w))


def _chiral_volume(x, a, b, c):
    return np.dot(a - x, np.cross(b - x, c - x))


def _rot_x(deg):
    t = np.radians(deg)
    return np.array([[1, 0, 0], [0, np.cos(t), -np.sin(t)], [0, np.sin(t), np.cos(t)]])


def _rot_z(deg):
    t = np.radians(deg)
    return np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]])


def _frame(k, helix):
    """Rotation and origin mapping base-frame coords of base pair k into helix coords."""
    rise, twist, xdisp, incl = helix
    rz = _rot_z(k * twist)
    rot = rz @ _rot_x(incl)
    origin = rz @ np.array([xdisp, 0.0, 0.0]) + np.array([0.0, 0.0, k * rise])
    return rot, origin


_MIRROR = np.diag([1.0, -1.0, -1.0])  # strand-II base frame = strand-I frame rotated 180 deg about x


def _glyco(base):
    """(glycosidic N, reference ring atom for chi) for a base letter."""
    return ('N9', 'C4') if base in 'AG' else ('N1', 'C2')


# ---------------------------------------------------------------------------
# Backbone fitting
# ---------------------------------------------------------------------------
def _initial_backbone(base, rna, form):
    """Internal-coordinate guess for the sugar-phosphate atoms (base frame)."""
    X = {k: np.array(v, float) for k, v in _BASE_XYZ[base].items()}
    n_atom, ref = _glyco(base)
    tor = form['torsions']
    phase, amp = form['pucker']
    nu = [amp * np.cos(np.radians(phase + 144.0 * (j - 2))) for j in range(5)]
    delta = 135.0 if phase > 90 else 82.0

    best = None
    for s1 in (1, -1):
        for s2 in (1, -1):
            for s3 in (1, -1):
                G = dict(X)
                G["O4'"] = _place(G[ref], G[n_atom], G["C1'"], 1.420, 108.0, tor['chi'])
                G["C2'"] = _place(G[ref], G[n_atom], G["C1'"], 1.521, 114.0,
                                  tor['chi'] + s1 * 120.0)
                G["C4'"] = _place(G["C2'"], G["C1'"], G["O4'"], 1.446, 109.8, nu[0])
                G["C3'"] = _place(G["O4'"], G["C1'"], G["C2'"], 1.522, 102.5, nu[1])
                G["C5'"] = _place(G["C2'"], G["C3'"], G["C4'"], 1.510, 115.0,
                                  _deg(_dihedral(G["C2'"], G["C3'"], G["C4'"], G["O4'"]))
                                  + s2 * 120.0)
                G["O3'"] = _place(G["C5'"], G["C4'"], G["C3'"], 1.431, 110.5, delta)
                G["O5'"] = _place(G["C3'"], G["C4'"], G["C5'"], 1.427, 110.2, tor['gamma'])
                G['P'] = _place(G["C4'"], G["C5'"], G["O5'"], 1.593, 120.9, tor['beta'])
                G['OP1'] = _place(G["C4'"], G["O5'"], G['P'], 1.485, 108.0, 60.0)
                G['OP2'] = _place(G["C4'"], G["O5'"], G['P'], 1.485, 108.0, -60.0)
                if rna:
                    G["O2'"] = _place(G["C4'"], G["C3'"], G["C2'"], 1.413, 112.0,
                                      _deg(_dihedral(G["C4'"], G["C3'"], G["C2'"], G["C1'"]))
                                      + s3 * 120.0)
                elif s3 == -1:
                    continue
                if _chirality_ok(G, base, rna):
                    best = G
                    break
            if best:
                break
        if best:
            break
    if best is None:
        raise RuntimeError('Could not build an initial nucleotide with D-sugar chirality')
    return best


def _deg(rad):
    return float(np.degrees(rad))


def _chirality_ok(G, base, rna):
    n_atom, _ = _glyco(base)
    checks = _CHIRAL + (_CHIRAL_RNA if rna else [])
    for c, a, b, d, sign in checks:
        a, b = (n_atom if q == 'N*' else q for q in (a, b))
        if np.sign(_chiral_volume(G[c], G[a], G[b], G[d])) != sign:
            return False
    return True


def _restraints(base, rna, form):
    """Bond / angle / torsion restraint lists. Atom refs are (name, offset) with offset +1
    meaning the next nucleotide along strand I."""
    n_atom, ref = _glyco(base)
    bonds = [((a, 0), (b, 0), d) for (a, b), d in _BOND.items() if b != 'P+']
    if not rna:
        bonds = [b for b in bonds if b[1][0] != "O2'"]
    bonds.append(((n_atom, 0), ("C1'", 0), 1.468 if base in 'AG' else 1.473))
    bonds.append((("O3'", 0), ('P', 1), _BOND[("O3'", 'P+')]))

    ang = [("C4'", "O4'", "C1'", 109.8), ("O4'", "C1'", "C2'", 106.0), ("C1'", "C2'", "C3'", 102.6),
           ("C2'", "C3'", "C4'", 102.8), ("C3'", "C4'", "O4'", 105.8), ("O4'", "C1'", n_atom, 108.2),
           ("C2'", "C1'", n_atom, 114.0), ("C5'", "C4'", "O4'", 109.4),
           ("C5'", "C4'", "C3'", 115.0), ("C4'", "C3'", "O3'", 110.5),
           ("C2'", "C3'", "O3'", 110.5), ("C4'", "C5'", "O5'", 110.2),
           ("C5'", "O5'", 'P', 120.9), ("O5'", 'P', 'OP1', 108.1), ("O5'", 'P', 'OP2', 108.3),
           ('OP1', 'P', 'OP2', 119.6)]
    if rna:
        ang += [("C1'", "C2'", "O2'", 110.6), ("C3'", "C2'", "O2'", 113.3)]
    angles = [((a, 0), (b, 0), (c, 0), t) for a, b, c, t in ang]
    angles += [(("C3'", 0), ("O3'", 0), ('P', 1), 119.7), (("O3'", 0), ('P', 1), ("O5'", 1), 104.0),
               (("O3'", 0), ('P', 1), ('OP1', 1), 108.0), (("O3'", 0), ('P', 1), ('OP2', 1), 108.0)]

    tor = form['torsions']
    phase, amp = form['pucker']
    nu = [amp * np.cos(np.radians(phase + 144.0 * (j - 2))) for j in range(5)]
    ring = [("C4'", "O4'", "C1'", "C2'"), ("O4'", "C1'", "C2'", "C3'"), ("C1'", "C2'", "C3'", "C4'"),
            ("C2'", "C3'", "C4'", "O4'"), ("C3'", "C4'", "O4'", "C1'")]
    torsions = [(tuple((n, 0) for n in r), nu[j], 4.0) for j, r in enumerate(ring)]
    torsions += [
        (((ref, 0), (n_atom, 0), ("C1'", 0), ("O4'", 0)), tor['chi'], 15.0),
        ((("O5'", 0), ("C5'", 0), ("C4'", 0), ("C3'", 0)), tor['gamma'], 20.0),
        ((('P', 0), ("O5'", 0), ("C5'", 0), ("C4'", 0)), tor['beta'], 25.0),
        ((("C4'", 0), ("C3'", 0), ("O3'", 0), ('P', 1)), tor['epsilon'], 25.0),
        ((("C3'", 0), ("O3'", 0), ('P', 1), ("O5'", 1)), tor['zeta'], 25.0),
        ((("O3'", 0), ('P', 1), ("O5'", 1), ("C5'", 1)), tor['alpha'], 25.0),
    ]
    # Keep the two non-bridging oxygens staggered around O3'-P (prevents eclipsing).
    torsions += [((("C3'", 0), ("O3'", 0), ('P', 1), ('OP1', 1)), tor['zeta'] + 120.0, 30.0),
                 ((("C3'", 0), ("O3'", 0), ('P', 1), ('OP2', 1)), tor['zeta'] - 120.0, 30.0)]
    return bonds, angles, torsions


@functools.lru_cache(maxsize=64)
def _fit_backbone(base, rna, helix, form_key):
    """Least-squares fit of the sugar-phosphate atoms of one nucleotide (base frame) such
    that the nucleotide and its helical-screw image are properly linked."""
    from scipy.optimize import least_squares

    form = FORMS[form_key]
    G0 = _initial_backbone(base, rna, form)
    free = ["C2'", "C3'", "C4'", "O4'", "C5'", "O5'", 'P', 'OP1', 'OP2', "O3'"]
    if rna:
        free.append("O2'")
    fixed = {k: np.array(v, float) for k, v in _BASE_XYZ[base].items()}
    bonds, angles, torsions = _restraints(base, rna, form)

    rot0, org0 = _frame(0, helix)
    rot1, org1 = _frame(1, helix)
    # Transform taking strand-I helix coords of residue 0 into residue 1 (via base frame).
    step_r = rot1 @ rot0.T
    step_t = org1 - step_r @ org0

    # Neighbours used for clash checking (rotations/origins in base frame of residue 0).
    neigh = []
    for k in (-2, -1, 1, 2):
        rk, ok = _frame(k, helix)
        neigh.append(('I', k, rot0.T @ rk, rot0.T @ (ok - org0)))
    for k in (-2, -1, 0, 1, 2):
        rk, ok = _frame(k, helix)
        neigh.append(('II', k, rot0.T @ rk @ _MIRROR, rot0.T @ (ok - org0)))
    heavy_names = list(fixed) + free

    # Exclusions for linked neighbours (within three bonds across the O3'-P link).
    excl_prev = {"P", "OP1", "OP2", "O5'", "C5'"}       # atoms of residue 0 near residue -1
    excl_next = {"O3'", "C3'", "C4'", "C2'"}            # atoms of residue 0 near residue +1

    def unpack(x):
        G = dict(fixed)
        for i, n in enumerate(free):
            G[n] = x[3 * i:3 * i + 3]
        return G

    def get(G, ref):
        name, off = ref
        p = G[name]
        if off == 0:
            return p
        return rot0.T @ (step_r @ (rot0 @ p + org0) + step_t - org0)

    def residuals(x):
        G = unpack(x)
        r = []
        for a, b, d0 in bonds:
            r.append((np.linalg.norm(get(G, a) - get(G, b)) - d0) / 0.01)
        for a, b, c, t0 in angles:
            r.append((_deg(_angle(get(G, a), get(G, b), get(G, c))) - t0) / 1.5)
        for refs, t0, sig in torsions:
            t = _dihedral(*(get(G, q) for q in refs))
            r.append(2.0 * np.sin((t - np.radians(t0)) / 2.0) / np.radians(sig))
        own = np.array([G[n] for n in free])
        for strand, k, rk, ok in neigh:
            for n in heavy_names:
                q = rk @ G[n] + ok
                d = np.linalg.norm(own - q, axis=1)
                for i, fn in enumerate(free):
                    if strand == 'I' and k == 1 and fn in excl_next and n in excl_prev:
                        continue
                    if strand == 'I' and k == -1 and fn in excl_prev and n in excl_next:
                        continue
                    r.append(min(0.0, d[i] - 3.0) / 0.05)
        return np.array(r)

    x0 = np.concatenate([G0[n] for n in free])
    sol = least_squares(residuals, x0, method='trf', x_scale=0.1, max_nfev=4000)
    G = unpack(sol.x)
    if not _chirality_ok(G, base, rna):
        raise RuntimeError('Backbone fit inverted a sugar stereocentre; try other helix parameters')
    return {k: np.array(v) for k, v in G.items()}


# ---------------------------------------------------------------------------
# Hydrogens
# ---------------------------------------------------------------------------
def _add_hydrogens(G, base, rna, five_term, three_term, phosphate5=False, alpha=-63.0):
    """Return ordered list of (name, xyz) incl. hydrogens for one nucleotide (base frame).

    A 5'-terminal residue gets a 5'-OH (HO5'), or with ``phosphate5`` a protonated
    5'-monophosphate: P, OP1, OP2 kept, plus OP3 placed where the previous O3' would be
    (torsion C5'-O5'-P-OP3 = alpha) and its hydrogen HOP3."""
    H = {}
    n_atom, _ = _glyco(base)

    def ch(center, a, b, c, d=1.09):
        x = G[center]
        v = _unit(x - G[a]) + _unit(x - G[b]) + _unit(x - G[c])
        return x + d * _unit(v)

    def ch2(center, a, b, d=1.09):
        x = G[center]
        u = _unit(_unit(x - G[a]) + _unit(x - G[b]))
        n = _unit(np.cross(G[a] - x, G[b] - x))
        h = np.radians(109.5 / 2.0)
        return x + d * (u * np.cos(h) + n * np.sin(h)), x + d * (u * np.cos(h) - n * np.sin(h))

    def sp2(center, a, b, d):
        x = G[center]
        return x + d * _unit(_unit(x - G[a]) + _unit(x - G[b]))

    def named_pair(center, a, b, h_first, h_second):
        h1, h2 = ch2(center, a, b)
        if np.sign(_chiral_volume(G[center], G[a], G[b], h1)) > 0:
            H[h_first], H[h_second] = h1, h2
        else:
            H[h_first], H[h_second] = h2, h1

    named_pair("C5'", "O5'", "C4'", "H5'", "H5''")
    H["H4'"] = ch("C4'", "O4'", "C3'", "C5'")
    H["H3'"] = ch("C3'", "C4'", "C2'", "O3'")
    H["H1'"] = ch("C1'", "O4'", "C2'", n_atom)
    if rna:
        H["H2'"] = ch("C2'", "C1'", "C3'", "O2'")
        H["HO2'"] = _place(G["C1'"], G["C2'"], G["O2'"], 0.96, 109.5, 180.0)
    else:
        named_pair("C2'", "C1'", "C3'", "H2'", "H2''")
    if five_term and phosphate5:
        G = dict(G)
        G['OP3'] = _place(G["C5'"], G["O5'"], G['P'], 1.610, 102.6, alpha)
        H['HOP3'] = _place(G["O5'"], G['P'], G['OP3'], 0.96, 108.5, 180.0)
    elif five_term:
        H["HO5'"] = _place(G["C4'"], G["C5'"], G["O5'"], 0.96, 109.5, 180.0)
    if three_term:
        H["HO3'"] = _place(G["C4'"], G["C3'"], G["O3'"], 0.96, 109.5, 180.0)

    if base in 'AG':
        H['H8'] = sp2('C8', 'N7', 'N9', 1.08)
    if base == 'A':
        H['H2'] = sp2('C2', 'N1', 'N3', 1.08)
        H['H61'] = _place(G['C5'], G['C6'], G['N6'], 1.01, 120.0, 180.0)   # cis to N1
        H['H62'] = _place(G['N1'], G['C6'], G['N6'], 1.01, 120.0, 180.0)   # cis to C5
    elif base == 'G':
        H['H1'] = sp2('N1', 'C2', 'C6', 1.01)
        H['H21'] = _place(G['N3'], G['C2'], G['N2'], 1.01, 120.0, 180.0)   # cis to N1
        H['H22'] = _place(G['N1'], G['C2'], G['N2'], 1.01, 120.0, 180.0)   # cis to N3
    elif base == 'C':
        H['H6'] = sp2('C6', 'N1', 'C5', 1.08)
        H['H5'] = sp2('C5', 'C4', 'C6', 1.08)
        H['H41'] = _place(G['C5'], G['C4'], G['N4'], 1.01, 120.0, 180.0)   # cis to N3
        H['H42'] = _place(G['N3'], G['C4'], G['N4'], 1.01, 120.0, 180.0)   # cis to C5
    else:  # T, U
        H['H6'] = sp2('C6', 'N1', 'C5', 1.08)
        H['H3'] = sp2('N3', 'C2', 'C4', 1.01)
        if base == 'U':
            H['H5'] = sp2('C5', 'C4', 'C6', 1.08)
        else:
            for j, t in enumerate((60.0, 180.0, -60.0)):
                H['H7%d' % (j + 1)] = _place(G['C4'], G['C5'], G['C7'], 1.09, 109.5, t)

    # AMBER-style atom order.
    order = ['P', 'OP1', 'OP2', 'OP3', 'HOP3', "O5'", "HO5'", "C5'", "H5'", "H5''", "C4'", "H4'", "O4'",
             "C1'", "H1'"]
    order += {'A': ['N9', 'C8', 'H8', 'N7', 'C5', 'C6', 'N6', 'H61', 'H62', 'N1', 'C2', 'H2',
                    'N3', 'C4'],
              'G': ['N9', 'C8', 'H8', 'N7', 'C5', 'C6', 'O6', 'N1', 'H1', 'C2', 'N2', 'H21',
                    'H22', 'N3', 'C4'],
              'C': ['N1', 'C6', 'H6', 'C5', 'H5', 'C4', 'N4', 'H41', 'H42', 'N3', 'C2', 'O2'],
              'T': ['N1', 'C6', 'H6', 'C5', 'C7', 'H71', 'H72', 'H73', 'C4', 'O4', 'N3', 'H3',
                    'C2', 'O2'],
              'U': ['N1', 'C6', 'H6', 'C5', 'H5', 'C4', 'O4', 'N3', 'H3', 'C2', 'O2']}[base]
    order += ["C3'", "H3'", "C2'", "H2'", "H2''", "O2'", "HO2'", "O3'", "HO3'"]
    allpos = {**G, **H}
    drop = {'P', 'OP1', 'OP2'} if five_term and not phosphate5 else set()
    return [(n, allpos[n]) for n in order if n in allpos and n not in drop]


def _residue_bonds(names, base, rna):
    """Intra-residue bonds (by name) for the atoms present."""
    pairs = list(_SUGAR_BONDS) + list(_BASE_BONDS[base])
    if rna:
        pairs += [("C2'", "O2'"), ("C2'", "H2'"), ("O2'", "HO2'")]
    else:
        pairs += [("C2'", "H2'"), ("C2'", "H2''")]
    pairs += [("C5'", "H5'"), ("C5'", "H5''"), ("C4'", "H4'"), ("C3'", "H3'"), ("C1'", "H1'"),
              ("O5'", "HO5'"), ("O3'", "HO3'"), ('P', 'OP3'), ('OP3', 'HOP3'), ('C8', 'H8'), ('C2', 'H2'), ('N6', 'H61'),
              ('N6', 'H62'), ('N1', 'H1'), ('N2', 'H21'), ('N2', 'H22'), ('C6', 'H6'),
              ('C5', 'H5'), ('N4', 'H41'), ('N4', 'H42'), ('N3', 'H3'), ('C7', 'H71'),
              ('C7', 'H72'), ('C7', 'H73')]
    present = set(names)
    return [(a, b) for a, b in pairs if a in present and b in present]


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------
def _clean_sequence(sequence, kind):
    seq = ''.join(str(sequence).split()).upper()
    allowed = 'ACGT' if kind == 'dna' else 'ACGU'
    if kind == 'rna':
        seq = seq.replace('T', 'U')
    bad = sorted(set(seq) - set(allowed))
    if bad:
        raise ValueError(f"Invalid {kind.upper()} base(s) {bad} in sequence; allowed: {allowed}")
    if not seq:
        raise ValueError('Empty sequence')
    return seq


def complement(sequence, kind='dna'):
    """Reverse complement (5'->3') of a DNA or RNA sequence."""
    kind = kind.lower()
    seq = _clean_sequence(sequence, kind)
    return ''.join(_COMPLEMENT[kind][b] for b in reversed(seq))


def nucleic_forms():
    """Available helix presets and their parameters."""
    return {k: {kk: vv for kk, vv in v.items() if kk != 'torsions'} for k, v in FORMS.items()}


def build_nucleic(sequence, kind='dna', form=None, double_stranded=True, bases_per_turn=None,
                  rise=None, periodic=False, turns=None, padding=10.0, center=True,
                  chain_ids=('A', 'B'), terminal_resnames=False, phosphate5=False,
                  verbose=True):
    """Build an all-atom DNA or RNA helix from a one-letter sequence.

    Parameters
    ----------
    sequence : str
        Strand-I sequence written 5'->3' (whitespace ignored, case-insensitive).
        DNA: A, C, G, T. RNA: A, C, G, U (T is converted to U).
    kind : {'dna', 'rna'}
        Nucleic-acid type (deoxyribose vs ribose; T vs U).
    form : {'B', 'A', 'RNA'}, optional
        Helix preset. Default 'B' for DNA and 'RNA' (A-form, 11 bp/turn) for RNA.
    double_stranded : bool
        Also build the antiparallel Watson-Crick complement (chain ``chain_ids[1]``).
    bases_per_turn : float, optional
        Override the preset twist (twist = 360 / bases_per_turn). The backbone is
        re-fitted to the new helix, so moderate changes stay well-formed.
    rise : float, optional
        Override the preset rise per base pair (Angstrom).
    periodic : bool
        Build an infinite helix along z: the box length in z is ``len(sequence) * rise``,
        every residue is an internal residue (no 5'/3' termini) and each strand's last
        O3' is bonded to its first P through the z boundary. The twist is adjusted to
        the nearest value for which the sequence spans a whole number of turns
        (see ``turns``). Use with ``periodic-molecules = yes`` in GROMACS.
    turns : int, optional
        Number of helical turns the periodic box should contain (default: nearest
        integer to ``len(sequence) * twist / 360``).
    padding : float
        Vacuum padding (Angstrom) in x and y (and z, if not periodic).
    center : bool
        Center the molecule in the box.
    chain_ids : tuple of str
        Chain identifiers for strand I and strand II.
    phosphate5 : bool
        Give each strand a 5'-terminal monophosphate instead of a 5'-OH. The phosphate
        is protonated (P, OP1, OP2, OP3-HOP3; net -1), as in AMBER's
        ``terminal_monophosphate.lib``, the only parametrized 5'-phosphate state in the
        AMBER/OL force fields. Not available with ``periodic=True``.
    terminal_resnames : bool
        Name terminal residues explicitly (``DA5``/``DA3``/``DAN``, ``A5``...). Default
        False: plain PDB names (``DA``, ``A``), which ``gmx pdb2gmx``, tleap and OpenMM
        resolve to the terminal variants from the chain position.

    Returns
    -------
    atoms : list of dict
        atomipy atom dictionaries with PDB-v3 / AMBER atom names (``type``/``fftype``),
        ``resname`` (``DA``, ``DT`` ... / ``A``, ``U`` ...), ``resnum``,
        ``chain_id``, ``molid`` (1 = strand I, 2 = strand II), ``element`` and
        ``neigh``/``bonds`` connectivity (0-based neighbour indices).
    Box : list
        Orthogonal box ``[lx, ly, lz]`` in Angstrom.

    Notes
    -----
    Non-periodic termini are 5'-OH / 3'-OH by default, matching the AMBER
    ``X5``/``X3`` residues, so the PDB written by ``ap.write_pdb`` can be
    parametrized with ``gmx pdb2gmx``, tleap or OpenMM. With ``phosphate5=True``
    use ``ap.write_nucleic_gmx`` (pdb2gmx has no 5'-phosphate building block), or
    tleap after ``loadoff terminal_monophosphate.lib`` with ``terminal_resnames=True``. For GROMACS topologies of
    periodic chains use ``ap.write_nucleic_itp``.
    """
    kind = kind.lower()
    if kind not in ('dna', 'rna'):
        raise ValueError("kind must be 'dna' or 'rna'")
    rna = kind == 'rna'
    form_key = (form or ('RNA' if rna else 'B')).upper()
    if form_key not in FORMS:
        raise ValueError(f"Unknown form '{form}'. Available: {sorted(FORMS)} "
                         "(Z-DNA is not supported)")
    seq = _clean_sequence(sequence, kind)
    nres = len(seq)
    if periodic and phosphate5:
        raise ValueError('phosphate5 needs open chain ends; it cannot be combined with periodic=True')
    preset = FORMS[form_key]
    twist = 360.0 / bases_per_turn if bases_per_turn else preset['twist']
    rise_val = float(rise if rise else preset['rise'])
    if periodic:
        if nres < 4:
            raise ValueError('A periodic helix needs at least 4 base pairs per box')
        n_turns = int(turns) if turns else max(1, int(round(nres * twist / 360.0)))
        new_twist = 360.0 * n_turns / nres
        if verbose and abs(new_twist - twist) > 1e-6:
            print(f"Periodic helix: twist adjusted {twist:.2f} -> {new_twist:.3f} deg/bp "
                  f"({nres} bp = {n_turns} turn{'s' if n_turns > 1 else ''})")
        twist = new_twist
    helix = (round(rise_val, 4), round(float(twist), 6), preset['xdisp'], preset['incl'])

    strands = [False, True] if double_stranded else [False]
    atoms = []
    for s_idx, partner in enumerate(strands):
        chain = chain_ids[s_idx]
        # Strand II runs 5'->3' from the far end; residue j of strand II pairs with bp n-1-j.
        letters = [_COMPLEMENT[kind][b] for b in reversed(seq)] if partner else list(seq)
        first_p, prev_o3 = None, None
        for j, b in enumerate(letters):
            bp = nres - 1 - j if partner else j
            five = j == 0 and not periodic
            three = j == nres - 1 and not periodic
            G = _fit_backbone(b, rna, helix, form_key)
            res_atoms = _add_hydrogens(G, b, rna, five, three, phosphate5=phosphate5,
                                       alpha=preset['torsions']['alpha'])
            rot, org = _frame(bp, helix)
            if partner:
                rot = rot @ _MIRROR
            resname = ('' if rna else 'D') + b
            if terminal_resnames and not periodic:
                resname += 'N' if nres == 1 else '5' if five else '3' if three else ''
            name_to_idx = {}
            for name, p in res_atoms:
                xyz = rot @ p + org
                idx = len(atoms)
                name_to_idx[name] = idx
                atoms.append({
                    'molid': s_idx + 1, 'index': idx + 1, 'resname': resname,
                    'resnum': j + 1 + (nres if partner else 0), 'chain_id': chain,
                    'type': name, 'fftype': name, 'element': 'H' if name[0] == 'H' else name[0],
                    'x': float(xyz[0]), 'y': float(xyz[1]), 'z': float(xyz[2]),
                    'neigh': [], 'bonds': [],
                })
            for a, c in _residue_bonds([n for n, _ in res_atoms], b, rna):
                _link(atoms, name_to_idx[a], name_to_idx[c])
            if prev_o3 is not None:
                _link(atoms, prev_o3, name_to_idx['P'])
            if first_p is None and 'P' in name_to_idx:
                first_p = name_to_idx['P']
            prev_o3 = name_to_idx["O3'"]
        if periodic:
            _link(atoms, prev_o3, first_p, period_z=nres * helix[0])

    _orient_hydroxyls(atoms, period_z=nres * helix[0] if periodic else None)
    Box = _box(atoms, padding, center, period_z=nres * helix[0] if periodic else None)
    for a in atoms:
        a['cn'] = len(a['neigh'])
    if verbose:
        print(f"Built {'ds' if double_stranded else 'ss'}{kind.upper()} {form_key}-form"
              f"{' (periodic in z)' if periodic else ''}: {nres} nt/strand, {len(atoms)} atoms "
              f"(rise {helix[0]:.2f} A, twist {helix[1]:.2f} deg), box "
              + ' x '.join(f'{v:.2f}' for v in Box) + ' A')
    return atoms, Box


def _orient_hydroxyls(atoms, period_z=None):
    """Rotate each hydroxyl H (HO5', HO3', HO2', HOP3) to the staggered rotamer with most room.
    Coordinates must still be unwrapped (contiguous) along z."""
    from scipy.spatial import cKDTree
    xyz = np.array([[a['x'], a['y'], a['z']] for a in atoms])
    n = len(atoms)
    pts = xyz
    if period_z:
        pts = np.vstack([xyz, xyz + [0, 0, period_z], xyz - [0, 0, period_z]])
    tree = cKDTree(pts)
    for i, a in enumerate(atoms):
        if a['type'] not in ("HO5'", "HO3'", "HO2'", 'HOP3'):
            continue
        o = a['neigh'][0]
        c = next(k for k in atoms[o]['neigh'] if k != i)
        ref = next(k for k in atoms[c]['neigh'] if k != o and atoms[k]['element'] != 'H')
        bonded = {i, o, c}
        best, best_d = None, -1.0
        for t in (180.0, 60.0, -60.0):
            h = _place(xyz[ref], xyz[c], xyz[o], 0.96, 109.5, t)
            near = [k for k in tree.query_ball_point(h, 3.0) if k % n not in bonded]
            d = min((np.linalg.norm(pts[k] - h) for k in near), default=3.0)
            if d > best_d + 1e-6:
                best, best_d = h, d
        xyz[i] = best
        if period_z:
            pts[i], pts[i + n], pts[i + 2 * n] = best, best + [0, 0, period_z], best - [0, 0, period_z]
        a['x'], a['y'], a['z'] = (float(v) for v in best)
        dist = float(np.linalg.norm(best - xyz[o]))
        a['bonds'] = [(o, dist)]
        atoms[o]['bonds'] = [(k, dist) if k == i else (k, d) for k, d in atoms[o]['bonds']]


def _link(atoms, i, j, period_z=None):
    dv = np.array([atoms[i]['x'] - atoms[j]['x'], atoms[i]['y'] - atoms[j]['y'],
                   atoms[i]['z'] - atoms[j]['z']])
    if period_z:
        dv[2] -= period_z * np.round(dv[2] / period_z)
    d = float(np.linalg.norm(dv))
    atoms[i]['neigh'].append(j)
    atoms[j]['neigh'].append(i)
    atoms[i]['bonds'].append((j, d))
    atoms[j]['bonds'].append((i, d))


def _box(atoms, padding, center, period_z=None):
    xyz = np.array([[a['x'], a['y'], a['z']] for a in atoms])
    lo, hi = xyz.min(axis=0), xyz.max(axis=0)
    size = hi - lo + 2.0 * padding
    shift = size / 2.0 - (lo + hi) / 2.0 if center else np.zeros(3)
    if period_z:
        size[2] = period_z
        shift[2] = 0.0
    for a in atoms:
        a['x'] += shift[0]
        a['y'] += shift[1]
        if period_z:
            a['z'] = float((a['z'] + shift[2]) % period_z)
        else:
            a['z'] += shift[2]
    return [float(v) for v in size]
