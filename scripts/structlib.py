"""Minimal mmCIF reader + geometry utilities (numpy only) for AF3 model analysis."""
import numpy as np

BACKBONE = {"N", "CA", "C", "O"}


def parse_cif_atoms(path):
    """Parse the _atom_site loop of an AF3 mmCIF. Returns list of dicts."""
    with open(path) as fh:
        lines = fh.readlines()
    # locate atom_site loop
    i = 0
    n = len(lines)
    cols = []
    while i < n:
        if lines[i].strip() == "loop_":
            j = i + 1
            c = []
            while j < n and lines[j].startswith("_"):
                c.append(lines[j].strip())
                j += 1
            if c and c[0].startswith("_atom_site."):
                cols = [x.split(".")[1] for x in c]
                i = j
                break
            i = j
        else:
            i += 1
    atoms = []
    while i < n:
        s = lines[i].strip()
        if s.startswith("#") or s.startswith("loop_") or s.startswith("_") or s == "":
            break
        p = s.split()
        if len(p) < len(cols):
            i += 1
            continue
        rec = dict(zip(cols, p))
        atoms.append(rec)
        i += 1
    return atoms


def build_atom_arrays(atoms):
    arr = {
        "chain": np.array([a["label_asym_id"] for a in atoms]),
        "seq": np.array([int(a["label_seq_id"]) if a["label_seq_id"] not in (".", "?") else -1 for a in atoms]),
        "comp": np.array([a["label_comp_id"] for a in atoms]),
        "atom": np.array([a["label_atom_id"].strip('"') for a in atoms]),
        "xyz": np.array([[float(a["Cartn_x"]), float(a["Cartn_y"]), float(a["Cartn_z"])] for a in atoms]),
        "plddt": np.array([float(a["B_iso_or_equiv"]) for a in atoms]),
        "group": np.array([a["group_PDB"] for a in atoms]),
    }
    return arr


def neighbor_pairs(xyz_a, xyz_b, cutoff):
    """Return indices (ia, ib, dist) of pairs with |a-b| <= cutoff using a grid."""
    cell = cutoff
    def key(pts):
        return np.floor(pts / cell).astype(np.int64)
    grid = {}
    kb = key(xyz_b)
    for idx, k in enumerate(map(tuple, kb)):
        grid.setdefault(k, []).append(idx)
    ia_list, ib_list, d_list = [], [], []
    ka = key(xyz_a)
    for idx_a, k in enumerate(map(tuple, ka)):
        cand = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    cand.extend(grid.get((k[0] + dx, k[1] + dy, k[2] + dz), ()))
        if not cand:
            continue
        cand = np.array(cand)
        d = np.linalg.norm(xyz_b[cand] - xyz_a[idx_a], axis=1)
        m = d <= cutoff
        for j, dd in zip(cand[m], d[m]):
            ia_list.append(idx_a); ib_list.append(j); d_list.append(dd)
    return np.array(ia_list, int), np.array(ib_list, int), np.array(d_list)


def sphere_points(n):
    """Fibonacci sphere points (unit)."""
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)], axis=1)


def sasa(xyz, radii, n_points=512, probe=1.4):
    """Shrake-Rupley SASA (Å^2). radii: atomic (vdW) radii array."""
    pts = sphere_points(n_points)
    r_ext = radii + probe
    ia, ib, dd = neighbor_pairs(xyz, xyz, 2 * (r_ext.max()) + 0.01)
    # adjacency: for each atom list of neighbors (exclude self)
    nbrs = [[] for _ in range(len(xyz))]
    for a, b, d in zip(ia, ib, dd):
        if a != b:
            nbrs[a].append(b)
    out = np.zeros(len(xyz))
    for i in range(len(xyz)):
        cand = np.array(nbrs[i], int)
        sp = xyz[i] + r_ext[i] * pts  # (n,3)
        if len(cand) == 0:
            out[i] = 4 * np.pi * r_ext[i] ** 2
            continue
        # distances from sphere points to neighbor centers: (n, k)
        d2 = np.linalg.norm(sp[:, None, :] - xyz[cand][None, :, :], axis=2)
        buried = (d2 < r_ext[cand][None, :]).any(axis=1)
        out[i] = 4 * np.pi * r_ext[i] ** 2 * (1 - buried.mean())
    return out


# Bondi vdW radii
VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "H": 1.20, "F": 1.47, "CL": 1.75}


def elem_of(atom_name):
    s = atom_name.strip()
    if s[:1].isalpha() and s[:1].upper() in ("C", "N", "O", "S", "P", "H"):
        return s[:1].upper()
    return s[:1].upper()


def dihedral(p0, p1, p2, p3):
    b0 = -(p1 - p0); b1 = p2 - p1; b2 = p3 - p2
    b1 /= np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    x = np.dot(v, w); y = np.dot(np.cross(b1, v), w)
    return np.degrees(np.arctan2(y, x))
