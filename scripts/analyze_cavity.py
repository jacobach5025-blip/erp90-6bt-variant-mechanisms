"""Simple grid cavity proxy for A180G / T186P / D564G in model_0 (static, not a ΔΔG).
For each variant: remove the atoms that the substitution deletes; flood-fill water-accessible space from the box boundary
through grid points that do not clash with any remaining atom (vdW+probe 1.4 A); buried voids = non-clashing, non-accessible points.
Extra buried void created by the substitution = buried void(mutant) minus buried void(WT) in the local box, restricted to
points inside the vdW volume of the removed atoms (i.e. the space those atoms occupied).
"""
import numpy as np, sys, os, json
from collections import deque
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from structlib import parse_cif_atoms, build_atom_arrays, VDW, elem_of, BACKBONE

HERE = os.path.dirname(os.path.abspath(__file__))
at = parse_cif_atoms(os.path.join(HERE, "..", "af3", "fold_erfad_erp90_fad_ndp_npb29_model_0.cif"))
A = build_atom_arrays(at)
xyz = A["xyz"]; ch = A["chain"]; sq = A["seq"]; an = A["atom"]
rad = np.array([VDW.get(elem_of(a), 1.7) for a in an])
PROBE = 1.4; STEP = 0.4

def buried_void(box_xyz, keep_mask, protr):
    """Return (buried_void_points, clash_points) for a local grid."""
    pts = box_xyz  # (N,3)
    # clash test against kept atoms within box + margin
    clash = np.zeros(len(pts), bool)
    kept = np.where(keep_mask)[0]
    keeppts = xyz[kept]; keepr = rad[kept] + protr
    # chunked distance
    for i0 in range(0, len(pts), 20000):
        sub = pts[i0:i0+20000]
        d2 = ((sub[:, None, :] - keeppts[None, :, :]) ** 2).sum(-1)
        clash[i0:i0+20000] = (d2 < (keepr[None, :] ** 2)).any(1)
    return clash

def local_cavity(m, removed_atoms, half=7.0, step=STEP):
    """Cavity volume created by removing `removed_atoms` from residue (B, m)."""
    ridx = np.where((ch == "B") & (sq == m))[0]
    rem = np.array([i for i in ridx if an[i] in removed_atoms])
    if len(rem) == 0: return None
    center = xyz[rem].mean(0)
    lo = center - half; hi = center + half
    g = np.arange(-half, half + 1e-9, step)
    gx, gy, gz = np.meshgrid(lo[0] + np.arange(0, 2*half+1e-9, step), lo[1] + np.arange(0, 2*half+1e-9, step), lo[2] + np.arange(0, 2*half+1e-9, step), indexing="ij")
    pts = np.stack([gx.ravel(), gy.ravel(), gz.ravel()], 1)
    shape = gx.shape
    # only atoms near box
    near = np.where((xyz[:, 0] > lo[0]-5) & (xyz[:, 0] < hi[0]+5) & (xyz[:, 1] > lo[1]-5) & (xyz[:, 1] < hi[1]+5) & (xyz[:, 2] > lo[2]-5) & (xyz[:, 2] < hi[2]+5))[0]
    keepWT = np.zeros(len(xyz), bool); keepWT[near] = True
    keepM = keepWT.copy(); keepM[rem] = False

    def void(keep):
        clash = np.zeros(len(pts), bool)
        kept = np.where(keep)[0]; kp = xyz[kept]; kr = rad[kept] + PROBE
        for i0 in range(0, len(pts), 20000):
            sub = pts[i0:i0+20000]
            d2 = ((sub[:, None, :] - kp[None, :, :]) ** 2).sum(-1)
            clash[i0:i0+20000] = (d2 < (kr[None, :] ** 2)).any(1)
        free = ~clash
        # flood fill from boundary of the grid in 3D (26-connectivity)
        vis = np.zeros(len(pts), bool)
        idx = np.arange(len(pts)).reshape(shape)
        dq = deque()
        for face in (idx[0, :, :].ravel(), idx[-1, :, :].ravel(), idx[:, 0, :].ravel(), idx[:, -1, :].ravel(), idx[:, :, 0].ravel(), idx[:, :, -1].ravel()):
            for p in face:
                if free[p] and not vis[p]: vis[p] = True; dq.append(p)
        nbr = [(-1,0,0),(1,0,0),(0,-1,0),(0,1,0),(0,0,-1),(0,0,1),(-1,-1,0),(-1,1,0),(1,-1,0),(1,1,0),(-1,0,-1),(-1,0,1),(1,0,-1),(1,0,1),(0,-1,-1),(0,-1,1),(0,1,-1),(0,1,1),(-1,-1,-1),(-1,-1,1),(-1,1,-1),(-1,1,1),(1,-1,-1),(1,-1,1),(1,1,-1),(1,1,1)]
        while dq:
            p = dq.popleft()
            i, j, k = np.unravel_index(p, shape)
            for di, dj, dk in nbr:
                ii, jj, kk = i+di, j+dj, k+dk
                if 0 <= ii < shape[0] and 0 <= jj < shape[1] and 0 <= kk < shape[2]:
                    q = idx[ii, jj, kk]
                    if free[q] and not vis[q]:
                        vis[q] = True; dq.append(q)
        buried_void = free & ~vis
        return buried_void, clash

    bv_wt, cl_wt = void(keepWT)
    bv_m, cl_m = void(keepM)
    vol = step ** 3
    # space the removed atoms occupied (their vdW volume, clipped by box)
    d2 = ((pts[:, None, :] - xyz[rem][None, :, :]) ** 2).sum(-1)
    occupied = (d2 < (rad[rem][None, :] ** 2)).any(1)
    # buried void in mutant that lies inside the WT-occupied volume, and was NOT void in WT
    new_void = bv_m & occupied & ~bv_wt
    # any buried void in mutant connected to removed-atom space
    return {
        "removed_atoms": list(removed_atoms),
        "n_removed_atoms": int(len(rem)),
        "wt_buried_void_local_A3": round(float(bv_wt.sum() * vol), 1),
        "mutant_buried_void_local_A3": round(float(bv_m.sum() * vol), 1),
        "removed_atom_vdw_volume_A3": round(float(occupied.sum() * vol), 1),
        "new_buried_void_in_removed_volume_A3": round(float(new_void.sum() * vol), 1),
        "new_void_frac_of_removed_volume": round(float(new_void.sum() / max(1, occupied.sum())), 2),
    }

out = {}
out["A180G"] = local_cavity(153, {"CB"})
out["T186P"] = local_cavity(159, {"OG1", "CG2"})
out["D564G"] = local_cavity(537, {"CG", "OD1", "OD2"})
for k, v in out.items(): print(k, v)
json.dump(out, open(os.path.join(HERE, "cavity_proxy.json"), "w"), indent=1)
