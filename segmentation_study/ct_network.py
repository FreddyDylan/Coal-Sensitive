"""Native-grid CT segmentation, label matching, and Darcy flow calculations."""
import numpy as np
from scipy import ndimage as ndi, sparse
from scipy.sparse.linalg import cg
from skimage.feature import hessian_matrix, hessian_matrix_eigvals
from skimage.filters import threshold_multiotsu, threshold_otsu
from skimage.graph import MCP

SIX = ndi.generate_binary_structure(3, 1)
UNMATCHED = 999999

def filter_components(high):
    cc,num=ndi.label(high,SIX)
    keep=np.zeros(num+1,bool)
    for i,box in enumerate(ndi.find_objects(cc),1):
        pts=np.argwhere(cc[box]==i)
        if len(pts)<8:continue
        centers=pts-pts.mean(axis=0)
        eigen=np.linalg.eigvalsh(centers.T@centers/len(pts)+np.eye(3)/12)
        keep[i]=eigen[1]>=1.5**2*eigen[0]
    return keep[cc], keep

def segment(raw):
    assert raw.dtype == np.uint16 and raw.ndim==3
    bins=(raw//256).astype(np.uint8)
    median=float(np.median(raw))
    cutoff=median+3*1.4826*np.median(np.abs(raw.astype(float)-median))
    high=raw>cutoff
    threshold=None
    if np.unique(bins).size>=3:
        threshold=int(threshold_multiotsu(bins,classes=3)[1])
        high &= bins>threshold
    mask, keep = filter_components(high)
    return mask,dict(median_DN=median,robust_cutoff_DN=float(cutoff),otsu_upper_bin=threshold,
                         bright_cells=int(high.sum()),accepted_components=int(keep.sum()))


def segment_hessian(raw, sigmas=(0.8, 1.4, 2.2), alpha=0.5, beta=0.5, bright_only=True):
    """3-D multiscale Hessian planar sheetness filter followed by Otsu thresholding."""
    vol = raw.astype(np.float64)
    vmin, vmax = np.percentile(vol, [1, 99.5])
    if vmax > vmin:
        vol = np.clip((vol - vmin) / (vmax - vmin), 0.0, 2.0)
    best = np.zeros_like(vol)
    for sigma in sigmas:
        hess = hessian_matrix(vol, sigma=sigma, order="rc", use_gaussian_derivatives=True)
        eigs = hessian_matrix_eigvals(hess)
        order = np.argsort(np.abs(eigs), axis=0)
        l1 = np.take_along_axis(eigs, order[0:1], axis=0)[0]
        l2 = np.take_along_axis(eigs, order[1:2], axis=0)[0]
        l3 = np.take_along_axis(eigs, order[2:3], axis=0)[0]
        abs_l3 = np.abs(l3) + 1e-12
        rb = np.abs(l2) / abs_l3
        ra = np.abs(l1) / abs_l3
        s_norm = np.sqrt(l1**2 + l2**2 + l3**2)
        c = 0.5 * float(np.max(s_norm)) + 1e-12
        sheet = (np.exp(-(rb**2) / (2 * alpha**2))
                 * np.exp(-(ra**2) / (2 * beta**2))
                 * (1.0 - np.exp(-(s_norm**2) / (2 * c**2))))
        if bright_only:
            sheet = np.where(l3 < 0, sheet, 0.0)
        best = np.maximum(best, sheet)
    pos = best[best > 0]
    if pos.size < 16:
        empty = np.zeros(raw.shape, dtype=bool)
        return empty, dict(sigmas=tuple(sigmas), bright_only=bool(bright_only),
                           otsu_threshold=None, accepted_components=0)
    thr = float(threshold_otsu(pos))
    cand = best >= thr
    mask, keep = filter_components(cand)
    return mask, dict(sigmas=tuple(sigmas), bright_only=bool(bright_only),
                      otsu_threshold=thr, bright_cells=int(cand.sum()),
                      accepted_components=int(keep.sum()))


def segment_local_adaptive(raw, size=9, k=1.5):
    """3-D local adaptive thresholding (local mean + k * SD over a size^3 window)."""
    vol = raw.astype(np.float64)
    mean = ndi.uniform_filter(vol, size=size, mode="reflect")
    sq_mean = ndi.uniform_filter(vol * vol, size=size, mode="reflect")
    std = np.sqrt(np.maximum(sq_mean - mean * mean, 0.0))
    cand = vol > (mean + k * std)
    mask, keep = filter_components(cand)
    return mask, dict(size=int(size), k=float(k), bright_cells=int(cand.sum()),
                      accepted_components=int(keep.sum()))


def attribute(mask, native):
    components, count=ndi.label(mask,SIX)
    ids=np.unique(native[(native>0)&mask])
    mapping={int(i):set(map(int,np.unique(components[mask&(native==i)]))) for i in ids}
    merged={c:sorted(i for i,group in mapping.items() if c in group)
            for c in range(1,count+1)}
    costs=np.where(mask,1.,np.inf)
    lo=np.zeros(mask.shape,np.int32)
    hi=lo.copy()
    best=np.full(mask.shape,np.inf)
    ties=np.zeros(mask.shape,bool)
    for fid in ids:
        dist=MCP(costs,fully_connected=False).find_costs(np.argwhere(mask&(native==fid)))[0]
        near=dist<best
        equal=np.isfinite(dist)&(dist==best)
        lo[near]=fid
        hi[near|equal]=fid
        best[near]=dist[near]
        ties[near]=False
        ties[equal]=True
    for labels in (lo,hi):
        labels[mask&(labels==0)]=UNMATCHED
        assert np.array_equal(labels>0,mask)
    return lo,hi,dict(tie_cells=int(ties.sum()), merged_components={k:v for k,v in merged.items() if len(v)>1},
            components_by_id={k:sorted(v) for k,v in mapping.items()},
            unmatched_components=sum(not v for v in merged.values()),unmatched_voxels=int((lo==UNMATCHED).sum()),
            missing_ids=sorted(set(map(int,np.unique(native[native>0])))-set(mapping)))

def solve_x(mask, widths, permeabilities, sensitivities, *, sealed_sides, contributions=False):
    """Solve with a unit x pressure gradient; no-flow lateral faces carry zero normal flux."""
    cells = np.arange(mask.size).reshape(mask.shape)
    k = np.where(mask, permeabilities[1], permeabilities[0])
    cell_widths = np.meshgrid(*widths, indexing="ij")
    volume = np.prod(cell_widths, axis=0)
    centers = np.cumsum(widths[2]) - widths[2] / 2
    x = np.broadcast_to(centers - widths[2].sum() / 2, mask.shape)
    interior = []
    boundary = []
    for axis, width in enumerate(widths):
        half = 2 * k * volume / cell_widths[axis]**2
        lower, upper = [slice(None)] * 3, [slice(None)] * 3
        lower[axis], upper[axis] = slice(None, -1), slice(1, None)
        left, right = tuple(lower), tuple(upper)
        interior.append((cells[left], cells[right], half[left], half[right]))
        if sealed_sides and axis != 2:
            continue
        for side, sign in [(0, -1), (-1, 1)]:
            selected = [slice(None)] * 3
            selected[axis] = side
            face = tuple(selected)
            boundary_value = x[face] + (sign * width[side] / 2 if axis == 2 else 0)
            boundary.append((cells[face], half[face], boundary_value))

    def concatenate_faces(records):
        return [np.concatenate([a.ravel() for a in group]) for group in zip(*records)]

    left, right, g_left, g_right = concatenate_faces(interior)
    face_cells, g_face, p_face = concatenate_faces(boundary)
    conductance = g_left * g_right / (g_left + g_right)
    n = mask.size
    diagonal = (np.bincount(left, weights=conductance, minlength=n)
                + np.bincount(right, weights=conductance, minlength=n)
                + np.bincount(face_cells, weights=g_face, minlength=n))
    matrix = sparse.coo_matrix(
        (np.r_[-conductance, -conductance, diagonal],
         (np.r_[left, right, np.arange(n)], np.r_[right, left, np.arange(n)])),
        shape=(n, n)).tocsr()
    rhs = np.bincount(face_cells, weights=g_face * p_face, minlength=n)
    pressure, info = cg(matrix, rhs, x0=x.ravel().copy(), M=sparse.diags(1 / diagonal),
                        rtol=1e-14, maxiter=6000)
    if info != 0:
        raise ArithmeticError(f"Pressure solver did not converge: {info}")
    flux = (pressure[left] - pressure[right]) * conductance
    e_left, e_right = flux**2 / g_left, flux**2 / g_right
    e_face = g_face * (pressure[face_cells] - p_face)**2
    energy = e_left.sum() + e_right.sum() + e_face.sum()
    work = np.dot(g_face * (p_face - pressure[face_cells]), p_face)
    np.testing.assert_allclose(work, energy, atol=0, rtol=1e-7)
    if contributions:
        labels = mask.ravel()
        ownership = (np.bincount(labels[left], weights=e_left, minlength=labels.max()+1)
                     + np.bincount(labels[right], weights=e_right, minlength=labels.max()+1)
                     + np.bincount(labels[face_cells], weights=e_face, minlength=labels.max()+1)) / energy
        np.testing.assert_allclose(ownership.sum(), 1, rtol=1e-9)
        js = {int(i): float(ownership[i] * sensitivities[1]) for i in np.unique(labels) if i}
        return energy / volume.sum(), ownership[0]*sensitivities[0]+sum(js.values()), js
    fracture = mask.ravel().astype(bool)
    fracture_fraction = (e_left[fracture[left]].sum() + e_right[fracture[right]].sum()
                         + e_face[fracture[face_cells]].sum()) / energy
    s_background, s_fracture = sensitivities
    return np.array([energy / volume.sum(),
                     s_background + (s_fracture - s_background) * fracture_fraction])



def connected(mask,start,end,require_end=True):
    src=mask&start
    if not src.any() or (require_end and not (mask&end).any()):return None
    return bool(np.any(ndi.binary_propagation(src,structure=SIX,mask=mask)&end))


def matched_removals(shell, native, raw, points, start, end, random_seed, samples=20):
    """Return distinct, connectivity-preserving removals on a one-voxel growth mask.

    Voxels must match the fracture identifier of each target. Rank by the difference
    in distance to the subvolume boundary, then by intensity difference. Draw from
    the nearest ten at the best available boundary distance, without replacement.
    Arrays use (z, y, x) order. For the reported F007 and F039 comparisons the
    random seeds were 7005 and 3907 respectively.
    """
    added=(shell>0)&(native==0)
    assert np.all(added[tuple(points.T)])
    added[tuple(points.T)]=False
    coords=np.argwhere(added)
    distance=lambda a:np.minimum(a,np.array(shell.shape)-1-a).min(axis=1)
    dp,dc=distance(points),distance(coords)
    intens=raw[tuple(coords.T)].astype(int)
    targets=raw[tuple(points.T)].astype(int)
    nearest=[]
    for p,d,g in zip(points,dp,targets):
        good=np.flatnonzero(shell[tuple(coords.T)]==shell[tuple(p)])
        nearest.append(good[np.lexsort((good,abs(intens[good]-g),abs(dc[good]-d)))])
    rng=np.random.default_rng(random_seed)
    unique=set();reps=[]
    for attempt in range(1,2001):
        chosen=[]
        for near,d in zip(nearest,dp):
            available=near[~np.isin(near,chosen)]
            if not len(available):break
            same=available[abs(dc[available]-d)==abs(dc[available[0]]-d)]
            chosen.append(int(rng.choice(same[:10])))
        key=tuple(sorted(chosen))
        if len(chosen)!=len(points) or key in unique:continue
        unique.add(key)
        q=coords[chosen];trial=shell.copy();trial[tuple(q.T)]=0
        if connected(trial>0,start,end) is not True:continue
        reps.append(q)
        if len(reps)==samples:
            break
    return reps
