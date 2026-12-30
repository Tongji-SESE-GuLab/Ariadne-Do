"""Independent grid oracle. KD-tree over explicitly translated points, periodic
component labels and CCP4 voxel checks, including strongly oblique cells."""
import itertools
import json
import subprocess
import sys
import tempfile
from pathlib import Path
from collections import deque

import gemmi
import numpy as np
from scipy.spatial import cKDTree

exe = Path(sys.argv[1]).resolve()
rng = np.random.default_rng(2497)


def components(mask, shape):
    labels = np.zeros(mask.size, np.int32)
    count = 0
    for start in np.flatnonzero(mask):
        if labels[start]:
            continue
        count += 1
        labels[start] = count
        todo = deque([start])
        while todo:
            i = todo.pop()
            h = list(np.unravel_index(i, shape, order="F"))
            for axis, step in enumerate([1, shape[0], shape[0] * shape[1]]):
                for sign in [1, -1]:
                    j = i + step * ((h[axis] + sign) % shape[axis] - h[axis])
                    if mask[j] and not labels[j]:
                        todo.append(j)
                        labels[j] = count
    return labels, count


def explicit_images(X, a, cutoff):
    # Along axis k a point at distance <= cutoff has fractional projection
    # at most cutoff * ||a^-1[k,:]||. Add an entire cell for the two endpoints.
    bound = np.ceil(cutoff * np.linalg.norm(np.linalg.inv(a), axis=1) + 1e-12).astype(int)
    shifts = np.array(list(itertools.product(*(range(-k, k+1) for k in bound))))
    return np.reshape((np.array(X)[None, :, :] + shifts[:, None, :]) @ a.T, (-1, 3))


def case(root, cell, positions, elements, spacing, probe):
    model = root / "pore.cif"
    ccp4 = root / "mask.map"
    tags = ["length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma"]
    model.write_text("data_sample\n" + "".join(f"_cell_{t} {v}\n" for t, v in zip(tags, cell)) +
                     "_space_group_name_H-M_alt 'P 1'\nloop_\n_atom_site_label\n_atom_site_type_symbol\n"
                     "_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n" +
                     "".join(f"{el}{i} {el} {x} {y} {z}\n"
                             for i, (el, (x,y,z)) in enumerate(zip(elements, positions))))
    p = subprocess.run([exe, "void", model, "--grid", str(spacing), "--probe", str(probe),
                        "--json", "--map", ccp4, "--fail-on", "none"], capture_output=True, timeout=60)
    assert p.returncode == 0, (p.stderr, p.stdout[:800])
    report = json.loads(p.stdout)["reports"][0]
    m, data = report["metrics"], report["data"]
    maskmap = gemmi.read_ccp4_map(str(ccp4))
    observed = np.array(maskmap.grid, copy=False).ravel(order="F") == 1.
    grid = tuple(data["void_grid"])
    assert np.prod(grid) == len(observed)
    abc = np.stack(np.unravel_index(np.arange(len(observed)), grid, order="F"), axis=1) / grid
    a = np.array(gemmi.UnitCell(*cell).orth.mat)
    xyz = abc @ a.T
    d = np.full(len(abc), np.inf)
    upper = .5 * sum(cell[:3])
    for el in sorted(set(elements)):
        pos = np.array(positions)[np.array(elements)==el] % 1.
        atoms = cKDTree(explicit_images(pos, a, upper))
        d = np.minimum(d, atoms.query(xyz)[0] - data["vdw_radii_A"][el])
    allowed = d.astype(np.float32) >= np.float32(probe)
    comp, n = components(allowed, grid)
    assert n == m["number_of_voids"]
    assert np.count_nonzero(allowed) == m["accessible_centers"]
    assert abs(m["packing_index"] - np.mean(d < 0.)) < 1e-13
    expected = np.zeros(len(abc), dtype=bool)
    if n:
        src = np.flatnonzero(allowed)
        tree = cKDTree(explicit_images(abc[allowed], a, probe + 1e-5))
        distances, indices = tree.query(xyz, k=2)
        expected = (d >= 0.) & (distances[:,0]**2 <= probe**2 + 1e-10)
        # Only ties between different components require stable disambiguation.
        owners = np.where(expected, comp[src[indices[:,0] % len(src)]], 0)
        tied = np.flatnonzero(expected & (np.abs(distances[:,0]**2 - distances[:,1]**2) <= 1e-12))
        if n > 1:
            for i in tied:
                matches = tree.query_ball_point(xyz[i], np.sqrt(distances[i,0]**2 + 1e-12))
                owners[i] = comp[min(src[np.array(matches) % len(src)])]
        # Check the complete, possibly overlapping envelope of every
        # 26-connected pocket independently of the 6-connected owner map.
        from scipy.sparse.csgraph import connected_components
        from scipy.sparse import coo_matrix
        centers = np.rint(abc[allowed] * grid)
        pairs = cKDTree(centers, boxsize=grid).query_pairs(1.001, p=np.inf, output_type="ndarray")
        graph = coo_matrix((np.ones(len(pairs)), pairs.T), shape=(len(src), len(src)))
        ng, ids = connected_components(graph, directed=False)
        assert ng == len(data["pockets"])
        seen = {}
        for group in range(ng):
            labels = tuple(sorted(set(comp[src[ids == group]])))
            near = cKDTree(explicit_images(abc[src[ids == group]], a, probe + 1e-5))
            nmask = ((near.query(xyz)[0]**2 <= probe**2 + 1e-10) & (d >= 0.)).sum()
            seen[labels] = nmask * m["voxel_volume_A3"]
        for item in data["pockets"]:
            assert abs(item["complete_envelope_A3"] - seen[tuple(item["center_components"])]) < 1e-9, (cell,probe,item,seen,m["voxel_volume_A3"])
        assert abs(max(seen.values()) - m["largest_pocket_A3"]) < 1e-9
        for item in data["voids"]:
            k = item["id"]
            exact = d[comp == k].max()
            assert abs(exact - item["largest_sampled_radius_A"]) < 2e-10, (cell, exact, item)
            center = np.rint(np.array(item["largest_sphere_center"]) * grid).astype(int)
            idx = np.ravel_multi_index(center, grid, order="F")
            assert comp[idx] == k and abs(d[idx] - exact) < 2e-10
            assert np.count_nonzero(owners == k) == item["voxels"], (cell, probe, k, item, np.count_nonzero(owners == k))
    assert np.array_equal(observed, expected), (cell, probe, np.sum(observed != expected))
    return len(expected), n


total = 0
all_n = []
for i in range(24):
    cell = [(7.12,8.51,9.23,90.,90.,90.), (9.6,7.5,8.4,105.,99.,111.),
            (14.7, 14.1,11.2,90.,90.,22.), (8.,11.1, 7.24,67.,81.,112.)][i%4]
    count = [1, 5, 12, 25, 42, 2][i//4]
    positions = rng.random((count,3)) + [.31,-.85,.74]
    elements = rng.choice(["C","P","Zn","H","S"], count)
    with tempfile.TemporaryDirectory() as root:
        n, voids = case(Path(root), cell, positions, elements, .52, [0.0,1.05,.83,.62,1.37,2.85][i//4])
        total += n
        all_n.append(voids)
assert 0 in all_n and max(all_n)>1
print("Periodic masks, components, centre ownership and largest-sphere samples:", len(all_n), "grids,", total, "voxels,", sum(all_n), "components")

