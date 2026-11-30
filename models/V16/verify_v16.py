#!/usr/bin/env python3
"""Independently verify saved V16 voxel arrays, phase meshes, and comparison figure."""
import argparse
import json
from pathlib import Path
import numpy as np
from PIL import Image
from scipy import ndimage

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("results", type=Path)
root = parser.parse_args().results
data = json.loads((root/'statistics.json').read_text())
assert len(data['screening']) == 72
source = Path(__file__).resolve().parent.parent / "ag_ti3sic2_qsgs_200A_ttm_finer"
expected = np.load(source / "qsgs_morphology.npz")["skeleton"]
assert data['published_source']['voxel_identical']
assert np.array_equal(expected, np.load(root/'Nano.npz')['skeleton'])
dtype = np.dtype([('normal','<f4',3),('vertices','<f4',(3,3)),('attribute','<u2')])
for name, stats in data['groups'].items():
    with np.load(root/f'{name}.npz') as archive:
        mask = archive['skeleton']
        assert mask.shape == (80,80,80) and mask.dtype == np.bool_
        assert mask.sum() == 253644
        np.testing.assert_array_equal(archive['size_A'], [200]*3)
        np.testing.assert_array_equal(archive['box_A'], [200,200,300])
        np.testing.assert_array_equal(archive['pbc'], [True,True,False])
    for phase, phase_mask in [('Ti3SiC2', mask), ('Ag', ~mask)]:
        labels, _ = ndimage.label(np.tile(phase_mask, (3,3,1)))
        center = labels[80:160,80:160,:]
        nonzero = np.unique(center[phase_mask])
        # A 3×3 finite tiling independently verifies a connected central image,
        # same-site primitive winding in X/Y, and contact with both Z faces.
        assert nonzero.size == 1, (name, phase, nonzero.size)
        central_id = nonzero[0]
        assert np.any((center == central_id) & (labels[160:240,80:160,:] == central_id))
        assert np.any((center == central_id) & (labels[80:160,160:240,:] == central_id))
        assert np.any(center[:,:,0] == central_id) and np.any(center[:,:,-1] == central_id)
        path = root/f'{name}-{phase}.stl'
        with path.open('rb') as binary:
            binary.seek(80)
            num = int.from_bytes(binary.read(4),'little')
        assert path.stat().st_size == 84+50*num and num > 0
        triangles = np.memmap(path, dtype=dtype, mode='r', offset=84, shape=(num,))['vertices']
        minima = triangles.min((0,1))
        maxima = triangles.max((0,1))
        np.testing.assert_array_equal(minima, [0]*3)
        np.testing.assert_array_equal(maxima, [200]*3)
        signed_volume = np.einsum('ij,ij->i', triangles[:,0],
                                  np.cross(triangles[:,1], triangles[:,2]), dtype=np.float64).sum()/6
        assert 0 < signed_volume < 200**3
        print(f'{name} {phase}: independent 3×3 tile X/Y primitive winding, Z span, {num:,} STL triangles, signed volume {signed_volume:.2f} Å³ — PASS')
    target = stats['generation'].get('target_ratio', 1)
    assert all(abs(stats[key]/target-1) <= data['acceptance_relative_tolerance']
               for key in ('mean_ratio','median_ratio'))
with Image.open(root/'four-model-comparison.png') as image:
    image.verify()
    print(f'Four-model comparison PNG: {image.width}×{image.height} — PASS')
print('Voxel baseline identity, 4 groups, exact composition, 72 screen candidates, all thickness targets — PASS')
