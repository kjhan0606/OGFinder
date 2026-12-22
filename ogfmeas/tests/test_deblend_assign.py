"""The deblender's assignment follows the growing edge only; it must give what growing every core over the whole frame gives."""
import numpy as np
from scipy import ndimage as ndi

from ogfmeas import extract as _pkg_extract  # noqa: F401 - the package exports the function under the module's name
import importlib

X = importlib.import_module("ogfmeas.extract")
BOX = np.ones((3, 3), dtype=np.int32)


def _by_rings(det, footprint, cores):
    """The rule written out: rings of one pixel around all cores at once; a pixel reached by two goes to the nearest peak (first of equals)."""
    out = np.zeros(footprint.shape, dtype=np.int32)
    peaks = []
    for i, comp in enumerate(cores, start=1):
        out[comp] = i
        yy, xx = np.nonzero(comp)
        j = int(np.argmax(det[yy, xx]))
        peaks.append((int(yy[j]), int(xx[j])))
    near = lambda y, x: 1 + min(range(len(peaks)), key=lambda k: ((y - peaks[k][0]) ** 2 + (x - peaks[k][1]) ** 2, k))      # noqa: E731
    while True:
        free = footprint & (out == 0)
        reach = [ndi.binary_dilation(out == i, structure=BOX) & free for i in range(1, len(cores) + 1)]
        n = np.sum(reach, axis=0)
        if not n.any():
            break
        for i, r in enumerate(reach, start=1):
            out[r & (n == 1)] = i
        for y, x in zip(*np.nonzero(n > 1)):
            out[y, x] = near(int(y), int(x))
    for y, x in zip(*np.nonzero(footprint & (out == 0))):
        out[y, x] = near(int(y), int(x))
    return out


def test_the_edge_gives_the_same_pieces_as_whole_frame_rings():
    rng = np.random.default_rng(7)
    seen = 0
    for _ in range(60):
        det = np.round(ndi.gaussian_filter(rng.normal(0, 1, tuple(rng.integers(12, 60, 2))), rng.uniform(0.6, 2.5)) * 40)      # rounded: equal peaks and distances occur
        footprint = det > np.percentile(det, rng.uniform(10, 60))
        lab, n = ndi.label(footprint & (det > np.percentile(det, 88)), structure=BOX)
        if n < 2:
            continue
        seen += 1
        cores = [(sl, lab[sl] == k) for k, sl in enumerate(ndi.find_objects(lab), start=1)]
        assert np.array_equal(X._assign(det, footprint, cores), _by_rings(det, footprint, [lab == k for k in range(1, n + 1)]))
    assert seen > 30


def test_a_large_merged_source_is_split_in_seconds():
    """One blob over the whole frame with many peaks: each ring used to dilate every core over the full image (hours on a JWST mosaic)."""
    import time
    rng = np.random.default_rng(3)
    img = np.full((900, 900), 5.0)
    for y, x in rng.uniform(20, 880, (250, 2)):
        yy, xx = np.ogrid[:900, :900]
        img += 60 * np.exp(-((yy - y) ** 2 + (xx - x) ** 2) / 40.0)
    t = time.time()
    cat, seg = X.extract(img, 1.0, minarea=5, deblend_cont=1e-4, segmentation_map=True)
    assert len(cat) > 150 and seg.min() == 1                                  # every pixel belongs to a piece
    assert time.time() - t < 60
