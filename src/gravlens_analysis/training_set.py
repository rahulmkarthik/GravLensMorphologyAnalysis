"""Aligned HDF5 training files.

Layout (row ``k`` is the same galaxy in every dataset)::

    galaxy_images            (N, size, size) float32, centre-cropped or padded
    redshifts, pixel_sizes   (N,) float64; pixel size in arcsec
    parameters_and_weights/  IDENT, <name>, <name>_weights for each parameter

The files built before v0.2 stored images in alphabetical key order ("0", "1",
"10", ...) but labels in catalog order, so images and labels were mismatched.
"""

import h5py
import numpy as np

from .catalog import iter_stamps
from .weighting import RANGES


def center_fit(image, size=256):
    """Centre-crop and/or zero-pad ``image`` to ``(size, size)``."""
    out = np.zeros((size, size), dtype=np.float32)
    source, target = [], []
    for length in image.shape:
        width = min(length, size)
        source.append(slice((length - width) // 2, (length - width) // 2 + width))
        target.append(slice((size - width) // 2, (size - width) // 2 + width))
    out[tuple(target)] = image[tuple(source)]
    return out


def write_training_set(path, catalog, weights, size=256, stamps=iter_stamps):
    """Write ``catalog`` and its stamps to ``path``.

    ``weights`` maps parameter name to an array aligned with ``catalog``, as
    returned by :func:`gravlens_analysis.weighting.compute_all_weights`. The
    file is written under a temporary name and moved into place when complete.
    """
    n = len(catalog)
    if any(len(w) != n for w in weights.values()):
        raise ValueError("weights are not aligned with the catalog")
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_suffix(".partial")
    with h5py.File(partial, "w") as f:
        images = f.create_dataset("galaxy_images", (n, size, size), dtype="f4")
        for k, image in stamps(catalog):
            images[k] = center_fit(image, size)
        f["redshifts"] = np.asarray(catalog["photoz"], dtype=float)
        f["pixel_sizes"] = np.asarray(catalog["PIXEL_SCALE"], dtype=float)
        group = f.create_group("parameters_and_weights")
        group["IDENT"] = np.asarray(catalog["IDENT"])
        for name, w in weights.items():
            group[name] = np.asarray(catalog[name], dtype=float)
            group[f"{name}_weights"] = w
    partial.replace(path)
    return path


def read_training_set(path, parameters=tuple(RANGES), images=True):
    """Read a training file into a dict of aligned arrays."""
    with h5py.File(path, "r") as f:
        group = f["parameters_and_weights"]
        out = {"IDENT": group["IDENT"][:], "redshifts": f["redshifts"][:],
               "pixel_sizes": f["pixel_sizes"][:]}
        for name in parameters:
            out[name] = group[name][:]
            out[f"{name}_weights"] = group[f"{name}_weights"][:]
        if images:
            out["galaxy_images"] = f["galaxy_images"][:]
    return out
