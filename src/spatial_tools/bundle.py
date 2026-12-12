"""Read and write spatial bundles made entirely of NumPy arrays."""

from io import BytesIO

import numpy as np
import pandas as pd

from .core import SpatialTools


def write_bundle(spatial, target):
    arrays = {"version": np.array(1), "image": spatial._pic,
              "levels": np.array(list(spatial.container), dtype=str)}
    if spatial._low_pic is not None:
        arrays["low_image"] = spatial._low_pic
    for index, entry in enumerate(spatial.container.values()):
        coords = entry["obsm"]
        arrays[f"barcode_{index}"] = coords["barcode"].to_numpy(dtype=str)
        arrays[f"xy_{index}"] = coords[["__x", "__y"]].to_numpy(dtype=float)
        arrays[f"size_{index}"] = np.array(entry["point_size"], dtype=float)
    if any(array.dtype.hasobject for array in arrays.values()):
        raise ValueError("Spatial bundles cannot contain Python objects")
    np.savez_compressed(target, **arrays)


def _read_image(array):
    if array.dtype.kind not in "buif" or array.ndim not in (2, 3) or not array.size:
        raise ValueError("Invalid image in spatial bundle")
    if array.ndim == 3 and array.shape[-1] not in (3, 4):
        raise ValueError("Expected an RGB or RGBA image")
    return array


def read_bundle(content):
    """Load uploaded bytes without unpickling Python objects."""
    with np.load(BytesIO(content), allow_pickle=False) as arrays:
        if arrays["version"].item() != 1:
            raise ValueError("Unsupported spatial bundle version")
        image = _read_image(arrays["image"])
        low_image = _read_image(arrays["low_image"]) if "low_image" in arrays else None
        levels = arrays["levels"]
        if levels.ndim != 1 or levels.dtype.kind != "U" or not len(levels):
            raise ValueError("Spatial bundle requires named resolutions")
        if len(set(levels)) != len(levels) or any(not level for level in levels):
            raise ValueError("Spatial bundle resolution names must be unique and nonempty")

        container = {}
        for index, level in enumerate(levels):
            barcodes = arrays[f"barcode_{index}"]
            xy = arrays[f"xy_{index}"]
            point_size = float(arrays[f"size_{index}"].item())
            if barcodes.ndim != 1 or barcodes.dtype.kind != "U" or not len(barcodes):
                raise ValueError("Spatial bundle requires spot barcodes")
            if xy.shape != (len(barcodes), 2) or xy.dtype.kind not in "uif" or not np.isfinite(xy).all():
                raise ValueError("Invalid spot coordinates in spatial bundle")
            if not np.isfinite(point_size) or point_size <= 0:
                raise ValueError("Invalid spot size in spatial bundle")
            coords = pd.DataFrame(xy, columns=["__x", "__y"])
            coords.insert(0, "barcode", barcodes)
            container[str(level)] = {"obsm": coords, "point_size": point_size}

    return SpatialTools.from_arrays(image, container, low_pic=low_image)
