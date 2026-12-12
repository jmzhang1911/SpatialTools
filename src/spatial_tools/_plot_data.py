"""Prepare spot annotations and coordinates for spatial plots."""

import anndata
import pandas as pd


def resolve_resolution(annotations):
    """Read the single resolution prefix shared by the supplied barcodes."""
    barcodes = annotations["barcode"] if "barcode" in annotations else annotations.index
    if len(barcodes) == 0:
        raise ValueError("No barcodes were provided")
    if barcodes.isna().any():
        raise ValueError("Barcodes must not be missing")

    resolutions = {str(barcode).partition("_")[0] for barcode in barcodes}
    if "" in resolutions:
        raise ValueError("Barcodes must have a resolution prefix")
    if len(resolutions) != 1:
        raise ValueError(f"Expected one barcode resolution, found {', '.join(sorted(resolutions))}")
    return resolutions.pop()


def plot_annotations(adata):
    if isinstance(adata, anndata.AnnData):
        annotations = adata.obs.copy()
        annotations["barcode"] = annotations.index
    elif isinstance(adata, pd.DataFrame):
        annotations = adata.copy()
        if "barcode" not in annotations.columns:
            annotations["barcode"] = annotations.index
    else:
        raise TypeError("adata must be an AnnData or pandas DataFrame")

    annotations.index.name = None
    return annotations


def scale_plot_coordinates(plot_data, scale, *, round_coordinates):
    columns = ["__x", "__y"]
    coordinates = plot_data[columns] * scale
    if round_coordinates:
        coordinates = coordinates.round(2)
    plot_data[columns] = coordinates
    return plot_data


def crop_image(picture, crop_coord):
    """Crop the image and return the actual half-open bounds of the slice."""
    row_start, row_stop, col_start, col_stop = map(int, crop_coord)
    row_start, row_stop, _ = slice(row_start, row_stop).indices(picture.shape[0])
    col_start, col_stop, _ = slice(col_start, col_stop).indices(picture.shape[1])
    if row_start >= row_stop or col_start >= col_stop:
        raise ValueError("The crop does not contain any pixels")
    return picture[row_start:row_stop, col_start:col_stop], (row_start, row_stop, col_start, col_stop)


def crop_plot_coordinates(plot_data, picture, crop_coord):
    """Keep spots inside the image slice and offset them by its origin."""
    picture, (row_start, row_stop, col_start, col_stop) = crop_image(picture, crop_coord)
    in_crop = (
        plot_data["__x"].between(col_start, col_stop, inclusive="left")
        & plot_data["__y"].between(row_start, row_stop, inclusive="left")
    )
    cropped = plot_data.loc[in_crop].copy()
    cropped["__x"] -= col_start
    cropped["__y"] -= row_start
    return picture, cropped


def prepare_features(adata, plot_data, features):
    if not isinstance(features, list):
        features = [features]
    if not isinstance(adata, anndata.AnnData):
        return plot_data, [feature for feature in features if feature in adata.columns]

    observed = [feature for feature in features if feature in adata.obs.columns]
    gene_ids = adata.var.get("gene_ids", adata.var_names)
    selected = gene_ids.isin(features) | adata.var_names.isin(features)
    genes = adata.var_names[selected].tolist()
    if genes:
        values = adata[:, genes].to_df()
        values.index = values.index.rename(None)
        values["barcode"] = values.index
        plot_data = plot_data.merge(values, on="barcode")
    return plot_data, observed + genes
