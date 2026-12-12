"""Dash callbacks for session data, spatial plots, and downloads."""

import json
import logging
import math
import re
from uuid import uuid4
from zipfile import BadZipFile

import anndata
from dash import Input, Output, State, dcc, no_update
from dash.exceptions import PreventUpdate
import pandas as pd
import plotly.express as px
import scanpy as sc

from .._plot_data import crop_image
from ..bundle import read_bundle, write_bundle
from ..core import SpatialTools
from ..rendering.plotly import render_image
from .state import current_state
from .uploads import decode_upload, load_annotations, staged_files


logger = logging.getLogger(__name__)


def selected_barcodes(selection):
    barcodes = []
    for point in (selection or {}).get("points", []):
        value = point.get("text")
        if isinstance(value, str):
            if value.startswith("barcode:"):
                match = re.match(r"barcode:\s*(\S+)", value)
                if match:
                    barcodes.append(match[1])
            else:
                barcodes.append(value)
    return barcodes


def annotation_options(adata):
    if isinstance(adata, anndata.AnnData):
        return list(adata.obs.columns), list(adata.var_names)
    if isinstance(adata, pd.DataFrame):
        return list(adata.columns), list(adata.columns)
    return [], []


def message_figure(text, size):
    return {
        "layout": {
            "xaxis": {"visible": False},
            "yaxis": {"visible": False},
            "annotations": [
                {"text": text, "xref": "paper", "yref": "paper",
                 "showarrow": False, "font": {"size": size}}
            ],
        }
    }


def layout_figure(figure):
    figure.update_layout(width=1000, height=1000, autosize=True, margin=dict(l=5, r=5, t=5, b=5))
    return figure


def _observations(adata):
    return adata.obs if isinstance(adata, anndata.AnnData) else adata


def _download_h5ad(adata, filename):
    with staged_files({}) as directory:
        path = directory / filename
        adata.write_h5ad(path)
        return dcc.send_file(path)


def register_callbacks(app):
    @app.callback(
        Output("annotations_revision", "data"), Output("annotations_upload_status", "children"),
        Input("upload_adata", "contents"), State("upload_adata", "filename"),
        prevent_initial_call=True,
    )
    def upload_adata(contents, filenames):
        if not contents:
            raise PreventUpdate
        try:
            files = decode_upload(contents, filenames, suffixes={".csv", ".xls", ".loom", ".h5ad"}, max_files=20)
            datasets = load_annotations(files)
        except (KeyError, OSError, TypeError, ValueError):
            logger.exception("Could not read the uploaded annotation files")
            return no_update, "Could not read annotation files"
        state = current_state()
        state.datasets.update(datasets)
        return uuid4().hex, f"Uploaded {len(datasets)} files"

    @app.callback(
        Output("spatial_revision", "data"), Output("spatial_upload_status", "children"),
        Input("upload_spatial_tools", "contents"), State("upload_spatial_tools", "filename"),
        prevent_initial_call=True,
    )
    def upload_spatial_data(contents, filename):
        if not contents:
            raise PreventUpdate
        try:
            files = decode_upload(contents, filename, suffixes={".npz"}, max_files=1)
            spatial = read_bundle(next(iter(files.values())))
        except (KeyError, OSError, TypeError, ValueError, BadZipFile):
            logger.exception("Could not read the uploaded spatial bundle")
            return no_update, "Upload a SpatialTools .npz bundle"
        current_state().spatial = spatial
        return uuid4().hex, "Levels: " + ", ".join(spatial.container)

    @app.callback(
        Output("selected_adata", "options"), Output("choice-h5ad", "options"), Output("choice-others", "options"),
        Input("annotations_revision", "data"),
    )
    def list_adata(_annotations_revision):
        datasets = current_state().datasets
        h5ad = [name for name, item in datasets.items() if isinstance(item, anndata.AnnData)]
        tables = [name for name, item in datasets.items() if isinstance(item, pd.DataFrame)]
        return list(datasets), h5ad, tables

    @app.callback(
        Output("color_by", "options"), Output("density_by", "options"), Output("feature", "options"),
        Input("selected_adata", "value"), Input("annotations_revision", "data"),
    )
    def get_adata(selected, _annotations_revision):
        color, features = annotation_options(current_state().dataset(selected))
        return color, color, features

    @app.callback(
        Output("groups", "options"), Input("color_by", "value"), Input("selected_adata", "value"),
        Input("annotations_revision", "data"),
    )
    def set_groups_value(color_by, selected, _annotations_revision):
        observations = _observations(current_state().dataset(selected))
        if observations is None or color_by not in observations:
            return []
        return observations[color_by].astype(str).unique().tolist()

    @app.callback(Output("selected-data", "children"), Input("cluster-graph", "selectedData"))
    def display_selected_data(selection):
        return json.dumps(selected_barcodes(selection) if selection else "Please use lasso or box select")

    @app.callback(
        Output("download-text-index", "data"), Input("selected_barcodes", "n_clicks"),
        State("cluster-graph", "selectedData"), prevent_initial_call=True,
    )
    def download_barcodes(clicks, selection):
        barcodes = selected_barcodes(selection)
        if not clicks or not barcodes:
            raise PreventUpdate
        return dict(content=json.dumps(barcodes), filename="selected_barcodes.json")

    @app.callback(
        Output("gene_number_density", "figure"), Input("density_by", "value"), Input("color_by", "value"),
        Input("groups", "value"), Input("cluster-graph", "selectedData"), Input("selected_adata", "value"),
        Input("annotations_revision", "data"),
    )
    def make_density(density_by, color_by, groups, selection, selected, _annotations_revision):
        frame = _observations(current_state().dataset(selected))
        if frame is None or density_by not in frame:
            return message_figure("Please select a density value", 20)
        barcodes = selected_barcodes(selection)
        if barcodes:
            keys = frame["barcode"] if "barcode" in frame else frame.index
            frame = frame.loc[keys.isin(barcodes)]
        elif groups and color_by in frame:
            frame = frame.loc[frame[color_by].astype(str).isin(groups)]
        figure = px.histogram(frame[density_by])
        figure.update_layout(xaxis_title=None, yaxis_title=None)
        return figure

    @app.callback(
        Output("cluster-graph", "figure"), Input("selected_adata", "value"), Input("spatial_revision", "data"),
        Input("annotations_revision", "data"), Input("color_by", "value"), Input("alpha", "value"),
        Input("feature", "value"), Input("image_mode", "value"), Input("cmap", "value"),
        Input("point_size", "value"), Input("groups", "value"), Input("x1", "value"), Input("x2", "value"),
        Input("y1", "value"), Input("y2", "value"),
    )
    def make_graph(selected, _spatial_revision, _annotations_revision, color_by, alpha, feature, image_mode,
                   cmap, point_size, groups, x1, x2, y1, y2):
        state = current_state()
        spatial = state.spatial
        if spatial is None:
            return message_figure("Please upload a spatial .npz bundle", 25)

        low_pic = image_mode == "low He" and spatial._low_pic is not None
        crop = None
        if all(value is not None for value in (x1, x2, y1, y2)):
            col_start, col_stop, row_start, row_stop = map(math.ceil, (x1, x2, y1, y2))
            crop = (row_start, row_stop, col_start, col_stop)

        try:
            if image_mode == "only He" or not (color_by or feature):
                picture = spatial._low_pic if low_pic else spatial._pic
                if crop is not None:
                    picture, _ = crop_image(picture, crop)
                return layout_figure(render_image(picture))

            adata = state.dataset(selected)
            if adata is None or point_size is None:
                raise PreventUpdate
            figure = spatial.s1000_spatial_plot(
                adata=adata, color=color_by, feature=feature, size=float(point_size), cmap=cmap,
                groups=groups, crop_coord=crop, draw_pic=image_mode != "no He",
                low_pic=low_pic, alpha=alpha, interactive=True,
            )
        except ValueError as exc:
            return message_figure(str(exc), 25)
        except (KeyError, TypeError):
            logger.exception("Could not draw the selected spatial data")
            return message_figure("Check the selected plot parameters", 25)
        figure.update_layout(uirevision=True)
        return figure

    @app.callback(
        Output("down-load-re-clustered-h5ad", "data"), Output("loading-clustering", "children"),
        Input("Re-cluster", "n_clicks"), State("cluster-graph", "selectedData"),
        State("cluster-labels", "value"), State("cluster-method", "value"), State("n_PCAs", "value"),
        State("resolution", "value"), State("n_top_genes", "value"), State("n_neighbors", "value"),
        State("selected_adata", "value"), prevent_initial_call=True,
    )
    def re_cluster(clicks, selection, labels, method, n_pcs, resolution, n_genes, n_neighbors, selected):
        adata = current_state().dataset(selected)
        barcodes = selected_barcodes(selection)
        if not clicks or not barcodes or not isinstance(adata, anndata.AnnData):
            raise PreventUpdate
        if not labels or method not in {"leiden", "louvain"} or any(
            value is None for value in (n_pcs, resolution, n_genes, n_neighbors)
        ):
            return no_update, "Set the clustering parameters"
        try:
            subset = adata[barcodes, :].copy()
            sc.pp.normalize_total(subset, inplace=True)
            sc.pp.log1p(subset)
            sc.pp.highly_variable_genes(subset, flavor="seurat", n_top_genes=int(n_genes))
            sc.pp.pca(subset, n_comps=int(n_pcs))
            sc.pp.neighbors(subset, n_neighbors=int(n_neighbors))
            cluster = sc.tl.leiden if method == "leiden" else sc.tl.louvain
            cluster(subset, key_added=labels, resolution=float(resolution))
            return _download_h5ad(subset, "results.h5ad"), None
        except (KeyError, TypeError, ValueError):
            logger.exception("Could not cluster the selected spots")
            return no_update, "Could not cluster the selected spots"

    for component, target, suffixes, maximum in (
        ("make_h5ad_file", "matrix_upload_status", {".gz"}, 3),
        ("tiff_file", "high_image_upload_status", {".tif", ".tiff"}, 1),
        ("png_file", "low_image_upload_status", {".png"}, 1),
        ("pos_files", "coordinate_upload_status", {".gz", ".tsv"}, 10),
    ):
        register_input_upload(app, component, target, suffixes, maximum)

    @app.callback(
        Output("download-h5ad", "data"), Output("making h5ad", "children"),
        Input("run_make_h5ad", "n_clicks"), State("sample_name", "value"),
        prevent_initial_call=True,
    )
    def make_h5ad(clicks, sample_name):
        if not clicks:
            raise PreventUpdate
        files = current_state().uploads.get("make_h5ad_file", {})
        required = {"barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"}
        if set(files) != required:
            return no_update, "Upload barcodes.tsv.gz, features.tsv.gz, and matrix.mtx.gz"
        try:
            with staged_files(files) as directory:
                adata = sc.read_10x_mtx(directory, cache=False)
            adata.var_names_make_unique()
            adata.obs["sample"] = sample_name
            sc.pp.filter_cells(adata, min_genes=0)
            sc.pp.filter_cells(adata, min_counts=0)
            return _download_h5ad(adata, "results.h5ad"), None
        except (OSError, KeyError, TypeError, ValueError):
            logger.exception("Could not create the AnnData file")
            return no_update, "Could not create the .h5ad file"

    @app.callback(
        Output("download_spatial_bundle", "data"), Output("spatial_bundle_status", "children"),
        Input("create_spatial_bundle", "n_clicks"), prevent_initial_call=True,
    )
    def make_spatial_bundle(clicks):
        if not clicks:
            raise PreventUpdate
        uploads = current_state().uploads
        high = uploads.get("tiff_file", {})
        low = uploads.get("png_file", {})
        coords = uploads.get("pos_files", {})
        if not high or not coords:
            return no_update, "Upload a TIFF image and barcode coordinates"
        try:
            with staged_files({**high, **low, **coords}) as directory:
                spatial = SpatialTools(
                    pic=directory / next(iter(high)),
                    low_pic=directory / next(iter(low)) if low else None,
                    barcodes_pos=[directory / name for name in coords],
                )
            return dcc.send_bytes(lambda stream: write_bundle(spatial, stream), "spatial_data.npz"), None
        except (OSError, KeyError, TypeError, ValueError):
            logger.exception("Could not create the spatial bundle")
            return no_update, "Could not create the spatial .npz bundle"

    @app.callback(
        Output("download-merge", "data"), Output("making merge", "children"),
        Input("run_merge", "n_clicks"), State("choice-h5ad", "value"),
        State("choice-others", "value"), prevent_initial_call=True,
    )
    def merge_data(clicks, h5ad_name, other_name):
        if not clicks:
            raise PreventUpdate
        datasets = current_state().datasets
        h5ad, other = datasets.get(h5ad_name), datasets.get(other_name)
        if not isinstance(h5ad, anndata.AnnData) or not isinstance(other, pd.DataFrame):
            return no_update, "Choose an AnnData file and an annotation table"
        adata = h5ad.copy()
        obs = adata.obs.copy()
        table = other.copy()
        for frame in (obs, table):
            if "barcode" not in frame:
                frame["barcode"] = frame.index
            frame.index = frame.index.rename(None)
        try:
            adata.obs = obs.merge(table, how="left", on="barcode", validate="many_to_one").set_index("barcode")
            return _download_h5ad(adata, "merged_data.h5ad"), None
        except (TypeError, ValueError):
            logger.exception("Could not merge the annotation data")
            return no_update, "Could not merge by barcode"


def register_input_upload(app, component, target, suffixes, max_files):
    @app.callback(
        Output(target, "children"), Input(component, "contents"), State(component, "filename"),
        prevent_initial_call=True,
    )
    def read_input(contents, filenames):
        if not contents:
            raise PreventUpdate
        try:
            files = decode_upload(contents, filenames, suffixes=suffixes, max_files=max_files)
        except (OSError, TypeError, ValueError):
            logger.exception("Could not read %s", component)
            current_state().uploads.pop(component, None)
            return "Could not read uploaded files"
        current_state().uploads[component] = files
        return ", ".join(files)
