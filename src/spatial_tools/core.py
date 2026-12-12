"""Spatial images, barcode coordinates, and the public plotting API."""

import gzip
import pickle
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib import image
import numpy as np
import pandas as pd
import seaborn as sns

from ._plot_data import (
    crop_plot_coordinates,
    plot_annotations,
    prepare_features,
    resolve_resolution,
    scale_plot_coordinates,
)
from .rendering import matplotlib as matplotlib_renderer
from .rendering import plotly as plotly_renderer


class SpatialTools:
    # 0.1
    AUTO_SIZE_DISCRETE = {'L1': 1, 'L2': 0.02, 'L3': 0.1, 'L4': 0.4, 'L5': 0.4, 'L6': 0.4, 'L7': 1, 'L13': 1}
    AUTO_SIZE_CONTINUOUS = {'L1': 1, 'L2': 0.1, 'L3': 0.4, 'L4': 0.6, 'L5': 0.6, 'L6': 0.6, 'L7': 0.9, 'L13': 1}

    def __init__(self, pic, barcodes_pos, low_pic=None):
        low_image = self._read_low_image(low_pic) if low_pic else None
        self._initialize(image.imread(pic), self._make_container(barcodes_pos), low_image)

    def _initialize(self, picture, container, low_picture):
        self._pic = picture
        self._low_pic = low_picture
        self._low_contain = low_picture is not None
        if self._low_contain:
            self.low_scalar = self._cal_zoom_rate(*low_picture.shape[:2])
        self.container = container
        self.scalar = self._cal_zoom_rate(*picture.shape[:2])

    @classmethod
    def from_arrays(cls, picture, container, low_pic=None):
        spatial = cls.__new__(cls)
        spatial._initialize(picture, container, low_pic)
        return spatial

    @staticmethod
    def _read_low_image(path):
        picture = image.imread(path)
        return picture[:, :, :3] if picture.ndim == 3 else picture

    def __setstate__(self, state):
        self.__dict__.update(state)
        if "container" not in state and {"obsm", "point_size"} <= state.keys():
            coordinates = state["obsm"]
            if {"x", "y"} <= set(coordinates.columns) and "__x" not in coordinates and "__y" not in coordinates:
                coordinates = coordinates.rename(columns={"x": "__x", "y": "__y"})
            level = state.get("level") or resolve_resolution(coordinates)
            self.container = {level: {"obsm": coordinates, "point_size": state["point_size"]}}

    def __str__(self):
        info = 'low pic: {}\nlevel: {}\nscalar: {}'. \
            format('True' if self._low_contain else 'False',
                   list(self.container.keys()), self.scalar)
        return info

    def _make_container(self, barcodes_pos):
        """Read the spot table and marker size for each resolution."""
        resolutions = {}

        if not isinstance(barcodes_pos, list):
            barcodes_pos = [barcodes_pos]

        for coordinate_file in barcodes_pos:
            coordinates = pd.read_csv(coordinate_file, sep='\t', names=['barcode', '__x', '__y'])
            level = resolve_resolution(coordinates)
            if level in resolutions:
                raise ValueError(f"Multiple coordinate files contain resolution {level}")
            resolutions[level] = {"obsm": coordinates, "point_size": self._auto_cal_radius(coordinates)}

        return resolutions

    def _prepare_plot_data(self, adata):
        annotations = plot_annotations(adata)
        level = resolve_resolution(annotations)
        if level not in self.container:
            available = ", ".join(self.container)
            raise ValueError(f"No coordinates for barcode resolution {level}. Available: {available}")
        resolution = self.container[level]
        plot_data = resolution['obsm'].merge(annotations, on='barcode')
        if plot_data.empty:
            raise ValueError('barcodes of pic and matrix are inconsistent ...')

        return plot_data, level, resolution['point_size']

    @property
    def pic(self):
        return plt.imshow(self._pic)

    @property
    def low_pic(self):
        if not self._low_contain:
            raise ValueError('no low pic in SpatialTools')
        else:
            return plt.imshow(self._low_pic)

    @staticmethod
    def check_dir_exists(filename):
        if not Path(filename).parent.exists():
            Path(filename).parent.mkdir(exist_ok=True, parents=True)

    def save_to(self, filename='S1000'):
        self.check_dir_exists(filename)
        with gzip.open(filename + '.len', 'wb') as f:
            pickle.dump(self, f, pickle.HIGHEST_PROTOCOL)

    @staticmethod
    def load_from(filename):
        """Load a legacy pickle from a trusted local source."""
        with gzip.open(filename, 'rb') as f:
            return _SpatialToolsUnpickler(f).load()

    @staticmethod
    def _cal_zoom_rate(width, height):
        """from litt@biomarker.com.cn SpatialCluster_split"""
        std_width = 1000
        std_height = std_width / (46 * 31) * (46 * 36 * np.sqrt(3) / 2.0)
        if std_width / std_height > width / height:
            scale = width / std_width
        else:
            scale = height / std_height
        return scale

    @staticmethod
    def _auto_cal_radius(cluster_pos_df):
        """from litt@biomarker.com.cn SpatialCluster_split"""
        radius = 999999
        pref_pos = [0, 0]
        for index, item in cluster_pos_df.iterrows():
            if index != 0:
                curr_pos = [item['__y'], item['__x']]
                center_dist = np.sqrt((curr_pos[0] - pref_pos[0]) ** 2 + (curr_pos[1] - pref_pos[1]) ** 2)
                if center_dist < radius:
                    radius = center_dist
            pref_pos = [item['__y'], item['__x']]
            if index > 1000:
                break
        radius = round(radius * 0.618 / 2)
        if radius < 1:
            radius = 1

        return radius

    def _plot_save(self, fig: plt, to_save, dpi):
        self.check_dir_exists(to_save)

        fig.savefig('{}.png'.format(to_save), bbox_inches='tight', dpi=dpi)
        fig.savefig('{}.pdf'.format(to_save), bbox_inches='tight')

    @staticmethod
    def resolve_para_to_list_tuple_dict(input_str, instance_type, element_type=None):
        if instance_type == dict:
            res = {str(_[0]).strip(): str(_[1]).strip() for _ in
                   [i.split(':') for i in input_str.replace('{', '').replace('}', '').split(',')]}

        else:
            res = instance_type(
                [element_type(i.strip()) for i in input_str.replace(')', '').replace('(', '').split(',')])

        return res

    @staticmethod
    def _lighten_color(color, amount=0.5):
        """
        Lightens the given color by multiplying (1-luminosity) by the given amount.
        Input can be matplotlib color string, hex string, or RGB tuple.
        Examples:
        >> lighten_color('g', 0.3)
        >> lighten_color('#F034A3', 0.6)
        >> lighten_color((.3,.55,.1), 0.5)
        """
        import matplotlib.colors as mc
        import colorsys
        try:
            c = mc.cnames[color]
        except (KeyError, TypeError):
            c = color
        c = colorsys.rgb_to_hls(*mc.to_rgb(c))
        return colorsys.hls_to_rgb(c[0], 1 - amount * (1 - c[1]), c[2])

    def _prepare_plot_coordinates(self, plot_data, *, low_pic, crop_coord, round_coordinates):
        picture = self._low_pic if low_pic else self._pic
        scale = self.low_scalar if low_pic else self.scalar
        plot_data = scale_plot_coordinates(plot_data, scale, round_coordinates=round_coordinates)

        if crop_coord:
            return crop_plot_coordinates(plot_data, picture, crop_coord)
        return picture, plot_data

    def s1000_spatial_plot(self, adata,
                           color='seurat_clusters',
                           groups=None,
                           size=1,
                           size_auto=False,
                           alpha=1,
                           alpha_map_to_value=False,
                           cmap='viridis',
                           value_limits=None,
                           figsize=(10, 10),
                           crop_coord=None,
                           to_save=None,
                           darken=None,
                           return_fig=False,
                           return_table=False,
                           feature=None,
                           split=False,
                           ncol=2,
                           color_dict: dict = None,
                           hspace=None,
                           dpi=500,
                           wspace=None,
                           para_dict=None,
                           draw_pic=True,
                           low_pic=False,
                           interactive=False,
                           pic_only=False,
                           run_dash=False,
                           **kwargs):
        """Join spot annotations to coordinates and render a spatial figure.

        Pass `color` for categorical plots or `feature` for continuous plots.
        Barcode identifiers come from the annotation column or observation index.
        `crop_coord` specifies half-open row and column bounds on the selected image.
        Interactive plots return a Plotly figure and support one continuous feature.
        Static plots can optionally return the Matplotlib figure and its data.
        """
        if color == 'class':
            raise ValueError('Rename the class column before plotting it')

        if low_pic and not self._low_contain:
            raise ValueError('no low pic in SpatialTools')

        plot_data, level, point_size = self._prepare_plot_data(adata)
        size_multiplier = size
        marker_size = point_size ** 2 if size_multiplier == 1 else point_size ** 2 * size_multiplier
        interactive_plot = interactive or run_dash

        if not feature:
            plot_data[color] = plot_data[color].astype(str)
            all_categories = plot_data[color].value_counts().index.tolist()
            categories = all_categories

            if groups:
                unknown = set(groups).difference(all_categories)
                if unknown:
                    raise ValueError(f"Unknown groups for {color}: {', '.join(sorted(map(str, unknown)))}")
                plot_data = plot_data.loc[plot_data[color].isin(groups)].copy()
                plot_data[color] = pd.Categorical(plot_data[color], categories=groups, ordered=True)
                categories = list(groups)

            if color_dict:
                missing = [category for category in categories if category not in color_dict]
                if missing:
                    raise ValueError(f"Missing colors for: {', '.join(missing)}")
                palette = {category: color_dict[category] for category in categories}
            else:
                palette_name = "Paired" if len(all_categories) <= 12 else None
                default_colors = dict(zip(all_categories, sns.color_palette(palette_name, len(all_categories))))
                palette = {category: default_colors[category] for category in categories}

            if darken:
                palette = {category: self._lighten_color(value, darken) for category, value in palette.items()}

            plot_pic, plot_data = self._prepare_plot_coordinates(
                plot_data, low_pic=low_pic, crop_coord=crop_coord, round_coordinates=True
            )

            if size_auto:
                marker_size *= self.AUTO_SIZE_DISCRETE[level]

            grouped = plot_data.groupby(color, observed=False)

            if interactive_plot:
                return plotly_renderer.render_categorical(
                    plot_data_grouped=grouped, pic=plot_pic, color=color, color_dict=palette,
                    size=marker_size, alpha=alpha, figsize=figsize, pic_only=pic_only,
                    draw_pic=draw_pic, to_save=to_save,
                )

            fig = matplotlib_renderer.render_categorical(
                grouped, categories, plot_pic, palette, marker_size, alpha, figsize,
                split=split, ncol=ncol, para_dict=para_dict, draw_pic=draw_pic,
                wspace=wspace, hspace=hspace,
            )

        else:
            if interactive_plot and isinstance(feature, list) and len(feature) != 1:
                raise ValueError("Interactive continuous plots require exactly one feature")
            plot_data, features = prepare_features(adata, plot_data, feature)
            if not features:
                raise ValueError(f"No matching features found for {feature!r}")
            if interactive_plot and len(features) != 1:
                raise ValueError("Interactive continuous plots require exactly one matching feature")

            if size_auto:
                marker_size *= self.AUTO_SIZE_CONTINUOUS[level]

            plot_para_dict = {'xlabel': 'S1000 spatial 1', 'ylabel': 'S1000 spatial 2',
                              'show_ticks_and_labels': True, 'shrink': 0.4, 'pad': 0.05}

            if para_dict:
                plot_para_dict = matplotlib_renderer.update_plot_options(plot_para_dict, para_dict)

            plot_pic, plot_data = self._prepare_plot_coordinates(
                plot_data, low_pic=low_pic, crop_coord=crop_coord, round_coordinates=False
            )

            if interactive_plot:
                return plotly_renderer.render_continuous(
                    plot_data=plot_data, pic=plot_pic, feature=features[0], size=marker_size,
                    alpha=alpha, cmap=cmap, to_save=to_save, pic_only=pic_only,
                    figsize=figsize, draw_pic=draw_pic,
                )

            fig = matplotlib_renderer.render_continuous(
                plot_data, features, plot_pic, marker_size, alpha, cmap, figsize, plot_para_dict,
                ncol=ncol, alpha_map_to_value=alpha_map_to_value, value_limits=value_limits,
                draw_pic=draw_pic, wspace=wspace, hspace=hspace,
            )

        if to_save:
            self._plot_save(fig, to_save=to_save, dpi=dpi)

        if return_fig and return_table:
            return fig, plot_data

        if return_fig:
            return fig

        if return_table:
            return plot_data


class LenObjet(SpatialTools):
    """Legacy spatial object that preserves all low-resolution image channels."""

    @staticmethod
    def _read_low_image(path):
        return image.imread(path)


class _SpatialToolsUnpickler(pickle.Unpickler):
    """Resolve names recorded by earlier SpatialTools releases."""

    def find_class(self, module, name):
        if name == "LenObjet" and module in {"spatial_tools", "spatial_tools._len_obj", "_len_obj"}:
            return LenObjet
        if name == "SpatialTools" and module in {
            "spatial_tools",
            "spatial_tools.spatial_tools",
            "spatial_tools.spatial_tools_origin",
            "spatial_tools_origin",
        }:
            return SpatialTools
        return super().find_class(module, name)
