"""Regression checks for shared spatial plot preparation."""

import unittest

import matplotlib.pyplot as plt
from matplotlib.colors import to_hex
import numpy as np
import pandas as pd

from spatial_tools import SpatialTools
from spatial_tools._plot_data import crop_plot_coordinates


class SpatialPlotTests(unittest.TestCase):
    def setUp(self):
        self.addCleanup(plt.close, "all")
        self.image = np.zeros((10, 10, 3), dtype=np.uint8)
        self.spots = pd.DataFrame({
            "barcode": ["L7_1", "L7_2", "L7_3", "L7_4"],
            "__x": [0, 4, 5, 4],
            "__y": [0, 4, 4, 5],
        })
        self.spatial = SpatialTools.from_arrays(self.image, {"L7": {"obsm": self.spots, "point_size": 1}})
        self.annotations = pd.DataFrame({
            "barcode": self.spots["barcode"],
            "cell_type": ["A", "B", "A", "B"],
            "count": [1, 2, 3, 4],
            "score": [0.1, 0.2, 0.3, 0.4],
        })

    def test_crop_excludes_the_image_end_edges(self):
        picture, table = crop_plot_coordinates(self.spots, self.image, (0, 5, 0, 5))
        self.assertEqual(picture.shape, (5, 5, 3))
        self.assertEqual(table["barcode"].tolist(), ["L7_1", "L7_2"])

        picture, table = crop_plot_coordinates(self.spots, self.image[:, :, 0], (3, 20, 3, 20))
        self.assertEqual(picture.shape, (7, 7))
        self.assertEqual(table[["__x", "__y"]].values.tolist(), [[1, 1], [2, 1], [1, 2]])

    def test_custom_and_default_colors_match_between_backends(self):
        for palette in (None, {"A": "#112233", "B": "#445566"}):
            with self.subTest(palette=palette):
                params = {"color": "cell_type", "color_dict": palette}
                mpl = self.spatial.s1000_spatial_plot(self.annotations, **params, return_fig=True)
                static_colors = {artist.get_label(): to_hex(artist.get_facecolors()[0])
                                 for artist in mpl.axes[0].collections}
                plotly = self.spatial.s1000_spatial_plot(self.annotations, **params, interactive=True)
                interactive_colors = {trace.name: trace.marker.color[0]
                                      for trace in plotly.data if trace.type == "scattergl"}
                self.assertEqual(static_colors, interactive_colors)
                if palette:
                    self.assertEqual(interactive_colors, palette)

    def test_interactive_plot_rejects_multiple_features(self):
        with self.assertRaisesRegex(ValueError, "require exactly one feature"):
            self.spatial.s1000_spatial_plot(self.annotations, feature=["count", "score"], interactive=True)

    def test_resolution_errors_identify_the_bad_input(self):
        inputs = (
            ([], "No barcodes"),
            (["L4_3"], "No coordinates for barcode resolution L4"),
            (["L7_1", "L4_3"], "Expected one barcode resolution, found L4, L7"),
        )
        for barcodes, expected in inputs:
            with self.subTest(barcodes=barcodes), self.assertRaisesRegex(ValueError, expected):
                self.spatial.s1000_spatial_plot(pd.DataFrame({"barcode": barcodes}), color="cell_type")
