# SpatialTools

SpatialTools 是面向 S1000 空间转录组数据的可视化工具。可以把 spot 注释叠加到 H&E 组织图上，按细胞类型着色或分面，也可以在 Dash 网页里筛选、缩放和导出选区。

![Spatial App 设计脑图](docs/spatial-app-preview.png)

## 效果演示

**L7 细胞类型叠加** · [原始 Notebook](vignettes/legacy_spatial_examples.ipynb)

![L7 spot 按细胞类型着色并叠加到 H&E 切片](docs/images/l7-cell-types.jpg)

**L5 细胞类型分面**

[![L5 细胞类型分面图](docs/images/l5-cell-type-facets.jpg)](docs/images/l5-cell-type-facets.jpg)

**Dash 套索选点** · 点击 **Lasso Select** 圈选 spot，再用 **Download selected** 导出 barcode。[筛选细胞类型 GIF](docs/images/dash-color-and-filter.gif)

<img src="docs/images/dash-lasso-and-export.gif" alt="在 Dash 中使用套索选取 spot 并下载 barcode" width="720">

## 快速体验

在仓库根目录运行，然后打开 [本地 Dash](http://127.0.0.1:5070)，在 **Color by** 选择 `cell_type`。

```bash
uv sync --locked
uv run --locked spatialtools-app --demo
```

Python 用法见 [Quick Start Notebook](vignettes/quick_start.ipynb)。
