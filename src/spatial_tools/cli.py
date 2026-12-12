import argparse
import logging
from pathlib import Path

import pandas as pd
import scanpy as sc

from .core import SpatialTools



def _load_demo(data_dir):
    legacy = data_dir / "mouse.len"
    if legacy.is_file():
        spatial = SpatialTools.load_from(legacy)
        adata = pd.read_csv(data_dir / "L7_heAuto_RCTD.xls", sep="\t")
        return spatial, adata.rename(columns={"class": "cell_type"})

    image = data_dir / "tissue_lowres.png"
    if not image.is_file():
        image = data_dir / "tissue.png"
    spatial = SpatialTools(image, data_dir / "barcodes_pos.tsv")
    adata = pd.read_csv(data_dir / "annotations.tsv", sep="\t")
    adata["cell_type"] = adata["cell_type"].fillna("Unassigned")
    return spatial, adata


def web_main(app=None):
    from .dashboard.app import create_app

    parser = argparse.ArgumentParser(description="Start the SpatialTools dashboard")
    parser.add_argument("--host", default="127.0.0.1", help="Host to listen on")
    parser.add_argument("--port", type=int, default=5070, help="Port to listen on")
    parser.add_argument("--demo", action="store_true", help="Open the dashboard with the L7 demo data")
    parser.add_argument(
        "--demo-data-dir", type=Path, help="Path to local demo data (default: vignettes/l7_data)"
    )
    args = parser.parse_args()

    if args.demo or args.demo_data_dir is not None:
        data_dir = args.demo_data_dir or Path("vignettes/l7_data")
        try:
            spatial, adata = _load_demo(data_dir)
        except (OSError, ValueError) as exc:
            parser.error(f"Could not load the demo in {data_dir}: {exc}")
        app = create_app(spatial, adata)
    elif app is None:
        app = create_app()
    app.run_server(debug=False, mode="external", host=args.host, port=args.port)


def main():
    logging.basicConfig(level=logging.INFO)
    desc = """
    Version: Version v2
    Contact: zhangjm <zhangjm@biomarker.com.cn>
    Program Date: 2022.10.25
    Description: spatial tools
    """

    parser = argparse.ArgumentParser(description=desc, formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument('--pic', type=str, help='seurat_obj')
    parser.add_argument('--barcodes_pos', type=str, help='barcodes pos')
    parser.add_argument('--adata', type=str, help='pd.DataFrame or AnnData')
    parser.add_argument('--color', type=str, help='seurat_clusters')
    parser.add_argument('--feature', type=str, help='feature', default=None)
    parser.add_argument('--dpi', type=int, help='dpi', default=500)
    parser.add_argument('--groups', type=str, help='groups', default=None)
    parser.add_argument('--size', type=float, help='dot size', default=1)
    parser.add_argument('--size_auto', type=bool, help='just size auto', default=False)
    parser.add_argument('--alpha', type=float, help='alpha', default=1)
    parser.add_argument('--figsize', type=str, help='figsize', default='(10, 10)')
    parser.add_argument('--to_save', type=str, help='to_save', default=None)
    parser.add_argument('--darken', type=float, help='darken the color', default=None)
    parser.add_argument('--return_fig', type=bool, help='return_fig', default=False)
    parser.add_argument('--return_table', type=bool, help='return_table', default=False)
    parser.add_argument('--split', type=bool, help='colnames of groups', default=False)
    parser.add_argument('--ncol', type=int, help='ncol', default=2)
    parser.add_argument('--color_dict', type=str, help='color_dict', default=None)
    parser.add_argument('--hspace', type=float, help='hspace', default=None)
    parser.add_argument('--wspace', type=float, help='wspace', default=None)
    parser.add_argument('--para_dict', type=str, help='para_dict', default=None)
    input_args = parser.parse_args()

    st_data = SpatialTools(pic=input_args.pic, barcodes_pos=input_args.barcodes_pos)

    if input_args.groups:
        input_args.groups = st_data.resolve_para_to_list_tuple_dict(input_args.groups, list, str)

    if input_args.figsize:
        input_args.figsize = st_data.resolve_para_to_list_tuple_dict(input_args.figsize, tuple, float)

    if input_args.feature:
        input_args.feature = st_data.resolve_para_to_list_tuple_dict(input_args.feature, list, str)

    if input_args.color_dict:
        input_args.color_dict = st_data.resolve_para_to_list_tuple_dict(input_args.color_dict, dict)

    if input_args.para_dict:
        input_args.para_dict = st_data.resolve_para_to_list_tuple_dict(input_args.para_dict, dict)

    logging.info('input args: {}'.format(input_args))

    if str(input_args.adata).endswith('.xls'):
        logging.info('reading xls')
        adata = pd.read_csv(input_args.adata, sep='\t')
        if 'barcode' not in adata.columns:
            raise ValueError('xls file must contains barcode column')
        else:
            adata.index = adata['barcode']
            adata.index.name = None

    elif str(input_args.adata).endswith('.loom'):
        logging.info('reading loom file ...')
        adata = sc.read_loom(input_args.adata)

    else:
        raise ValueError('wrong adata args!')

    logging.info('plotting ...')
    st_data.s1000_spatial_plot(
        adata=adata,
        color=input_args.color,
        groups=input_args.groups,
        size=input_args.size,
        size_auto=input_args.size_auto,
        alpha=input_args.alpha,
        figsize=input_args.figsize,
        to_save=input_args.to_save,
        darken=input_args.darken,
        dpi=input_args.dpi,
        return_fig=input_args.return_fig,
        return_table=input_args.return_table,
        feature=input_args.feature,
        split=input_args.split,
        ncol=input_args.ncol,
        color_dict=input_args.color_dict,
        hspace=input_args.hspace,
        wspace=input_args.wspace,
        para_dict=input_args.para_dict)

    logging.info('done!')


if __name__ == '__main__':
    main()
