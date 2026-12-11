import argparse

from .spatial_tools import SpatialApp

app = SpatialApp.run_dash(debug=False, return_app=True)


def main():
    desc = """
    Version: Version beta
    Contact: zhangjm <zhangjm@biomarker.com.cn>
    Program Date: 2022.10.25
    Description: spatial tools
    """

    parser = argparse.ArgumentParser(description=desc, formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument('--port', type=int, help='port', default=5070)
    parser.add_argument('--host', type=str, help='host', default='127.0.0.1')
    input_args = parser.parse_args()

    app.run_server(debug=False, mode='external', port=input_args.port, host=input_args.host)


if __name__ == '__main__':
    main()
