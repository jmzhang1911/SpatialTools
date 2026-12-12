"""Dash application factory and backwards-compatible launch API."""

from secrets import token_hex

from ..core import SpatialTools
from ..rendering.plotly import render_categorical, render_continuous, save_plot


def create_app(spatial_tools_obj=None, adata=None):
    import dash_bootstrap_components as dbc
    from jupyter_dash import JupyterDash

    from .callbacks import annotation_options, register_callbacks
    from .layout import create_layout
    from .state import install_session_store

    spatial = spatial_tools_obj if isinstance(spatial_tools_obj, SpatialTools) else None
    app = JupyterDash(__name__, external_stylesheets=[dbc.themes.BOOTSTRAP])
    if app.server.secret_key is None:
        app.server.secret_key = token_hex(32)
    colors, features = annotation_options(adata)
    app.layout = create_layout(colors, features, spatial is not None)
    install_session_store(app.server, spatial, adata)
    register_callbacks(app)
    return app


class SpatialApp:
    """Preserve the package's original public dashboard entry points."""

    TOKEN = None
    plotly_plot_save = staticmethod(save_plot)
    interact_pic_discrete = staticmethod(render_categorical)
    interact_pic_continuous = staticmethod(render_continuous)

    @classmethod
    def run_dash(cls, spatial_tools_obj=None, adata=None, port=None, debug=False, return_app=False):
        from jupyter_dash import JupyterDash

        app = create_app(spatial_tools_obj, adata)
        cls.TOKEN = JupyterDash._token
        if return_app:
            return app

        options = {"debug": debug, "mode": "external"}
        if port:
            options["port"] = port
        app.run_server(**options)

    @classmethod
    def terminate_server_for_port(cls):
        import requests

        url = f"http://127.0.0.1:30000/_shutdown_{cls.TOKEN}"
        try:
            requests.get(url, timeout=5)
        except requests.RequestException:
            pass

    @staticmethod
    def return_text_replace_figure(text, size):
        from .callbacks import message_figure

        return message_figure(text, size)

    @staticmethod
    def layout_figure(figure):
        from .callbacks import layout_figure

        return layout_figure(figure)
