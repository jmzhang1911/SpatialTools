"""Dash controls and page layout."""

import dash_bootstrap_components as dbc
from dash import dcc, html
from plotly.express.colors import named_colorscales


STYLES = {"pre": {"whiteSpace": "pre-wrap", "overflowX": "scroll"}}


def dropdown(label, component_id, options):
    return [html.Label(label), dcc.Dropdown(options=list(options), id=component_id)]


def upload(*, id, text, filetypes, max_files=1):
    return dcc.Upload(
        id=id,
        children=dbc.Button(text, color="secondary", outline=True, size="sm"),
        accept=",".join(f".{extension}" for extension in filetypes),
        multiple=max_files > 1,
    )


def create_layout(color_options, feature_options, has_spatial_data):
    color_scales = named_colorscales()
    color_scales += [f"{name}_r" for name in color_scales]
    controls = html.Div(

        [
            dcc.Store(id='annotations_revision'),
            dcc.Store(id='spatial_revision', data=True if has_spatial_data else None),
            dbc.Accordion([
                dbc.AccordionItem([
                    dbc.Card([
                        dbc.CardBody([
                            html.H5("Welcome to spatial tools vision", className="card-title"),
                            html.P("Analysis and visualization of data from the S1000 sequencing platform.\n"
                                   "If you have any suggestions please contact zhangjm@biomarker.com, \nthank you!",
                                   className="card-text", style={"width": "100%"}
                                   ),
                            dbc.CardLink("about us", href="http://www.biomarker.com.cn/about-us"),
                            dbc.CardLink("more tools", href="https://international.biocloud.net/zh/user/login"),
                            dbc.CardLink("developer", href="https://github.com/jmzhang1911"),
                        ], style={"width": "25rem"})
                    ])
                ], title="about"),
                dbc.AccordionItem([
                    dbc.Row([
                        dbc.Col([
                            upload(
                                id='upload_spatial_tools',
                                text='Spatial data (.npz)',
                                filetypes=['npz']
                            ),

                        ], md=5),
                        dbc.Col([
                            upload(
                                id='upload_adata',
                                text='data\n(.h5ad, .loom, .xls, .csv)',
                                max_files=20,
                                filetypes=['csv', 'h5ad', 'loom', 'xls'],

                            ),

                        ], md=7)
                    ], align='center'),
                    dbc.Row([
                        dbc.Col([
                            html.Div(id='spatial_upload_status'),
                        ]),
                        dbc.Col([
                            html.Div(id='annotations_upload_status')
                        ])
                    ]
                    )
                ], title="Upload object"),
                dbc.AccordionItem([
                    dbc.Row([
                        html.Div([
                            html.Label('Select data'),
                            dcc.Dropdown(
                                id='selected_adata')
                        ], style={'display': 'inline-block',
                                  'width': '95%'}),
                    ]),

                    html.Br(),

                    dbc.Row([

                        html.Div([
                            html.Label('set He'),
                            dcc.Dropdown(
                                ['low He', 'no He', 'hire He', 'only He'],
                                'low He',
                                id='image_mode')
                        ], style={'display': 'inline-block',
                                  'width': '30%',
                                  "margin-left": "2px"}),

                        html.Div([
                            html.Label('Point size'),
                            dbc.Input(
                                id='point_size',
                                type="number",
                                placeholder="point size",
                                min=0.000001,
                                value=1
                            )
                        ], style={'display': 'inline-block',
                                  'width': '30%'}),

                        html.Div([
                            dcc.Slider(
                                min=0,
                                max=1,
                                value=1,
                                id='alpha',
                                marks={0: {'label': 'min', 'style': {'color': '#77b0b1'}},
                                       0.5: {'label': 'point alpha'},
                                       1: {'label': 'max', 'style': {'color': '#f50'}}},
                                tooltip={"placement": "top", "always_visible": True})
                        ], style={'display': 'inline-block',
                                  'width': '30%', })

                    ], align='center')

                ], title='Basic setting'),
                dbc.AccordionItem([
                    html.Div(dropdown('Color by', 'color_by', color_options),
                             style={'display': 'inline-block',
                                    'width': '32%',
                                    "margin-left": "0px"}),
                    html.Div([
                        html.Label('Multi-Select groups'),
                        dcc.Dropdown(id='groups',
                                     multi=True)
                    ], style={'display': 'inline-block',
                              'width': '60%',
                              "margin-left": "18px"})
                ], title='Discrete variables'),
                dbc.AccordionItem([
                    html.Div(dropdown('Feature', 'feature', feature_options),
                             style={'display': 'inline-block',
                                    'width': '40%'}),
                    html.Div([html.Label("Feature color Scale"),
                              dcc.Dropdown(
                                  id='cmap',
                                  options=color_scales,
                                  value='viridis'
                              )],
                             style={'display': 'inline-block',
                                    'width': '40%',
                                    "margin-left": "18px"})
                ], title='Continuous variables'),
                dbc.AccordionItem([
                    html.Div(dropdown('density by', 'density_by', color_options),
                             style={'display': 'inline-block',
                                    'width': '50%'}),

                    dcc.Graph(id='gene_number_density',
                              style={'width': '40vh',
                                     'height': '25vh',
                                     "margin-left": "0px"})
                ], title='Density plotting'),
                dbc.AccordionItem([
                    dbc.Row([
                        dbc.Col([
                            dbc.Input(id="x1", type="number", placeholder="x1", debounce=True, style={'width': 85},
                                      min=1, max=9999),
                        ], md=2),
                        dbc.Col([
                            dbc.Input(id="x2", type="number", placeholder="x2", debounce=True, style={'width': 85},
                                      min=1, max=9999)
                        ], md=2, style={'margin-left': '15px'}),
                        dbc.Col([
                            dbc.Input(id="y1", type="number", placeholder="y1", debounce=True, style={'width': 85},
                                      min=1, max=9999)
                        ], md=2, style={'margin-left': '15px'}),
                        dbc.Col([
                            dbc.Input(id="y2", type="number", placeholder="y2", debounce=True, style={'width': 85},
                                      min=1, max=9999),
                        ], md=2, style={'margin-left': '15px'}),
                    ])
                ], title='Cropping coord'),
                dbc.AccordionItem([
                    dbc.Tabs([
                        dbc.Tab(dbc.Card(
                            dbc.CardBody(
                                [
                                    dbc.Button("Download selected", id="selected_barcodes", className="me-1"),
                                    dcc.Download(id="download-text-index"),
                                    html.Br(),
                                    html.Br(),
                                    html.Div(id='selected-data',
                                             style=STYLES['pre'],
                                             children='Please using lasso or box select ...')
                                ]
                            ),
                            className="mt-3",
                        ), label="get barcodes"),

                        dbc.Tab(dbc.Card(
                            dbc.CardBody(
                                [
                                    dbc.Row([
                                        dbc.Col([
                                            html.Div([
                                                html.Label('cluster labels'),
                                                dbc.Input(id='cluster-labels',
                                                          type="text",
                                                          placeholder="cluster lable",
                                                          value='cluster')
                                            ], style={'display': 'inline-block',
                                                      'width': '90%'})
                                        ], width="auto"),

                                        dbc.Col([
                                            html.Label('cluster-method'),
                                            dcc.Dropdown(['leiden', 'louvain'], 'leiden', id='cluster-method')
                                        ],
                                            style={'display': 'inline-block',
                                                   'width': '30%'}, width="auto"),
                                    ], className="g-0"),

                                    html.Br(),

                                    dbc.Row([
                                        html.Div([
                                            html.Label('n_neighbors'),
                                            dbc.Input(id='n_neighbors',
                                                      type="number",
                                                      placeholder="point size",
                                                      min=2,
                                                      max=100,
                                                      value=15)
                                        ], style={'display': 'inline-block',
                                                  'width': '30%'}),

                                        html.Div([
                                            html.Label('resolution'),
                                            dbc.Input(id='resolution',
                                                      type="number",
                                                      placeholder="resolution",
                                                      min=0.001,
                                                      max=5,
                                                      value=0.5)

                                        ], style={'display': 'inline-block',
                                                  'width': '30%'})
                                    ], style={'no_gutters': True}),

                                    html.Br(),

                                    dbc.Row([

                                        html.Div([
                                            html.Label('highly-variable genes'),
                                            dbc.Input(id='n_top_genes',
                                                      type="number",
                                                      placeholder="point size",
                                                      min=1,
                                                      value=2000)
                                        ], style={'display': 'inline-block',
                                                  'width': '50%'}),

                                        html.Div([
                                            html.Label('n_PCAs'),
                                            dbc.Input(id='n_PCAs',
                                                      type="number",
                                                      placeholder="n_PCAs",
                                                      min=15,
                                                      value=50)

                                        ], style={'display': 'inline-block',
                                                  'width': '25%'})

                                    ]),

                                    html.Br(),

                                    dbc.Button("re-clustering",
                                               id="Re-cluster",
                                               className="me-1",
                                               color='success',
                                               external_link=True,
                                               style={'width': 120}
                                               ),

                                    dcc.Download(id='down-load-re-clustered-h5ad'),

                                    html.Br(),

                                    dcc.Loading(
                                        children=[html.Div([html.Div(id="loading-clustering")])],
                                        type="circle",
                                    ),

                                    html.Br(),
                                    html.Br(),
                                    html.Br(),
                                    html.Br(),

                                ]
                            ),
                            className="mt-3",
                        ), label="re-clustering")
                    ]),

                    html.Br(),
                    dbc.Row([

                    ])
                ], title='Selected barcodes'),
                dbc.AccordionItem([
                    dbc.Tabs([
                        dbc.Tab(dbc.Card(
                            dbc.CardBody([
                                html.Div(id='matrix_upload_status'),
                                upload(
                                    id='make_h5ad_file',
                                    text='upload barcodes.tsv.gz, features.tsv.gz and matrix.mtx.gz',
                                    filetypes=['gz'],
                                    max_files=3
                                ),

                                html.Br(),

                                html.Div([
                                    html.Label('sample name'),
                                    dbc.Input(id='sample_name',
                                              required=True,
                                              value='sample',
                                              type="text",
                                              placeholder="sample name")
                                ], style={'display': 'inline-block',
                                          'width': '90%'}),

                                html.Br(),
                                html.Br(),

                                dbc.Button("making .h5ad",
                                           id="run_make_h5ad",
                                           className="me-1",
                                           color='success',
                                           external_link=True,
                                           style={'width': 120}
                                           ),
                                dcc.Download(id='download-h5ad'),
                                dcc.Loading(
                                    children=[html.Div([html.Div(id="making h5ad")])],
                                    type="circle",
                                ),

                                html.Br(),
                                html.Br(),
                                html.Br()

                            ]), className="mt-3"
                        ), label="make .h5ad"),

                        dbc.Tab(dbc.Card(
                            dbc.CardBody([
                                html.Div(id='high_image_upload_status'),
                                html.Div(id='low_image_upload_status'),
                                html.Div(id='coordinate_upload_status'),

                                dbc.Row([
                                    html.Div([
                                        upload(
                                            id='tiff_file',
                                            text='upload he_roi.tif',
                                            filetypes=['tiff', 'tif'],
                                            max_files=1,
                                        )
                                    ], style={'width': 150}),

                                    html.Div([
                                        upload(
                                            id='png_file',
                                            text='upload he_roi_small.png',
                                            filetypes=['png'],
                                            max_files=1
                                        )
                                    ], style={'width': 150}),

                                    html.Div([
                                        upload(
                                            id='pos_files',
                                            text='upload barcodes_pos.tsv.gz',
                                            filetypes=['gz', 'tsv'],
                                            max_files=10
                                        )
                                    ], style={'width': 150})
                                ]),

                                html.Br(),
                                html.Br(),

                                dbc.Button("Make spatial data",
                                           id="create_spatial_bundle",
                                           className="me-1",
                                           color='success',
                                           external_link=True,
                                           style={'width': 120}
                                           ),
                                dcc.Download(id='download_spatial_bundle'),
                                dcc.Loading(
                                    children=[html.Div([html.Div(id="spatial_bundle_status")])],
                                    type="circle",
                                ),

                                html.Br(),
                                html.Br(),
                                html.Br()

                            ], className="mt-3")
                        ), label='Make spatial data'),

                        dbc.Tab(dbc.Card(
                            dbc.CardBody([

                                dbc.Row([
                                    html.Label("choice .h5ad"),
                                    dcc.Dropdown(
                                        id='choice-h5ad',
                                    )
                                ]),
                                html.Br(),
                                dbc.Row([
                                    html.Label("choice .xls"),
                                    dcc.Dropdown(
                                        id='choice-others'
                                    )
                                ]),
                                html.Br(),
                                dbc.Button("merge",
                                           id="run_merge",
                                           className="me-1",
                                           color='success',
                                           external_link=True,
                                           style={'width': 120}
                                           ),
                                dcc.Download(id='download-merge'),
                                dcc.Loading(
                                    children=[html.Div([html.Div(id="making merge")])],
                                    type="circle",
                                ),

                                html.Br(),
                                html.Br(),
                                html.Br()

                            ], className="mt-3"),
                        ), label="merge data")
                    ]),

                ], title='Small tools')
            ], always_open=True),

        ],
    )

    return dbc.Container(
        [
            dbc.Navbar([
                html.A(
                    dbc.Row(
                        [
                            dbc.Col(dbc.NavbarBrand("SpatialTools v2"),
                                    style={"margin-left": "20px", 'fontsize': '10px'}),
                        ],
                        align="center",
                        className="g-0",
                    ),
                    href="https://plotly.com",
                    style={"textDecoration": "none"},
                )
            ], color="dark", dark=True, style={'height': '60px'}),

            html.Br(),
            dbc.Row(
                [
                    dbc.Col(controls,
                            md=3,
                            ),
                    dbc.Col([
                        dcc.Loading([

                            dcc.Graph(id="cluster-graph")], style={'width': 100})

                    ]

                        , md=6)
                ],
                align="center",
            ),
        ],
        fluid=True,
    )
