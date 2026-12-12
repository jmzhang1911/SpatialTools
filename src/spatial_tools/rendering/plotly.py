"""Plotly rendering for spatial data."""

from pathlib import Path

from matplotlib.colors import to_hex, to_rgba


def _plotly_color(color):
    try:
        red, green, blue, alpha = to_rgba(color)
    except ValueError:
        if isinstance(color, str):
            return color
        raise
    if alpha == 1:
        return to_hex((red, green, blue))
    return f"rgba({red * 255},{green * 255},{blue * 255},{alpha})"


def save_plot(to_save, fig):
    import plotly

    if not Path(to_save).parent.exists():
        Path(to_save).parent.mkdir(exist_ok=True, parents=True)

    plotly.offline.plot(fig, filename=to_save + '.html')


def render_image(picture):
    import plotly.express as px

    if picture.ndim == 3:
        picture = picture[:, :, :3]
    return px.imshow(picture, binary_string=True, binary_compression_level=5)


def render_categorical(
    plot_data_grouped, pic, color, alpha, size, color_dict, to_save,
    figsize=(8, 8), draw_pic=True, pic_only=False,
):
    import plotly.graph_objects as go

    if pic_only:
        return render_image(pic)

    if draw_pic:
        fig = render_image(pic)
    else:
        fig = go.Figure()

    if len(color_dict) > 100:
        raise ValueError('Plotly supports up to 100 color groups here')
    palette = {category: _plotly_color(value) for category, value in color_dict.items()}

    for key, group in plot_data_grouped:
        fig.add_trace(
            go.Scattergl(x=group['__x'],
                         y=group['__y'],
                         mode='markers',
                         opacity=alpha,
                             marker=dict(color=group[plot_data_grouped.keys].map(palette),
                                     size=size),
                         text=group['barcode'],
                         name=key
                         ))

    fig.update_layout(
        legend=dict(yanchor="top",
                    itemsizing='constant',
                    font=dict(
                        size=14,
                        color="black"
                    ),
                    y=0.8),
        title={
            'text': 'color by : {}'.format(color),
            'x': 0.45,
            'xanchor': 'center',
            'yanchor': 'top'},
        activeshape_opacity=0.9,
        width=float(figsize[0]) * 125,
        height=float(figsize[1]) * 125,
        margin=dict(l=5, r=5, t=5, b=5),
    )

    if not draw_pic:
        fig['layout']['yaxis']['autorange'] = "reversed"

    if to_save:
        save_plot(to_save=to_save, fig=fig)

    return fig


def render_continuous(
    plot_data, pic, alpha, feature, size, to_save, cmap,
    figsize=(8, 8), draw_pic=True, pic_only=False,
):
    import plotly.graph_objects as go

    if pic_only:
        return render_image(pic)

    if draw_pic:
        fig = render_image(pic)
    else:
        fig = go.Figure()

    info_list = list(zip(plot_data['barcode'], plot_data[feature]))

    fig.add_trace(
        go.Scattergl(x=plot_data['__x'],
                     y=plot_data['__y'],
                     mode='markers',
                     opacity=alpha,
                     marker=dict(size=size,
                                 color=plot_data[feature],
                                 colorscale=cmap,
                                 showscale=True),
                     text=['barcode:{} \n value:{}'.format(str(i[0]), str(i[1])) for i in info_list]  # ,
                     )
    )

    fig.update_layout(
        title={
            'text': 'feature: {}'.format(feature),
            # 'y': 0.9,
            'x': 0.5,
            'xanchor': 'center',
            'yanchor': 'top'},

        autosize=True,
        width=float(figsize[0]) * 125,
        height=float(figsize[1]) * 125,
        margin=dict(l=5, r=5, t=5, b=5)
    )

    if not draw_pic:
        fig['layout']['yaxis']['autorange'] = "reversed"

    if to_save:
        save_plot(to_save=to_save, fig=fig)

    return fig
