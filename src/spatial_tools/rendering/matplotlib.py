"""Matplotlib rendering for spatial data."""

import math

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def update_plot_options(origin: dict, changed: dict):
    for k, v in changed.items():
        if k not in origin.keys():
            raise ValueError('wrong para_dict key value : {}'.format(k))

        origin[k] = v

    return origin


def add_discrete_legend(ax, para_dict: dict, color_dict):
    plot_para_dict = {'title': '', 'xlabel': 'S1000 spatial 1', 'ylabel': 'S1000 spatial 2',
                      'legend_scale': 1.2, 'legend_ncol': math.ceil(len(color_dict) / 17),
                      'legend_marker_size': None,
                      'show_ticks_and_labels': True}

    if para_dict:
        plot_para_dict = update_plot_options(plot_para_dict, para_dict)

    box = ax.get_position()
    ax.set_position([box.x0, box.y0, box.width * 0.99, box.height * 0.99])

    lgnd = plt.legend(
        loc='center left',
        markerscale=float(plot_para_dict['legend_scale']),
        bbox_to_anchor=(1, 0.5), ncol=int(plot_para_dict['legend_ncol']),
        fontsize=16, frameon=False, handletextpad=0.3)

    if plot_para_dict['legend_marker_size']:
        handles = getattr(lgnd, "legend_handles", None)
        if handles is None:
            handles = lgnd.legendHandles
        for handle in handles:
            handle.set_sizes([math.floor(float(plot_para_dict["legend_marker_size"]))])

    plt.title(plot_para_dict['title'])
    plt.xlabel(plot_para_dict['xlabel'])
    plt.ylabel(plot_para_dict['ylabel'])

    if not plot_para_dict['show_ticks_and_labels'] or plot_para_dict['show_ticks_and_labels'] == 'False':
        plt.xticks([])
        plt.yticks([])
        ax.xaxis.set_ticklabels([])
        ax.yaxis.set_ticklabels([])


def render_categorical(
    grouped, categories, plot_pic, color_dict, size, alpha, figsize, *,
    split, ncol, para_dict, draw_pic, wspace, hspace,
):
    fig, ax = plt.subplots(constrained_layout=True, figsize=figsize)

    start = 0
    for key, group in grouped:

        if key in categories:
            if split:
                grid_dim = (math.ceil(len(categories) / ncol), ncol)
                ax = plt.subplot2grid(grid_dim, divmod(start, ncol))
                plt.tight_layout()
                start += 1

            ax.scatter(group['__x'], group['__y'], label=key, color=color_dict[key], s=size, alpha=alpha)

            add_discrete_legend(ax=ax,
                                        para_dict=para_dict,
                                        color_dict=color_dict)

            if wspace:
                plt.subplots_adjust(hspace=int(wspace))
            if hspace:
                plt.subplots_adjust(hspace=int(hspace))

            if draw_pic:
                plt.imshow(plot_pic)

    if not draw_pic:
        plt.gca().invert_yaxis()
    return fig


def render_continuous(
    plot_data, features, plot_pic, size, alpha, cmap, figsize, plot_para_dict, *,
    ncol, alpha_map_to_value, value_limits, draw_pic, wspace, hspace,
):
    fig, ax = plt.subplots(constrained_layout=True, figsize=figsize)

    start = 0

    for feature in features:
        if len(features) > 1:
            grid_dim = (math.ceil(len(features) / ncol), ncol)
            ax = plt.subplot2grid(grid_dim, divmod(start, ncol))
            plt.tight_layout()
            start += 1

        if alpha_map_to_value:
            from sklearn.preprocessing import MinMaxScaler
            scalar_alpha = MinMaxScaler(feature_range=(0, 1))
            alpha = [i[0] for i in scalar_alpha.fit_transform(pd.DataFrame(np.array(plot_data[feature])))]

        if value_limits:
            from sklearn.preprocessing import MinMaxScaler
            scalar_value = MinMaxScaler(feature_range=value_limits)
            value = [i[0] for i in scalar_value.fit_transform(pd.DataFrame(np.array(plot_data[feature])))]
        else:
            value = plot_data[feature]

        plt.scatter(x=plot_data['__x'],
                    y=plot_data['__y'],
                    alpha=alpha,
                    s=size, cmap=cmap,
                    c=value)

        plt.title(feature)
        plt.xlabel(plot_para_dict['xlabel'])
        plt.ylabel(plot_para_dict['ylabel'])
        plt.colorbar(shrink=float(plot_para_dict['shrink']), pad=float(plot_para_dict['pad']))

        if draw_pic:
            plt.imshow(plot_pic)
        else:
            plt.gca().invert_yaxis()

        if not plot_para_dict['show_ticks_and_labels'] or plot_para_dict['show_ticks_and_labels'] == 'False':
            plt.xticks([])
            plt.yticks([])
            ax.xaxis.set_ticklabels([])
            ax.yaxis.set_ticklabels([])

        if wspace:
            plt.subplots_adjust(hspace=float(wspace))
        if hspace:
            plt.subplots_adjust(hspace=float(hspace))
    return fig
