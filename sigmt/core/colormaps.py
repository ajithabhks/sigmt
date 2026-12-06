from matplotlib.colors import LinearSegmentedColormap


def get_coherency_colormap() -> LinearSegmentedColormap:
    """
    Create and return a custom colormap for coherency plots.

    :return: Custom colormap
    :rtype: LinearSegmentedColormap

    """
    color_dictionary = {'red': [(0.0, 0.0, 0.0),
                                (0.1, 0.5, 0.5),
                                (0.2, 0.0, 0.0),
                                (0.4, 0.2, 0.2),
                                (0.6, 0.0, 0.0),
                                (0.8, 1.0, 1.0),
                                (1.0, 1.0, 1.0)],
                        'green': [(0.0, 0.0, 0.0),
                                  (0.1, 0.0, 0.0),
                                  (0.2, 0.0, 0.0),
                                  (0.4, 1.0, 1.0),
                                  (0.6, 1.0, 1.0),
                                  (0.8, 1.0, 1.0),
                                  (1.0, 0.0, 0.0)],
                        'blue': [(0.0, 0.0, 0.0),
                                 (0.1, 0.5, 0.5),
                                 (0.2, 1.0, 1.0),
                                 (0.4, 1.0, 1.0),
                                 (0.6, 0.0, 0.0),
                                 (0.8, 0.0, 0.0),
                                 (1.0, 0.0, 0.0)]}
    return LinearSegmentedColormap(
        name='my_colormap',
        segmentdata=color_dictionary,
        N=256,
    )
