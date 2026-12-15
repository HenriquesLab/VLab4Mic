import matplotlib.pyplot as plt
import seaborn as sns
from ..utils.transform.datatype import truncate
from matplotlib.ticker import FormatStrFormatter


def sns_heatmap_pivots(
    df_pivots,
    titles=None,
    conditions_cmaps=None,
    annotations=False,
    cmaps_range="same",
    figsize=[12, 10],
    return_figure=False,
    metric_name=None,
    decimals="%.4f",
    na_as_zero = True,
    **kwargs,
):
    """
    Heatmaps of the mean and standard deviation of a metric per category.

    One row of two panels (mean, standard deviation) per category, from
    the output of sweep.pivot_dataframes_byCategory.

    Parameters
    ----------
    df_pivots : dict
        {category: [mean pivot table, standard deviation pivot table]}.
    titles : dict
        Must have the key "category" (name used in the panel titles).
    conditions_cmaps : list, optional
        Colour map per category. Default "mako" for all.
    annotations : bool, optional
        Write the values in the cells. Default False.
    cmaps_range : str, optional
        "same": mean panels on a 0 to 1 colour scale; "each": scale of each
        panel from its data. Default "same".
    figsize : list, optional
        Figure size. Default [12, 10].
    return_figure : bool, optional
        Close and return the figure. Default False (returns None).
    metric_name : str, optional
        Metric name for the titles. Default "Metric".
    decimals : str, optional
        Not used.
    na_as_zero : bool, optional
        Show missing values as 0 (the pivot tables are changed in place).
        Default True.
    **kwargs
        Passed to seaborn.heatmap (annot_kws sets the annotation style).

    Returns
    -------
    matplotlib.figure.Figure or None
    """
    conditions = list(df_pivots.keys())
    nconditions = len(conditions)
    if "annot_kws" not in kwargs.keys():
        annot_kws = {"size": 10, "rotation": 45}
    else:
        annot_kws = kwargs["annot_kws"]
    f, axes = plt.subplots(nconditions, 2, figsize=figsize, squeeze = False)
    plot_num = 0
    if cmaps_range == "same":
        hist_params = dict(vmin=0, vmax=1)
    elif cmaps_range == "each":
        hist_params = dict()
    if conditions_cmaps is None:
        conditions_cmaps = ["mako"] * nconditions
    if metric_name is not None:
        metric_n = metric_name
    else:
        metric_n = "Metric"
    for n, cond in enumerate(conditions):
        if na_as_zero:
            mask = df_pivots[cond][0].isna()
            df_pivots[cond][0][mask] = 0.0
            mask2 = df_pivots[cond][1].isna()
            df_pivots[cond][1][mask2] = 0.0
            #print("Na as 0")
            #print(df_pivots[cond][0])
        # mean
        sns.heatmap(
            df_pivots[cond][0],
            annot=annotations,
            annot_kws=annot_kws,
            ax=axes[n, 0],
            cmap=conditions_cmaps[n],
            # xticklabels=df_pivots[cond][0].columns.values.round(3),
            # yticklabels=df_pivots[cond][0].index.values.round(3),
            **hist_params,
            **kwargs
        )
        axes[n, 0].set_title(titles["category"] + ": " + cond + ". Mean " + metric_n)
        #axes[n, 0].yaxis.set_major_formatter(FormatStrFormatter(decimals))
        #axes[n, 0].xaxis.set_major_formatter(FormatStrFormatter(decimals))
        axes[n, 0].invert_yaxis()
        # std
        sns.heatmap(
            df_pivots[cond][1],
            annot=annotations,
            annot_kws=annot_kws,
            ax=axes[n, 1],
            cmap=conditions_cmaps[n],
            # xticklabels=df_pivots[cond][1].columns.values.round(3),
            # yticklabels=df_pivots[cond][1].index.values.round(3),
            **kwargs
        )
        axes[n, 1].set_title(
            titles["category"] + ": " + cond + ". Std Dev " + metric_n
        )
        axes[n, 1].invert_yaxis()
        #axes[n, 1].yaxis.set_major_formatter(FormatStrFormatter(decimals))
        #axes[n, 1].xaxis.set_major_formatter(FormatStrFormatter(decimals))

    f.tight_layout()

    if return_figure:
        plt.close()
        return f


def show_references(references):
    """
    Show reference images side by side.

    Parameters
    ----------
    references : dict
        {condition name: 2-D image}, at least two entries.
    """
    n_conditions = len(list(references.keys()))
    f, axes = plt.subplots(1, n_conditions, figsize=(12, 10))
    i = 0
    for cond, img in references.items():
        axes[i].imshow(img, cmap="grey")
        axes[i].set_title(f"Reference for: {cond}")
        i = i + 1


def show_example_test(
    queries, params, condition="STED_demo", replica_number=1, query_variant=0
):  #
    """
    Show one simulated image of a parameter combination (legacy).

    Parameters
    ----------
    queries : dict
        {combination name: {replica: {condition: [images]}}}, where the
        combination name is the parameter values, truncated to 6 decimals,
        joined by commas.
    params : sequence of float
        Parameter values of the combination.
    condition : str, optional
        Condition (modality) name. Default "STED_demo".
    replica_number : int, optional
        Replica to show. Default 1.
    query_variant : int, optional
        Index of the image within the condition. Default 0.
    """
    param_values = [truncate(p, 6) for p in params]
    print(param_values)
    combination_pars = [str(val) for val in param_values]
    print(combination_pars)
    combination_name = ",".join(combination_pars)
    print(combination_name)
    plt.imshow(
        queries[combination_name][replica_number][condition][query_variant], cmap="grey"
    )
    plt.title(combination_name)
