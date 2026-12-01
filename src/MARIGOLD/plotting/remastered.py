from ..config import *
from ..math.operations import *

_DEFAULT_COLORS = [
    "#E84393",
    "#6BBBE8",
    "#7ED957",
    "#8E44AD",
    "#F39C12",
]
_DEFAULT_MARKERS = ["o", "s", "^", "D", "v"]
_DEFAULT_LINESTYLES = ["--", "-"]

_AREA_AVG_LABELS = {
    "alpha": r"\alpha",
    "ai":    r"a_i",
    "Dsm1":  r"D_{sm,1}",
    "ug1":   r"v_g",
    "vf":    r"v_f",
    "vr":    r"v_r",
    "vgj":   r"v_{gj}",
}

def _safe_get(midas_dict, key, default=np.nan):
    try:
        return midas_dict[key]
    except Exception:
        return default

def _format_area_avg(
    cond,
    param,
    *,
    method="legacy",
    weighted=False,
    label=None,
    fmt=".4g",
):
    if label is None:
        label = _AREA_AVG_LABELS.get(
            param,
            param.replace("_", r"\_"),
        )

    label = label.strip("$")

    if weighted:
        value = void_area_avg(cond, param, method=method)
        symbol = rf"\langle\langle {label}\rangle\rangle"
    else:
        value = area_avg(cond, param, method=method)
        symbol = rf"\langle {label}\rangle"

    return rf"${symbol} = {value:{fmt}}$"

def _annotate_area_avg(
    ax,
    text,
    *,
    loc="best",
    fs=10,
    contour=False,
):
    if contour:

        return ax.text(
            0.02,
            0.02,
            text,
            transform=ax.transAxes,
            ha="left",
            va="bottom",
            fontsize=fs,
            color="black",
            zorder=20,
            bbox=dict(
                facecolor="white",
                edgecolor="none",
                pad=2,
            ),
        )

    else:

        # AnchoredText does not support automatic "best" placement.
        # Use the legend placement algorithm for this case.
        if loc == "best":

            from matplotlib.lines import Line2D
            from matplotlib.legend import Legend

            annotation = Legend(
                ax,
                [Line2D([], [], linestyle="None")],
                [text],
                loc="best",
                fontsize=fs,
                handlelength=0,
                handletextpad=0,
                frameon=True,
                facecolor="white",
                edgecolor="none",
                framealpha=1,
            )

        else:

            annotation = AnchoredText(
                text,
                loc=loc,
                prop=dict(size=fs),
                frameon=True,
                borderpad=0.5,
            )

            annotation.patch.set_facecolor("white")
            annotation.patch.set_edgecolor("none")

        ax.add_artist(annotation)

        return annotation

def plot_params(
    cond,
    x_param: str,
    y_param: str,
    phis_to_plot=(90, 67.5, 45, 22.5, 0, 270, 247.5, 225, 202.5, 180),
    *,
    ax=None,
    show_markers: bool = True,
    show_lines: bool = True,
    x_label: str | None = None,
    y_label: str | None = None,
    set_xlim=None,
    set_ylim=None,
    percent_error: float = 0.0,
    legend_phi: bool = True,
    title: bool = True,
    fig_size=(4, 4),
    fs: int = 10,
    show: bool = True,
    close: bool = True,
    db_label: str | None = None,    # currently unused
    style=None,
    show_area_avg: bool = True,
    area_avg_method: str = "trapezoid",
    area_avg_weighted: bool = False,
    area_avg_label: str | None = None,
    area_avg_fmt: str = ".4g",
    area_avg_loc: str = "best",
    area_avg_fs: int | None = None,
):
    created_fig = ax is None

    if ax is None:
        fig, ax = plt.subplots(figsize=fig_size, dpi=300, layout="compressed")
    else:
        fig = ax.figure

    plt.rcParams.update({"font.size": fs})
    plt.rcParams["font.family"] = "Times New Roman"
    plt.rcParams["mathtext.fontset"] = "cm"

    ax.tick_params(direction="in", which="both")
    ax.yaxis.set_ticks_position("left")
    ax.xaxis.set_ticks_position("bottom")

    color_cyc = cycle(_DEFAULT_COLORS)
    marker_cyc = cycle(_DEFAULT_MARKERS)
    ls_cyc = cycle(_DEFAULT_LINESTYLES)

    # Map base_phi -> (color, marker, linestyle) so complements reuse identical styling
    style_by_base_phi: dict[float, tuple[str, str, str]] = {}

    def _base_phi(phi_val: float) -> float:
        return phi_val if phi_val <= 180 else phi_val - 180

    def _resolve_style_for_phi(phi_val: float):
        base = _base_phi(phi_val)

        if base not in style_by_base_phi:
            color = next(color_cyc)
            marker = next(marker_cyc)
            ls = next(ls_cyc)

            if style:
                color = style.get("color", color)
                marker = style.get("marker", marker)
                ls = style.get("linestyle", ls)

            if not show_lines:
                ls = "None"
            if not show_markers:
                marker = "None"

            style_by_base_phi[base] = (color, marker, ls)

        return base, style_by_base_phi[base]

    plotted_any = False

    for phi in phis_to_plot:
        if phi not in cond.data:
            continue
        
        base, (color, marker, ls) = _resolve_style_for_phi(phi)

        r_dict = cond.data[phi]
        rs_sorted = sorted(r_dict.keys())

        xs, ys = [], []

        for r in rs_sorted:
            if abs(r - 1.0) < 1e-6:   # r* = 1.0 dummy
                continue

            midas_out = r_dict[r]
            x = _safe_get(midas_out, x_param, np.nan)
            y = _safe_get(midas_out, y_param, np.nan)

            if x_param == 'roverR' and phi != base:
                x = -x
            
            if y_param == 'roverR' and phi != base:
                y = -y

            # Omit y == 0 points and break line
            if y == 0.0:
                xs.append(np.nan)
                ys.append(np.nan)
            else:
                xs.append(x)
                ys.append(y)

        xs = np.asarray(xs, dtype=float)
        ys = np.asarray(ys, dtype=float)

        # Label only the base angle; omit complements from legend
        phi_label = f"{base}°" if (legend_phi and phi == base) else None

        if percent_error and percent_error > 0:
            yerr = np.abs(ys) * percent_error
            ax.errorbar(
                xs,
                ys,
                yerr=yerr,
                capsize=3,
                ecolor="black",
                color=color,
                marker=marker,
                linestyle=ls,
                markeredgecolor="black",
                markeredgewidth=0.8,
                label=phi_label,
            )
        else:
            ax.plot(
                xs,
                ys,
                color=color,
                marker=marker,
                linestyle=ls,
                markeredgecolor="black",
                markeredgewidth=0.8,
                label=phi_label,
            )

        plotted_any = True

    if x_label is None:
        x_label = x_param
    if y_label is None:
        y_label = y_param

    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label)

    if set_xlim is not None:
        ax.set_xlim(*set_xlim)
    if set_ylim is not None:
        ax.set_ylim(*set_ylim)

    if title:
        ax.set_title(
            rf"$\theta = {cond.theta}^\circ,\; j_f = {cond.jf}\,[m/s],\; j_g = {cond.jgref}\,[m/s]$"
            + f", {cond.port}"
        )

    if legend_phi and plotted_any:
        ax.legend(loc="best", edgecolor="white")

    # Area-averaged value
    if show_area_avg and plotted_any:

        avg_text = _format_area_avg(
            cond,
            y_param,
            method=area_avg_method,
            weighted=area_avg_weighted,
            label=area_avg_label,
            fmt=area_avg_fmt,
        )

        _annotate_area_avg(
            ax,
            avg_text,
            loc=area_avg_loc,
            fs=area_avg_fs if area_avg_fs is not None else fs,
        )

    if created_fig:
        if show:
            plt.show()
        elif close:
            plt.close(fig)

    return fig, ax, plotted_any

def plot_stack(
    conds,
    x_param: str,
    y_param: str,
    labels=None,
    phis_to_plot=(90, 270),
    *,
    styles=None,
    ax=None,
    show_markers: bool | Sequence[bool] = True,
    show_lines: bool | Sequence[bool] = True,
    x_label: str | None = None,
    y_label: str | None = None,
    set_xlim=None,
    set_ylim=None,
    ylim_pad=0.2,
    percent_error: float = 0.0,
    legend_phi: bool = False,
    legend_stack: bool = True,
    title: bool = True,
    fig_size=(4, 4),
    fs: int = 10,
    show: bool = True,
    close: bool = True,
    show_area_avg: bool = True,
    area_avg_method: str = "trapezoid",
    area_avg_weighted: bool = False,
    area_avg_label: str | None = None,
    area_avg_fmt: str = ".4g",
    area_avg_loc: str = "best",
    area_avg_fs: int | None = None,
):
    if labels is None:
        labels = [str(cond) for cond in conds]

    if len(labels) != len(conds):
        raise ValueError(
            f"labels must have the same length as conds; got {len(labels)} and {len(conds)}"
        )

    created_fig = ax is None
    if ax is None:
        fig, ax = plt.subplots(figsize=fig_size, dpi=300, layout="compressed")
    else:
        fig = ax.figure

    plt.rcParams.update({"font.size": fs})
    plt.rcParams["font.family"] = "Times New Roman"
    plt.rcParams["mathtext.fontset"] = "cm"

    ax.tick_params(direction="in", which="both")
    ax.yaxis.set_ticks_position("left")
    ax.xaxis.set_ticks_position("bottom")

    def _normalize_bool_per_cond(value, n, name):
        if isinstance(value, bool):
            return [value] * n

        if isinstance(value, Sequence) and not isinstance(value, (str, bytes)):
            if len(value) != n:
                raise ValueError(
                    f"{name} must be a bool or a sequence of length {n}; got length {len(value)}"
                )
            if not all(isinstance(v, bool) for v in value):
                raise TypeError(f"all entries in {name} must be bool")
            return list(value)

        raise TypeError(f"{name} must be a bool or a sequence of bool")

    show_markers = _normalize_bool_per_cond(show_markers, len(conds), "show_markers")
    show_lines   = _normalize_bool_per_cond(show_lines,   len(conds), "show_lines")

    # Build default per-condition styles if none are provided
    if styles is None:
        color_cyc = cycle(_DEFAULT_COLORS)
        marker_cyc = cycle(_DEFAULT_MARKERS)
        ls_cyc = cycle(_DEFAULT_LINESTYLES)

        styles = []
        for sm, sl in zip(show_markers, show_lines):
            st = {
                "color": next(color_cyc),
                "marker": next(marker_cyc),
                "linestyle": next(ls_cyc),
            }

            if not sl:
                st["linestyle"] = "None"
            if not sm:
                st["marker"] = "None"

            styles.append(st)
    else:
        if len(styles) != len(conds):
            raise ValueError(
                f"styles must have the same length as conds; got {len(styles)} and {len(conds)}"
            )

        styles = [dict(s) if s is not None else {} for s in styles]
        for st, sm, sl in zip(styles, show_markers, show_lines):
            if not sl:
                st["linestyle"] = "None"
            if not sm:
                st["marker"] = "None"

    plotted_any = False

    # Plot each condition by delegating to plot_params()
    for cond, label, style, sm, sl in zip(conds, labels, styles, show_markers, show_lines):
        _, _, cond_plotted = plot_params(
            cond,
            x_param=x_param,
            y_param=y_param,
            phis_to_plot=phis_to_plot,
            ax=ax,
            show_markers=sm,
            show_lines=sl,
            x_label=x_label,
            y_label=y_label,
            set_xlim=None,
            set_ylim=None,
            percent_error=percent_error,
            legend_phi=legend_phi,
            title=False,
            fig_size=fig_size,
            fs=fs,
            show=False,
            close=False,
            style=style,
        )

        # Add proxy handle for condition-level legend
        if cond_plotted and legend_stack:
            ax.plot([], [], label=label, **style)

        plotted_any = plotted_any or cond_plotted

    # Labels
    if x_label is None:
        x_label = x_param
    if y_label is None:
        y_label = y_param

    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label)

    if set_xlim is not None:
        ax.set_xlim(*set_xlim)

    if set_ylim is not None:
        ymin, ymax = set_ylim

        if ymax is None:
            auto_min, auto_max = ax.get_ylim()
            ymax = auto_max + ylim_pad * (auto_max - auto_min)

        ax.set_ylim(ymin, ymax)

    # Title
    if title and len(conds) > 0:
        ref = conds[0]
        ax.set_title(
            rf"$x = {x_param},\; y = {y_param}$"
            + "\n"
            + rf"$\theta = {ref.theta}^\circ,\; j_f = {ref.jf}\,[m/s],\; j_{{gref}} = {ref.jgref}\,[m/s]$"
        )

    # Legends
    if legend_phi and legend_stack and plotted_any:
        handles_all, labels_all = ax.get_legend_handles_labels()

        stack_label_set = set(labels)
        phi_handles, phi_labels = [], []
        stack_handles, stack_labels = [], []

        for h, lab in zip(handles_all, labels_all):
            if lab in stack_label_set:
                stack_handles.append(h)
                stack_labels.append(lab)
            else:
                phi_handles.append(h)
                phi_labels.append(lab)

        if phi_handles:
            leg1 = ax.legend(
                phi_handles,
                phi_labels,
                loc="best",
                edgecolor="white",
                title="Phi",
            )
            ax.add_artist(leg1)

        if stack_handles:
            ax.legend(
                stack_handles,
                stack_labels,
                loc="upper right",
                edgecolor="white",
                title="Condition",
            )

    elif legend_phi and plotted_any:
        ax.legend(loc="best", edgecolor="white")

    elif legend_stack and plotted_any:
        ax.legend(loc="best", edgecolor="white")

    # Area-averaged values
    if show_area_avg and plotted_any:

        avg_lines = []

        for cond, label in zip(conds, labels):

            avg_text = _format_area_avg(
                cond,
                y_param,
                method=area_avg_method,
                weighted=area_avg_weighted,
                label=area_avg_label,
                fmt=area_avg_fmt,
            )

            avg_lines.append(f"{label}: {avg_text}")

        _annotate_area_avg(
            ax,
            "\n".join(avg_lines),
            loc=area_avg_loc,
            fs=area_avg_fs if area_avg_fs is not None else fs,
        )

    if created_fig:
        if show:
            plt.show()
        elif close:
            plt.close(fig)

    return fig, ax, plotted_any

def plot_vary(
    database,
    variable: str,
    x_param: str,
    y_param: str,
    phis_to_plot=(90, 270),
    *,
    styles=None,
    ax=None,
    show_markers: bool = True,
    show_lines: bool = True,
    x_label: str | None = None,
    y_label: str | None = None,
    set_xlim=None,
    set_ylim=None,
    ylim_pad=0.2,
    percent_error: float = 0.0,
    legend_phi: bool = False,
    legend_stack: bool = True,
    title: bool = True,
    fig_size=(4, 4),
    fs: int = 10,
    show: bool = True,
    close: bool = True,
    sort_vary_values: bool = True,
    tol = 0.05
):
    """
    Group conditions by all tracked attributes except `variable`, and for each group
    call plot_stack() so that only `variable` changes within a figure.

    Returns
    -------
    results : list[tuple]
        List of (fig, ax, plotted_any, conds_group) for each generated figure.
    """

    vary_attrs = ["theta", "jf", "jgref", "port", "database"]

    def _format_attr(cond, attr):
        if attr == "theta":
            return rf"$\theta = {cond.theta}^\circ$"
        if attr == "jf":
            return rf"$j_f = {cond.jf:.2f}\,[m/s]$"
        if attr == "jgref":
            return rf"$j_{{gref}} = {cond.jgref:.2f}\,[m/s]$"
        if attr == "port":
            return f"{cond.port}"
        if attr == "database":
            return f"Author: {cond.database}"
        return f"{attr}={getattr(cond, attr)}"

    if variable not in vary_attrs:
        raise ValueError(
            f"variable must be one of {vary_attrs}; got {variable!r}"
        )

    if ax is not None:
        raise ValueError("plot_vary() creates multiple figures, so ax must be None.")

    fixed_attrs = [attr for attr in vary_attrs if attr != variable]

    def _tol_value(val, tol):
        try:
            return round(float(val) / tol) * tol
        except Exception:
            return val

    def _key(cond):
        return tuple(
            _tol_value(getattr(cond, attr), tol)
            if attr in {"theta", "jf", "jgref"}
            else getattr(cond, attr)
            for attr in fixed_attrs
        )

    def _vary_value(cond):
        return getattr(cond, variable)

    def _sort_key(cond):
        val = _vary_value(cond)
        try:
            return (0, float(val))
        except Exception:
            return (1, str(val))

    groups = {}
    for cond in database:
        key = _key(cond)
        if key not in groups:
            groups[key] = []
        groups[key].append(cond)

    results = []

    for _, conds_group in groups.items():
        if sort_vary_values:
            conds_group = sorted(conds_group, key=_sort_key)

        labels = [_format_attr(cond, variable) for cond in conds_group]

        fig, ax_out, plotted_any = plot_stack(
            conds=conds_group,
            x_param=x_param,
            y_param=y_param,
            labels=labels,
            phis_to_plot=phis_to_plot,
            styles=styles,
            ax=None,
            show_markers=show_markers,
            show_lines=show_lines,
            x_label=x_label,
            y_label=y_label,
            set_xlim=set_xlim,
            set_ylim=set_ylim,
            ylim_pad=ylim_pad,
            percent_error=percent_error,
            legend_phi=legend_phi,
            legend_stack=legend_stack,
            title=False,
            fig_size=fig_size,
            fs=fs,
            show=False,
            close=False,
        )

        if title and len(conds_group) > 0:
            cond0 = conds_group[0]
            parts = [_format_attr(cond0, attr) for attr in fixed_attrs]
            ax_out.set_title(", ".join(parts))

        if show:
            plt.show()
        elif close:
            plt.close(fig)

        results.append((fig, ax_out, plotted_any, conds_group))

    return results

def plot_multi(
    conds,
    x_param: str,
    y_params,
    *,
    cond_labels=None,
    y_labels=None,
    phis_to_plot=(90, 270),
    styles=None,
    ax=None,
    show_markers=True,
    show_lines=True,
    x_label: str | None = None,
    y_label: str | None = None,
    set_xlim=None,
    set_ylim=None,
    ylim_pad=0.2,
    percent_error: float = 0.0,
    legend_phi: bool = False,
    legend_multi: bool = True,
    title: bool = True,
    fig_size=(4, 4),
    fs: int = 10,
    show: bool = True,
    close: bool = True,
):
    """
    Plot multiple y-parameters against one shared x-parameter.

    Delegates to plot_stack(), which delegates to plot_params().
    """

    if not isinstance(conds, Sequence) or isinstance(conds, (str, bytes)):
        conds = [conds]

    if isinstance(y_params, str):
        y_params = [y_params]

    if len(conds) == 0:
        raise ValueError("conds must contain at least one condition")

    if len(y_params) == 0:
        raise ValueError("y_params must contain at least one parameter")

    if cond_labels is None:
        cond_labels = [str(cond) for cond in conds]

    if len(cond_labels) != len(conds):
        raise ValueError(
            f"cond_labels must have length {len(conds)}; got {len(cond_labels)}"
        )

    if y_labels is None:
        y_labels = list(y_params)

    if len(y_labels) != len(y_params):
        raise ValueError(
            f"y_labels must have length {len(y_params)}; got {len(y_labels)}"
        )

    created_fig = ax is None
    if ax is None:
        fig, ax = plt.subplots(figsize=fig_size, dpi=300, layout="compressed")
    else:
        fig = ax.figure

    plt.rcParams.update({"font.size": fs})
    plt.rcParams["font.family"] = "Times New Roman"
    plt.rcParams["mathtext.fontset"] = "cm"

    if styles is None:
        color_cyc = cycle(_DEFAULT_COLORS)
        marker_cyc = cycle(_DEFAULT_MARKERS)
        ls_cyc = cycle(_DEFAULT_LINESTYLES)

        styles = [
            {
                "color": next(color_cyc),
                "marker": next(marker_cyc),
                "linestyle": next(ls_cyc),
            }
            for _ in y_params
        ]
    else:
        if len(styles) != len(y_params):
            raise ValueError(
                f"styles must have length {len(y_params)}; got {len(styles)}"
            )
        styles = [dict(s) if s is not None else {} for s in styles]

    plotted_any = False

    for y_param, y_lab, style in zip(y_params, y_labels, styles):
        if len(conds) == 1:
            labels = [y_lab]
        else:
            labels = [f"{y_lab}: {cond_lab}" for cond_lab in cond_labels]

        pair_styles = [style.copy() for _ in conds]

        _, _, this_plotted = plot_stack(
            conds=conds,
            x_param=x_param,
            y_param=y_param,
            labels=labels,
            phis_to_plot=phis_to_plot,
            styles=pair_styles,
            ax=ax,
            show_markers=show_markers,
            show_lines=show_lines,
            x_label=x_label if x_label is not None else x_param,
            y_label=y_label if y_label is not None else "",
            set_xlim=set_xlim,
            set_ylim=set_ylim,
            ylim_pad=ylim_pad,
            percent_error=percent_error,
            legend_phi=legend_phi,
            legend_stack=legend_multi,
            title=False,
            fig_size=fig_size,
            fs=fs,
            show=False,
            close=False,
        )

        plotted_any = plotted_any or this_plotted

    ax.set_xlabel(x_label if x_label is not None else x_param)

    if y_label is not None:
        ax.set_ylabel(y_label)
    else:
        ax.set_ylabel("")

    if title:
        if len(conds) == 1:
            cond = conds[0]
            ax.set_title(
                rf"$\theta = {cond.theta}^\circ,\; j_f = {cond.jf}\,[m/s],\; "
                rf"j_g = {cond.jgref}\,[m/s]$"
                + f", {cond.port}"
            )
        else:
            ax.set_title(rf"$x = {x_param}$, multiple $y$ parameters")

    if legend_multi and plotted_any:
        ax.legend(loc="best", edgecolor="white")

    if created_fig:
        if show:
            plt.show()
        elif close:
            plt.close(fig)

    return fig, ax, plotted_any


def plot_twin(
    cond,
    x_param: str,
    y_params,
    *,
    y_labels=None,
    phis_to_plot=(90, 270),
    styles=None,
    ax=None,
    show_markers=True,
    show_lines=True,
    x_label: str | None = None,
    set_xlim=None,
    set_ylim=None,
    ylim_pad=0.2,
    percent_error: float = 0.0,
    legend_phi: bool = False,
    legend_twin: bool = True,
    title: bool = True,
    fig_size=(4, 4),
    fs: int = 10,
    show: bool = True,
    close: bool = True,
):
    """
    Plot two y-parameters against one shared x-parameter,
    using separate left and right y-axes.

    Delegates to plot_params().

    Returns
    -------
    fig : matplotlib.figure.Figure
    axes : tuple
        (ax_left, ax_right)
    plotted_any : bool
    """

    if len(y_params) != 2:
        raise ValueError("y_params must contain exactly two parameters")

    if y_labels is None:
        y_labels = list(y_params)

    if len(y_labels) != 2:
        raise ValueError("y_labels must contain exactly two labels")

    created_fig = ax is None

    if ax is None:
        fig, ax = plt.subplots(
            figsize=fig_size,
            dpi=300,
            layout="compressed"
        )
    else:
        fig = ax.figure

    ax_left = ax
    ax_right = ax.twinx()

    plt.rcParams.update({"font.size": fs})
    plt.rcParams["font.family"] = "Times New Roman"
    plt.rcParams["mathtext.fontset"] = "cm"

    if styles is None:
        styles = [
            {
                "color": _DEFAULT_COLORS[0],
                "marker": _DEFAULT_MARKERS[0],
                "linestyle": _DEFAULT_LINESTYLES[0],
            },
            {
                "color": _DEFAULT_COLORS[1],
                "marker": _DEFAULT_MARKERS[0],
                "linestyle": _DEFAULT_LINESTYLES[1],
            },
        ]

    if len(styles) != 2:
        raise ValueError("styles must contain exactly two dictionaries")

    plotted_any = False

    for y_param, y_label, axis, style in zip(
        y_params,
        y_labels,
        (ax_left, ax_right),
        styles
    ):

        _, _, this_plotted = plot_params(
            cond,
            x_param=x_param,
            y_param=y_param,
            phis_to_plot=phis_to_plot,
            ax=axis,
            show_markers=show_markers,
            show_lines=show_lines,
            x_label=x_label,
            y_label=y_label,
            set_xlim=set_xlim,
            percent_error=percent_error,
            legend_phi=False,
            title=False,
            fig_size=fig_size,
            fs=fs,
            show=False,
            close=False,
            style=style,
        )

        plotted_any = plotted_any or this_plotted

        # Position y-axes
        ax_left.yaxis.set_label_position("left")
        ax_left.yaxis.set_ticks_position("left")

        ax_right.yaxis.set_label_position("right")
        ax_right.yaxis.set_ticks_position("right")

        # Axis labels
        ax_left.set_xlabel(x_label if x_label is not None else x_param)
        ax_left.set_ylabel(y_labels[0])
        ax_right.set_ylabel(y_labels[1])

        # Black axis labels and ticks
        for axis in (ax_left, ax_right):
            axis.yaxis.label.set_color("black")
            axis.tick_params(
                axis="y",
                colors="black",
                direction="in"
            )

        ax_left.tick_params(
            axis="x",
            colors="black",
            direction="in"
        )

        # Black axis spines
        for axis in (ax_left, ax_right):
            for spine in axis.spines.values():
                spine.set_color("black")

    if set_xlim is not None:
        ax_left.set_xlim(*set_xlim)

    if set_ylim is not None:

        if len(set_ylim) != 2:
            raise ValueError(
                "set_ylim must contain two (min, max) tuples, "
                "one for each y-axis."
            )

        for axis, limits in zip((ax_left, ax_right), set_ylim):

            if limits is None:
                continue

            ymin, ymax = limits

            # Add 50% upper padding when upper bound is automatic
            if ymax is None:
                auto_min, auto_max = axis.get_ylim()
                ymax = auto_max + ylim_pad * (auto_max - auto_min)

            axis.set_ylim(ymin, ymax)

    # Title
    if title:
        ax_left.set_title(
            rf"$\theta = {cond.theta}^\circ,\; "
            rf"j_f = {cond.jf}\,[m/s],\; "
            rf"j_g = {cond.jgref}\,[m/s]$"
            + f", {cond.port}"
        )

    # Legend
    if legend_twin and plotted_any:

        from matplotlib.lines import Line2D

        handles = [
            Line2D(
                [0], [0],
                color=styles[i].get("color", _DEFAULT_COLORS[i]),
                marker=styles[i].get("marker", "o"),
                linestyle=styles[i].get("linestyle", "-"),
                label=y_labels[i],
            )
            for i in range(2)
        ]

        ax_left.legend(
            handles=handles,
            loc="best",
            edgecolor="white"
        )

    if created_fig:
        if show:
            plt.show()
        elif close:
            plt.close(fig)

    return fig, (ax_left, ax_right), plotted_any


def plot_contour2(
    cond,
    param: str,
    show=True,
    close=True,
    set_max=None,
    set_min=None,
    fig_size=4,
    colorbar_label=None,
    cbar_digits=2,
    suppress_colorbar=False,
    rot_angle=0,
    ngridr=50,
    ngridphi=50,
    colormap='plasma',
    num_levels=0,
    level_step=0.01,
    title=False,
    title_str='',
    extra_save_text='',
    annotate_h=False,
    cartesian=False,
    h_star_kwargs={'method': 'max_dsm', 'min_void': '0.05'},
    plot_measured_points=False,
    font_size=12,
    ax=None,
    fig=None,
    add_colorbar=True,
    show_area_avg: bool = True,
    area_avg_method: str = "trapezoid",
    area_avg_weighted: bool = False,
    area_avg_label: str | None = None,
    area_avg_fmt: str = ".4g",
    area_avg_fs: int | None = None,
):
    """
    Draw a contour plot for `param` from a condition object.

    If `ax` is None, creates its own figure/axes.
    If `ax` is provided, draws on that axes and does not show/close the figure.

    Returns
    -------
    ax : matplotlib axes
    mpbl : QuadContourSet
    cbar : Colorbar or None
    """
    created_fig = False
    cbar = None

    if ax is None:
        created_fig = True
        if cartesian:
            fig, ax = plt.subplots(figsize=(fig_size, fig_size), dpi=300)
        else:
            fig, ax = plt.subplots(
                figsize=(fig_size, fig_size),
                dpi=300,
                subplot_kw=dict(projection='polar')
            )
    else:
        if fig is None:
            fig = ax.figure

    plt.rcParams.update({'font.size': font_size})
    plt.rcParams["font.family"] = "Times New Roman"
    plt.rcParams["mathtext.fontset"] = "cm"

    rs, phis, vals = [], [], []

    for phi_angle, r_dict in cond.data.items():
        for r, midas_output in r_dict.items():
            if r >= 0:
                rs.append(r)
                phis.append(phi_angle)
                try:
                    vals.append(midas_output[param])
                except Exception:
                    vals.append(0.0)

    rs = np.asarray(rs, dtype=float)
    phis = (np.asarray(phis, dtype=float) + rot_angle) * np.pi / 180.0
    vals = np.asarray(vals, dtype=float)

    ri = np.linspace(0, 1, ngridr)
    phii = np.linspace(
        rot_angle * np.pi / 180.0,
        2 * np.pi + rot_angle * np.pi / 180.0,
        ngridphi
    )

    triang = tri.Triangulation(phis, rs)
    interpolator = tri.LinearTriInterpolator(triang, vals)

    PHII, RI = np.meshgrid(phii, ri)
    XI = RI * np.cos(PHII)
    YI = RI * np.sin(PHII)
    parami = interpolator(PHII, RI)

    # Fill masked -> NaN for nanmin/nanmax logic
    parami_f = parami.filled(np.nan) if np.ma.isMaskedArray(parami) else np.asarray(parami)

    if set_min is None:
        set_min = np.nanmin(parami_f)

    if set_max is None:
        pmax = np.nanmax(parami_f)
        set_max = pmax + 0.1 * pmax

    extend_min = set_min > np.nanmin(parami_f)
    extend_max = set_max < np.nanmax(parami_f)

    if extend_min and extend_max:
        extend_opt = 'both'
    elif extend_min:
        extend_opt = 'min'
    elif extend_max:
        extend_opt = 'max'
    else:
        extend_opt = 'neither'

    if abs(set_max - set_min) < level_step:
        level_step = 0.01 * (set_max - set_min)

    if num_levels:
        lvs = np.linspace(set_min, set_max, num_levels)
    else:
        if abs(set_max) < 1e-8:
            lvs = np.arange(set_max, abs(set_min) + 1e-8, level_step)
            lvs = np.flip(lvs) * -1
        else:
            lvs = np.arange(set_min, set_max + 1e-8, level_step)

    if cartesian:
        mpbl = ax.contourf(
            XI, YI, parami_f,
            levels=lvs,
            vmin=set_min,
            vmax=set_max,
            cmap=colormap
        )

        x = np.linspace(-1, 1, 200)
        ax.plot(x, np.sqrt(1 - x**2), color='black', linewidth=1)
        ax.plot(x, -np.sqrt(1 - x**2), color='black', linewidth=1)
        ax.set_aspect('equal', adjustable='box')
        ax.set_xlabel(r'$x/R$ [-]')
        ax.set_ylabel(r'$y/R$ [-]')
        ax.grid(False)
    else:
        mpbl = ax.contourf(
            PHII, RI, parami_f,
            levels=lvs,
            vmin=set_min,
            vmax=set_max,
            cmap=colormap,
            extend=extend_opt
        )
        ax.grid(False)
        ax.set_yticklabels([])
        ax.set_xticklabels([])

    if annotate_h:
        hstar = cond.find_hstar_pos(**h_star_kwargs)
        ax.annotate(
            'h',
            (-1, 1 - hstar),
            (1, 1 - hstar),
            arrowprops=dict(color='r', width=3, headwidth=3),
            color='r',
            verticalalignment='center'
        )

    if plot_measured_points:
        if cartesian:
            pts_x = rs * np.cos(phis)
            pts_y = rs * np.sin(phis)
            ax.plot(pts_x, pts_y, 'k.', markersize=2)
        else:
            ax.plot(phis, rs, 'k.', markersize=2)

    if colorbar_label is None:
        colorbar_label = param
        if param == 'alpha':
            colorbar_label = r"$\alpha \ [-]$"
        elif param == 'ai':
            colorbar_label = r"$a_{i} \ [m^{-1}]$"
        elif param == 'Dsm1':
            colorbar_label = r"$D_{sm,1} \ [mm]$"
        elif param == 'ug1':
            colorbar_label = r"$v_{g} \ [m/s]$"

    if (not suppress_colorbar) and add_colorbar:
        span = set_max - set_min
        if span > 0:
            tx = np.linspace(set_min, set_max, 6)
        else:
            tx = [set_min]

        cbar = fig.colorbar(
            mpbl,
            ax=ax,
            label=colorbar_label,
            ticks=tx,
            format=FormatStrFormatter(f"%.{cbar_digits}f"),
        )

    if title_str != '':
        title = True
    if title:
        ax.set_title(title_str if title_str else str(cond))

    # Area-averaged value
    if show_area_avg:

        avg_text = _format_area_avg(
            cond,
            param,
            method=area_avg_method,
            weighted=area_avg_weighted,
            label=area_avg_label,
            fmt=area_avg_fmt,
        )

        _annotate_area_avg(
            ax,
            avg_text,
            fs=(
                area_avg_fs
                if area_avg_fs is not None
                else font_size
            ),
            contour=True,
        )

    if created_fig:
        fig.tight_layout()
        if show:
            plt.show()
        elif close:
            plt.close(fig)

    return ax, mpbl, cbar

def _make_key_fn(org_spec):
    """
    Returns a function cond -> key used to bin into rows/cols.

    org_spec can be:
      - "port" (attribute name)
      - "pair" (special: (jf, jgref))
      - ("jf","jgref") (tuple/list of attributes)
      - callable(cond) -> key
    """
    if callable(org_spec):
        return org_spec

    if isinstance(org_spec, str):
        s = org_spec.lower().strip()

        if s == "pair":
            attrs = ("jf", "jgref")
            return lambda cond: tuple(getattr(cond, a) for a in attrs)

        # extend with other shorthands if you want:
        # if s == "pair_loc": attrs = ("jf","jgref","port")

        return lambda cond: getattr(cond, org_spec)

    if isinstance(org_spec, (tuple, list)):
        attrs = tuple(org_spec)
        return lambda cond: tuple(getattr(cond, a) for a in attrs)

    raise TypeError(f"Unsupported org spec: {org_spec!r}")

def plot_contour_grid(
    database,
    param: str,
    row_org='pair',
    col_org='port',
    *,
    cartesian=False,
    fig_size=3.0,
    ngridr=50,
    ngridphi=50,
    rot_angle=0,
    colormap='plasma',
    num_levels=0,
    level_step=0.01,
    set_min=None,
    set_max=None,
    font_size=10,
    show=True,
    close=True,
    shared_colorbar=True,
    colorbar_label=None,
    cbar_digits=2,
    sort_key=None,
    on_duplicate="last",
    suppress_title=False,
    show_area_avg: bool = True,
    area_avg_method: str = "trapezoid",
    area_avg_weighted: bool = False,
    area_avg_label: str | None = None,
    area_avg_fmt: str = ".4g",
    area_avg_fs: int | None = None,
):
    import matplotlib.pyplot as plt
    import numpy as np
    from collections import defaultdict

    def _format_attr(cond, attr):
        if attr == "theta":
            return rf"$\theta = {cond.theta}^\circ$"
        if attr == "pair":
            return rf"$j_f = {cond.jf:.2f}\,[m/s], j_{{gref}} = {cond.jgref:.2f}\,[m/s]$"
        if attr == "port":
            return f"{cond.port}"
        if attr == "database":
            return f"Author: {cond.database}"
        return f"{attr}={getattr(cond, attr)}"

    def _default_sort(vals):
        try:
            return sorted(vals)
        except Exception:
            return sorted(vals, key=lambda x: str(x))

    def _coerce_numeric_array(x):
        """
        Return x as a 1D float array with only finite numeric values kept.
        Invalid entries like '#N/A', None, '', etc. are discarded.
        """
        if x is None:
            return np.array([], dtype=float)

        arr = np.asarray(x, dtype=object).ravel()
        cleaned = []

        for v in arr:
            try:
                fv = float(v)
                if np.isfinite(fv):
                    cleaned.append(fv)
            except (TypeError, ValueError):
                pass

        return np.asarray(cleaned, dtype=float)

    if sort_key is None:
        sort_key = _default_sort

    row_key = _make_key_fn(row_org)
    col_key = _make_key_fn(col_org)

    vary_attrs = ["theta", "pair", "port", "database"]

    if row_org not in vary_attrs:
        raise ValueError(f"row_org={row_org!r} is not supported")
    if col_org not in vary_attrs:
        raise ValueError(f"col_org={col_org!r} is not supported")
    if row_org == col_org:
        raise ValueError("row_org and col_org must be different")

    fixed_attrs = [attr for attr in vary_attrs if attr not in {row_org, col_org}]

    def _fixed_key(cond):
        vals = []
        for attr in fixed_attrs:
            if attr == "pair":
                vals.append((cond.jf, cond.jgref))
            else:
                vals.append(getattr(cond, attr))
        return tuple(vals)

    grouped = defaultdict(list)
    for cond in database:
        grouped[_fixed_key(cond)].append(cond)

    plt.rcParams.update({'font.size': font_size})
    plt.rcParams["font.family"] = "Times New Roman"
    plt.rcParams["mathtext.fontset"] = "cm"

    # Compute global limits only from valid numeric entries
    if set_min is None or set_max is None:
        vals_all = []

        for cond in database:
            for _, r_dict in cond.data.items():
                for r, midas_output in r_dict.items():
                    if r < 0:
                        continue

                    try:
                        vals = _coerce_numeric_array(midas_output[param])
                        if vals.size > 0:
                            vals_all.extend(vals.tolist())
                    except Exception:
                        pass

        vals_all = np.asarray(vals_all, dtype=float)

        if vals_all.size > 0:
            if set_min is None:
                set_min = np.nanmin(vals_all)
            if set_max is None:
                vmax = np.nanmax(vals_all)
                set_max = vmax + 0.1 * vmax

    figures = {}

    for gkey, conds in grouped.items():
        row_vals = sort_key({row_key(c) for c in conds})
        col_vals = sort_key({col_key(c) for c in conds})

        nrows, ncols = len(row_vals), len(col_vals)
        subplot_kw = {} if cartesian else dict(projection='polar')

        fig, axes = plt.subplots(
            nrows,
            ncols,
            figsize=(fig_size * ncols, fig_size * nrows),
            dpi=300,
            subplot_kw=subplot_kw,
            squeeze=False,
        )

        lookup = {}
        for cond in conds:
            rk = row_key(cond)
            ck = col_key(cond)
            key = (rk, ck)

            if key in lookup:
                if on_duplicate == "first":
                    continue
                if on_duplicate == "error":
                    raise ValueError(
                        f"Duplicate condition for cell {key}: {lookup[key]} and {cond}"
                    )

            lookup[key] = cond

        mappable = None

        for i, rv in enumerate(row_vals):
            for j, cv in enumerate(col_vals):
                ax = axes[i, j]
                cond = lookup.get((rv, cv))

                if i == 0:
                    ax.set_title(f"{cv}")

                if j == 0:
                    ax.text(
                        -0.15, 0.5, f"{rv}",
                        transform=ax.transAxes,
                        rotation=90,
                        va='center',
                        ha='right'
                    )

                if cond is None:
                    ax.axis('off')
                    continue

                try:
                    _, mpbl, _ = plot_contour2(
                        cond,
                        param,
                        show=False,
                        close=False,
                        cartesian=cartesian,
                        fig_size=fig_size,
                        suppress_colorbar=True,
                        add_colorbar=False,
                        rot_angle=rot_angle,
                        ngridr=ngridr,
                        ngridphi=ngridphi,
                        colormap=colormap,
                        num_levels=num_levels,
                        level_step=level_step,
                        set_min=set_min,
                        set_max=set_max,
                        font_size=font_size,
                        ax=ax,
                        fig=fig,
                        title=False,
                        show_area_avg=show_area_avg,
                        area_avg_method=area_avg_method,
                        area_avg_weighted=area_avg_weighted,
                        area_avg_label=area_avg_label,
                        area_avg_fmt=area_avg_fmt,
                        area_avg_fs=area_avg_fs,
                    )
                    mappable = mpbl

                except Exception:
                    # This condition cannot be plotted for this param.
                    # Leave the cell empty.
                    ax.axis('off')
                    continue

        if conds:
            cond0 = conds[0]
            parts = [_format_attr(cond0, attr) for attr in fixed_attrs]
            if suppress_title == False:
                fig.suptitle(", ".join(parts), y=0.995)

        fig.tight_layout(rect=[0, 0, 1, 0.97])

        if shared_colorbar and (mappable is not None):
            cbar_label = colorbar_label
            if cbar_label is None:
                cbar_label = param
                if param == 'alpha':
                    cbar_label = r"$\alpha \ [-]$"
                elif param == 'ai':
                    cbar_label = r"$a_{i} \ [m^{-1}]$"
                elif param == 'Dsm1':
                    cbar_label = r"$D_{sm,1} \ [mm]$"
                elif param == 'ug1':
                    cbar_label = r"$v_{g} \ [m/s]$"

            fig.colorbar(
                mappable,
                ax=axes,
                fraction=0.02,
                pad=0.02,
                label=cbar_label,
                format=FormatStrFormatter(f"%.{cbar_digits}f"),
            )

        figures[gkey] = (fig, axes)

        if show:
            plt.show()
        elif close:
            plt.close(fig)

    return figures


def plot_parity(
    conditions, x, y,
    *,
    variable='database',
    p_err=10,
    scale='linear',
    ax=None,
    x_label='Reference',
    y_label='Calculated',
    title=None,
    marker_size=50,
    show_legend=True,
    set_xlim=None,
    set_ylim=None,
    fig_size=(4, 4),
    fs=12,
    show=True,
    close=True,
):
    """
    Plot calculated versus reference values, grouped by a Condition attribute.

    Parameters
    ----------
    conditions : list[Condition]
        Conditions corresponding to the reference and calculated values.
    x, y : array-like
        Reference and calculated values, respectively.
    variable : str or None, default 'database'
        Condition attribute used to group and style points.
        None plots all points with the same style.
    p_err : float, default 10
        Percentage error bounds relative to reference values.
    scale : {'linear', 'log'}, default 'linear'
        Axis scaling. 'log' applies to both axes.
    ax : matplotlib.axes.Axes, optional
        Existing axes.
    """

    conditions = list(conditions)
    x = np.asarray(x, dtype=float).ravel()
    y = np.asarray(y, dtype=float).ravel()

    if len(conditions) != len(x) or len(x) != len(y):
        raise ValueError("conditions, x, and y must have matching lengths.")

    vary_attrs = ('theta', 'jf', 'jgref', 'port', 'database')

    if variable is not None and variable not in vary_attrs:
        raise ValueError(f"variable must be one of {vary_attrs} or None; got {variable!r}")

    if not np.isfinite(p_err) or p_err < 0:
        raise ValueError("p_err must be finite and nonnegative.")

    if scale not in ('linear', 'log'):
        raise ValueError("scale must be 'linear' or 'log'.")

    if scale == 'log' and p_err >= 100:
        raise ValueError("p_err must be less than 100 for logarithmic scaling.")

    def _format_attr(cond, attr):
        if attr == 'theta':
            return rf"$\theta = {cond.theta}^\circ$"
        if attr == 'jf':
            return rf"$j_f = {cond.jf:.2f}\,[m/s]$"
        if attr == 'jgref':
            return rf"$j_{{gref}} = {cond.jgref:.2f}\,[m/s]$"
        if attr == 'port':
            return str(cond.port)
        if attr == 'database':
            return f"Author: {cond.database}"
        return f"{attr}={getattr(cond, attr)}"

    valid = np.isfinite(x) & np.isfinite(y)

    if scale == 'log':
        valid &= (x > 0) & (y > 0)

    x = x[valid]
    y = y[valid]
    conditions = [cond for cond, keep in zip(conditions, valid) if keep]

    if not len(x):
        raise ValueError("No valid data points to plot.")

    if variable is None:
        groups = {'All data': np.arange(len(x))}
    else:
        groups = {}

        for i, cond in enumerate(conditions):
            key = getattr(cond, variable)
            groups.setdefault(key, []).append(i)

        groups = {
            key: np.asarray(indices, dtype=int)
            for key, indices in groups.items()
        }

    if ax is None:
        fig, ax = plt.subplots(figsize=fig_size, dpi=300)
    else:
        fig = ax.figure

    error = p_err / 100

    values = np.concatenate((x, y, x * (1 - error), x * (1 + error)))

    vmin = np.min(values)
    vmax = np.max(values)

    if scale == 'log':
        lower = vmin / 1.2
        upper = vmax * 1.2
        line_x = np.geomspace(lower, upper, 200)
    else:
        span = vmax - vmin
        margin = 0.05 * span if span > 0 else max(abs(vmax) * 0.05, 0.05)

        lower = min(0, vmin - margin)
        upper = vmax + margin
        line_x = np.linspace(lower, upper, 200)

    ax.plot(line_x, line_x, color='black', linestyle='-', linewidth=1, label='1:1')

    if p_err > 0:
        ax.plot(
            line_x, line_x * (1 + error),
            color='black', linestyle=':', linewidth=1,
            label=fr'$\pm${p_err:g}%'
        )
        ax.plot(
            line_x, line_x * (1 - error),
            color='black', linestyle=':', linewidth=1
        )

    for i, (key, indices) in enumerate(groups.items()):

        color = _DEFAULT_COLORS[i % len(_DEFAULT_COLORS)]
        marker = _DEFAULT_MARKERS[i % len(_DEFAULT_MARKERS)]

        label = (
            'All data' if variable is None
            else _format_attr(conditions[indices[0]], variable)
        )

        ax.scatter(
            x[indices], y[indices],
            s=marker_size,
            marker=marker,
            facecolor=color,
            edgecolor='black',
            linewidth=0.7,
            label=label,
            zorder=3
        )

    ax.set_xscale(scale)
    ax.set_yscale(scale)
    ax.set_xlim(set_xlim if set_xlim is not None else (lower, upper))
    ax.set_ylim(set_ylim if set_ylim is not None else (lower, upper))
    ax.set_xlabel(x_label, fontsize=fs)
    ax.set_ylabel(y_label, fontsize=fs)

    if title is not None:
        ax.set_title(title, fontsize=fs)

    ax.tick_params(axis='both', labelsize=fs)

    if show_legend:
        ax.legend(fontsize=fs - 2)

    if show:
        plt.show()

    if close:
        plt.close(fig)

    return fig, ax


def dfm_analysis(
    database,
    mode='vgj',
    method='legacy',
    *,
    styles=None,
    labels=None,
    ax=None,
    regression='global',
    show_fit=True,
    show_reference=True,
    show_equation=True,
    show_legend=True,
    marker_size=50,
    marker_edgecolor='black',
    x_label=None,
    y_label=None,
    title=None,
    set_xlim=None,
    set_ylim=None,
    fig_size=(4, 4),
    fs=12,
    show=True,
    close=True,
):
    """
    Perform drift-flux or alpha-beta analysis.

    Parameters
    ----------
    database : Condition, sequence, or dict
        A single condition, a sequence of conditions, or a
        dictionary mapping dataset labels to conditions.

    mode : str
        'vgj' or 'alphabeta'.

    method : str
        Area integration method.

    styles : dict, optional
        Per-database style overrides.

    labels : dict, optional
        Per-database legend label overrides.

    regression : str
        'global'   : Fit all conditions together.
        'database' : Fit each database separately.
        'none'     : Do not perform regression.

    Returns
    -------
    fig : matplotlib.figure.Figure
    ax : matplotlib.axes.Axes
    results : dict
        Regression coefficients and statistics.
    """

    if mode not in ('vgj', 'alphabeta'):
        raise ValueError("mode must be 'vgj' or 'alphabeta'")

    if regression not in ('global', 'database', 'none'):
        raise ValueError(
            "regression must be 'global', 'database', or 'none'"
        )

    styles = {} if styles is None else styles
    labels = {} if labels is None else labels

    # Normalize input into labeled groups
    if isinstance(database, Mapping):
        groups = {}

        for name, conds in database.items():
            if hasattr(conds, 'data'):
                groups[name] = [conds]
            else:
                groups[name] = list(conds)

    else:
        if hasattr(database, 'data'):
            database = [database]
        else:
            database = list(database)

        groups = {}

        for cond in database:
            name = getattr(cond, 'database', 'Unknown')
            groups.setdefault(name, []).append(cond)

    if not groups or not any(groups.values()):
        raise ValueError("No conditions provided")

    created_fig = ax is None

    if ax is None:
        fig, ax = plt.subplots(
            figsize=fig_size,
            dpi=300,
            layout='compressed'
        )
    else:
        fig = ax.figure

    plt.rcParams.update({'font.size': fs})
    plt.rcParams['font.family'] = 'Times New Roman'
    plt.rcParams['mathtext.fontset'] = 'cm'

    ax.tick_params(direction='in', which='both')

    group_styles = {}

    for i, name in enumerate(groups):

        style = {
            'marker': _DEFAULT_MARKERS[i % len(_DEFAULT_MARKERS)],
            'color': _DEFAULT_COLORS[i % len(_DEFAULT_COLORS)],
            'label': str(name),
        }

        style.update(styles.get(name, {}))

        if name in labels:
            style['label'] = labels[name]

        group_styles[name] = style

    data = {}

    for name, conds in groups.items():

        xs = []
        ys = []

        for cond in conds:

            if mode == 'vgj':

                x = cond.j
                y = void_area_avg(
                    cond,
                    'ug1',
                    method=method
                )

            elif mode == 'alphabeta':

                x = cond.jgloc / cond.j
                y = area_avg(
                    cond,
                    'alpha',
                    method=method
                )

            # Require real, finite scalar values
            x = np.asarray(x).item()
            y = np.asarray(y).item()

            if not np.isreal(x) or not np.isreal(y):
                raise ValueError(
                    f"Complex value encountered for {cond}"
                )

            x = float(np.real(x))
            y = float(np.real(y))

            if not np.isfinite(x) or not np.isfinite(y):
                continue

            xs.append(x)
            ys.append(y)

        data[name] = (
            np.asarray(xs, dtype=float),
            np.asarray(ys, dtype=float)
        )

    plotted_any = False

    for name, (xs, ys) in data.items():

        if len(xs) == 0:
            continue

        style = group_styles[name]

        ax.scatter(
            xs,
            ys,
            s=marker_size,
            marker=style['marker'],
            facecolor=style['color'],
            edgecolor=marker_edgecolor,
            linewidth=0.8,
            label=style['label'],
            zorder=3,
        )

        plotted_any = True

    def fit_data(xs, ys):

        if len(xs) < 2:
            return None

        if mode == 'vgj':

            if np.ptp(xs) == 0:
                return None

            fit = linregress(xs, ys)

            m = fit.slope
            b = fit.intercept
            r2 = fit.rvalue**2

        elif mode == 'alphabeta':

            denominator = np.sum(xs**2)

            if denominator == 0:
                return None

            m = np.sum(xs * ys) / denominator
            b = 0.0

            y_pred = m * xs

            ss_res = np.sum((ys - y_pred)**2)
            ss_tot = np.sum((ys - np.mean(ys))**2)

            r2 = (
                1 - ss_res / ss_tot
                if ss_tot > 0
                else np.nan
            )

        return {
            'm': m,
            'b': b,
            'r2': r2,
            'n': len(xs),
        }

    results = {}

    if regression == 'global':

        xs_all = np.concatenate([v[0] for v in data.values()])
        ys_all = np.concatenate([v[1] for v in data.values()])

        results['global'] = fit_data(xs_all, ys_all)

    elif regression == 'database':

        for name, (xs, ys) in data.items():
            results[name] = fit_data(xs, ys)

    if set_xlim is not None:
        xmin, xmax = set_xlim

    else:
        xs_all = np.concatenate([v[0] for v in data.values()])

        if xs_all.size:
            xmin = min(0, np.min(xs_all))
            xmax = np.max(xs_all)
        else:
            xmin, xmax = 0, 1

        if xmin == xmax:
            xmax = xmin + 1

    x_fit = np.linspace(xmin, xmax, 200)

    if show_fit:

        for name, result in results.items():

            if result is None:
                continue

            m = result['m']
            b = result['b']

            if name == 'global':
                color = 'black'
                label = 'Global fit'
            else:
                color = group_styles[name]['color']
                label = f"{group_styles[name]['label']} fit"

            ax.plot(
                x_fit,
                m * x_fit + b,
                color=color,
                linestyle='-',
                linewidth=1.5,
                label=label,
                zorder=2,
            )

    if mode == 'alphabeta' and show_reference:

        ax.plot(
            x_fit,
            x_fit,
            color='black',
            linestyle='--',
            linewidth=1,
            alpha=0.3,
            label=r'$\langle\alpha\rangle=\langle\beta\rangle$',
        )

    if show_equation and results:

        equations = []

        for name, result in results.items():

            if result is None:
                continue

            m = result['m']
            b = result['b']
            r2 = result['r2']

            if mode == 'vgj':

                equation = (
                    rf"$C_0={m:.3f},\ "
                    rf"V_{{gj}}={b:.3f},\ "
                    rf"R^2={r2:.3f}$"
                )

            else:

                equation = (
                    rf"$m={m:.3f},\ "
                    rf"R^2={r2:.3f}$"
                )

            if regression == 'database':
                equation = f"{group_styles[name]['label']}: " + equation

            equations.append(equation)

        ax.text(
            0.98,
            0.02,
            '\n'.join(equations),
            transform=ax.transAxes,
            ha='right',
            va='bottom',
            fontsize=fs,
        )

    if mode == 'vgj':

        default_x = r'$\langle j\rangle$ [m/s]'
        default_y = r'$\langle\!\langle v_g\rangle\!\rangle$ [m/s]'
        default_title = 'Drift-Flux Analysis'

    else:

        default_x = r'$\langle\beta\rangle$ [-]'
        default_y = r'$\langle\alpha\rangle$ [-]'
        default_title = 'Alpha-Beta Analysis'

    ax.set_xlabel(x_label if x_label is not None else default_x)
    ax.set_ylabel(y_label if y_label is not None else default_y)

    all_conds = [
        cond
        for conds in groups.values()
        for cond in conds
    ]

    thetas = {cond.theta for cond in all_conds}

    if title is None:

        title = default_title

        if len(thetas) == 1:
            theta = next(iter(thetas))
            title = rf'$\theta={theta:g}^\circ$ ' + title

    if title:
        ax.set_title(title)

    if set_xlim is not None:
        ax.set_xlim(*set_xlim)

    if set_ylim is not None:
        ax.set_ylim(*set_ylim)

    if show_legend and plotted_any:
        ax.legend(
            loc='best',
            edgecolor='white'
        )

    if created_fig:

        if show:
            plt.show()

        elif close:
            plt.close(fig)

    return fig, ax, results