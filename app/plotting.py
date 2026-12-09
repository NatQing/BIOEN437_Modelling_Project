"""Matplotlib plots. Single run: step plot. Ensemble: mean line with +-1 SD band."""
import colorsys
import io

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

try:  # seaborn is optional; it only changes the look
    import seaborn as sns
    sns.set_theme(style="whitegrid")
except Exception:  # pragma: no cover
    pass


LEGEND_MAX = 20   # no legend above this many plotted variables (it would cover the plot)


def color_for_index(i):
    """Fixed colour of the i-th variable of a model; it never depends on how many variables there are.
    Variables 0-9 use the 10 standard colours, 10-19 their lighter partners, then evenly spread hues."""
    if i < 20:
        rgb = plt.get_cmap("tab20")(2 * i if i < 10 else 2 * (i - 10) + 1)[:3]
    else:
        rgb = colorsys.hsv_to_rgb(((i - 20) * 0.618033988749895 + 0.05) % 1.0, 0.65, 0.85)
    return matplotlib.colors.to_hex(rgb)


def species_colors(species):
    """{name: '#rrggbb'}. A variable's colour is set by its position in the model alone (order of first
    appearance), so it is the same whichever variables are shown and when others are added after it."""
    return {name: color_for_index(i) for i, name in enumerate(species)}


def fig_to_png(fig):
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=110, bbox_inches="tight")
    plt.close(fig)
    return buf.getvalue()


def plot_geometry(fig, dpi=110, pad=0.1):
    """Where the axes sit inside the PNG that fig_to_png will produce (it crops tightly), as fractions of the
    image width/height measured from the top-left, plus the x range. Lets the page turn a mouse position into a time."""
    ax = fig.axes[0]
    renderer = fig.canvas.get_renderer()
    tight = fig.get_tightbbox(renderer)
    box = ax.get_window_extent(renderer)
    scale = 1.0 / fig.dpi
    w, h = tight.width + 2 * pad, tight.height + 2 * pad
    left = (box.x0 * scale - tight.x0 + pad) / w
    right = (box.x1 * scale - tight.x0 + pad) / w
    top = (tight.y1 + pad - box.y1 * scale) / h
    bottom = (tight.y1 + pad - box.y0 * scale) / h
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    return {"left": left, "right": right, "top": top, "bottom": bottom, "xlim": [x0, x1], "ylim": [y0, y1],
            "width": round(w * dpi), "height": round(h * dpi)}


def _figsize(size):
    """Figure size in inches from a size in pixels (the plot panel), default 8 x 4.5."""
    return (size[0] / 110, size[1] / 110) if size else (8, 4.5)


def _zoom(ax, window, series):
    """Show only the time window (lo, hi). `series` = [(x, y)] arrays of what is drawn: the y axis is fitted to
    the part inside the window, including the value held over from just before it (step plots)."""
    lo, hi = window
    ax.set_xlim(lo, hi)
    ys = []
    for x, y in series:
        x, y = np.asarray(x), np.asarray(y)
        first = max(0, int(np.searchsorted(x, lo, side="right")) - 1)
        last = int(np.searchsorted(x, hi, side="left")) + 1
        if last > first:
            ys.append(y[first:last])
    if ys:
        ymin, ymax = min(float(np.min(v)) for v in ys), max(float(np.max(v)) for v in ys)
        pad = 0.05 * (ymax - ymin) or 0.5
        ax.set_ylim(ymin - pad, ymax + pad)


def plot_single(traj, species, t_end, size=None, window=None):
    fig, ax = plt.subplots(figsize=_figsize(size))
    times, counts = traj.times, traj.counts
    if times[-1] < t_end:  # hold the last state to the end time
        times = np.append(times, t_end)
        counts = np.vstack([counts, counts[-1]])
    colors = species_colors(traj.species)
    for s in species:
        ax.plot(times, counts[:, traj.species.index(s)], drawstyle="steps-post", label=s, color=colors[s])
    ax.set_xlabel("time")
    ax.set_ylabel("molecule count")
    ax.set_xlim(0, t_end)
    if window:
        _zoom(ax, window, [(times, counts[:, traj.species.index(s)]) for s in species])
    if len(species) <= LEGEND_MAX:
        ax.legend()
    fig.tight_layout()
    return fig


def plot_ensemble(ens, species, overlay=False, max_overlay=50, size=None, window=None):
    fig, ax = plt.subplots(figsize=_figsize(size))
    colors = species_colors(ens.species)
    for s in species:
        color = colors[s]
        ax.plot(ens.grid, ens.mean[s], label=f"{s} mean", color=color)
        if overlay:
            for run in ens.runs[s][:max_overlay]:
                ax.plot(ens.grid, run, color=color, alpha=0.12, linewidth=0.8, drawstyle="steps-post")
        ax.fill_between(ens.grid, ens.mean[s] - ens.sd[s], ens.mean[s] + ens.sd[s], color=color, alpha=0.25)
    ax.set_xlabel("time")
    ax.set_ylabel("molecule count")
    ax.set_title(f"Mean ± 1 SD of {ens.n_runs} runs")
    if window:
        series = []
        for s in species:
            series += [(ens.grid, ens.mean[s] - ens.sd[s]), (ens.grid, ens.mean[s] + ens.sd[s])]
            if overlay:
                series += [(ens.grid, run) for run in ens.runs[s][:max_overlay]]
        _zoom(ax, window, series)
    if len(species) <= LEGEND_MAX:
        ax.legend()
    fig.tight_layout()
    return fig


def plot_histogram(values, title, poisson_mean=None):
    from math import exp, lgamma, log
    fig, ax = plt.subplots(figsize=(6, 3.5))
    values = np.asarray(values)
    bins = np.arange(values.min(), values.max() + 2) - 0.5
    ax.hist(values, bins=bins, density=True, alpha=0.7, label="simulation")
    if poisson_mean:
        xs = np.arange(values.min(), values.max() + 1)
        ax.plot(xs, [exp(-poisson_mean + x * log(poisson_mean) - lgamma(x + 1)) for x in xs],
                "o-", color="black", label="Poisson")
    ax.set_xlabel("final count")
    ax.set_ylabel("probability")
    ax.set_title(title)
    ax.legend()
    fig.tight_layout()
    return fig


def plot_v2(grid, species, ours_mean, ours_sd, ref_mean, ref_sd, z_mean, z_sd, n_ours, n_ref):
    """V2 figure: our mean and SD over Tellurium's, and the difference in standard errors."""
    colors = species_colors(species)
    fig, axes = plt.subplots(3, 1, figsize=(7, 8.5), sharex=True)
    for s in species:
        axes[0].plot(grid, ours_mean[s], color=colors[s], label=f"{s} (this site)")
        axes[0].plot(grid, ref_mean[s], color=colors[s], linestyle="--", marker="o", markersize=3, label=f"{s} (Tellurium)")
        axes[1].plot(grid, ours_sd[s], color=colors[s])
        axes[1].plot(grid, ref_sd[s], color=colors[s], linestyle="--", marker="o", markersize=3)
        axes[2].plot(grid, z_mean[s], color=colors[s], label=f"{s} mean")
        axes[2].plot(grid, z_sd[s], color=colors[s], linestyle=":", label=f"{s} SD")
    axes[0].set_ylabel("mean count")
    axes[0].set_title(f"V2: this site ({n_ours} runs, solid) vs Tellurium ({n_ref} runs, dashed)")
    axes[0].legend(fontsize=7, ncol=2)
    axes[1].set_ylabel("standard deviation")
    for level in (-3, 3):
        axes[2].axhline(level, color="red", linewidth=0.8, linestyle="--")
    axes[2].axhline(0, color="black", linewidth=0.6)
    axes[2].set_ylabel("difference / standard error")
    axes[2].set_xlabel("time")
    axes[2].set_title("Difference in standard errors (dashed red = ±3)", fontsize=9)
    axes[2].legend(fontsize=7, ncol=4)
    fig.tight_layout()
    return fig


def plot_v3(grid, species, run_a, run_b, run_c, seed):
    """V3 figure: runs with the same seed lie on top of each other; a different seed does not.
    run_* are arrays (grid points, species)."""
    colors = species_colors(species)
    fig, axes = plt.subplots(2, 1, figsize=(7, 6), sharex=True, gridspec_kw={"height_ratios": [3, 1.6]})
    for i, s in enumerate(species):
        axes[0].plot(grid, run_a[:, i], color=colors[s], linewidth=2.5, drawstyle="steps-post", label=f"{s}, seed {seed}")
        axes[0].plot(grid, run_b[:, i], color="black", linewidth=1, linestyle=":", drawstyle="steps-post")
        axes[0].plot(grid, run_c[:, i], color=colors[s], linewidth=1.2, alpha=0.55, linestyle="--", drawstyle="steps-post")
    axes[0].set_ylabel("molecule count")
    axes[0].set_title(f"V3: solid = seed {seed}; black dots = seed {seed} again (identical); dashed = seed {seed + 1}", fontsize=9)
    axes[0].legend(fontsize=7, ncol=4)
    axes[1].plot(grid, np.abs(run_b - run_a).sum(axis=1), color="black", linewidth=2, label=f"seed {seed} again minus first run")
    axes[1].plot(grid, np.abs(run_c - run_a).sum(axis=1), color="#E07B2E", linewidth=1.5, label=f"seed {seed + 1} minus first run")
    axes[1].set_ylabel("total |difference|")
    axes[1].set_xlabel("time")
    axes[1].legend(fontsize=7)
    fig.tight_layout()
    return fig
