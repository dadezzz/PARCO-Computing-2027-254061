#!/usr/bin/env python3
"""Aggregate the triangle-counting campaign and produce report-ready numbers.

Reads the raw campaign files written by ``run.sh``:

    results/samples.csv   one row per measured run
    results/phases.csv    one row per run and preprocessing phase
    results/meta.csv      structural statistics, once per configuration

and writes, into ``analysis/out/``:

    timings.csv                 every configuration: median, p90, speedups, ...
    structural.csv              |V|, |E|, T(G), degree stats, W
    schedule_p16.csv            the schedule/chunk grid at p = 16
    preprocessing.csv           preprocessing time per variant/threads
    preprocessing_phases.csv    phase times per configuration
    preprocessing_phase_summary.csv
    breakeven.csv               degree-vs-id break-even
    fig_*.png / .svg            figures

No result is hard-coded: every number and figure is derived from the three CSVs.
The console prints the integrity checks and the headline scaling/orientation
numbers; the CSVs hold the full detail.

Usage:
    uv run --project analysis analysis
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import LogLocator, NullFormatter, ScalarFormatter

ROOT = Path(__file__).resolve().parent.parent.parent.parent
RESULTS = ROOT / "results"
OUT = Path(__file__).resolve().parent.parent.parent / "out"
OUT.mkdir(parents=True, exist_ok=True)

DATASETS = [
    "ca-AstroPh.txt",
    "ca-CondMat.txt",
    "ca-HepTh.txt",
    "com-dblp.ungraph.txt",
    "facebook_combined.txt",
    "wiki-Talk.txt",
]
SHORT = {
    "ca-AstroPh.txt": "ca-AstroPh",
    "ca-CondMat.txt": "ca-CondMat",
    "ca-HepTh.txt": "ca-HepTh",
    "com-dblp.ungraph.txt": "com-dblp",
    "facebook_combined.txt": "facebook",
    "wiki-Talk.txt": "wiki-Talk",
}
ORIENTATION = {
    "omp-degree": "ascending",
    "seq-degree": "ascending",
    "omp-id": "id",
    "seq-id": "id",
    "omp-degree-desc": "descending",
    "seq-degree-desc": "descending",
}
SEQ_OF = {
    "omp-degree": "seq-degree",
    "omp-id": "seq-id",
    "omp-degree-desc": "seq-degree-desc",
}
COLOR = {"ascending": "#1b7f4b", "id": "#2b6cb0", "descending": "#c2410c"}
MARKER = {"ascending": "o", "id": "s", "descending": "^"}

# Phase groups used by the preprocessing figure.
PHASE_GROUPS = {
    "read_lines": "parse",
    "parse_lines": "parse",
    "normalize_dataset": "parse",
    "vec_sort by id": "sort/dedup",
    "vec_deduplicate": "sort/dedup",
    "remap_ids_without_spaces": "dense remap",
    "calculate_vertex_degrees": "degree orient",
    "vec_sort v_and_dvs": "degree orient",
    "remap_ids_by_degree": "degree orient",
    "vec_sort by degree": "degree orient",
    "csr_init": "CSR",
}
PHASE_ORDER = ["parse", "sort/dedup", "dense remap", "degree orient", "CSR"]

plt.rcParams.update(
    {
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.labelsize": 9,
        "legend.fontsize": 8,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "figure.dpi": 120,
        "savefig.dpi": 200,
        "savefig.bbox": "tight",
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)


def style_log_y(ax: plt.Axes) -> None:
    """Readable log-y ticks: decades for wide ranges, 1/2/5 for narrow ones."""
    lo, hi = ax.get_ylim()
    if lo > 0 and hi / lo < 70:
        ax.yaxis.set_major_locator(
            LogLocator(base=10, subs=(1.0, 2.0, 5.0), numticks=12)
        )
        ax.yaxis.set_major_formatter(ScalarFormatter())
        ax.yaxis.set_minor_formatter(NullFormatter())
    else:
        ax.yaxis.set_major_locator(LogLocator(base=10))
        ax.yaxis.set_minor_formatter(NullFormatter())


# --------------------------------------------------------------------------
# Loading and derived tables
# --------------------------------------------------------------------------


def schedule_label(schedule: str, chunk: int) -> str:
    if schedule == "none":
        return "sequential"
    if chunk == 0:
        return schedule
    return f"{schedule}:{chunk}"


def load_data() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    samples = pd.read_csv(RESULTS / "samples.csv")
    phases = pd.read_csv(RESULTS / "phases.csv")
    meta = pd.read_csv(RESULTS / "meta.csv")

    samples["chunk"] = samples["chunk"].fillna(0).astype(int)
    samples["threads"] = samples["threads"].astype(int)
    samples["run"] = samples["run"].astype(int)
    samples["schedule"] = samples["schedule"].fillna("none")
    samples["orientation"] = samples["variant"].map(ORIENTATION)
    samples["schedule_label"] = [
        schedule_label(s, c) for s, c in zip(samples["schedule"], samples["chunk"])
    ]

    phases["chunk"] = phases["chunk"].fillna(0).astype(int)
    phases["threads"] = phases["threads"].astype(int)
    phases["run"] = phases["run"].astype(int)
    phases["schedule"] = phases["schedule"].fillna("none")
    phases["orientation"] = phases["variant"].map(ORIENTATION)

    return samples, phases, meta


def summarise(samples: pd.DataFrame) -> pd.DataFrame:
    """Median/p90/etc. of the counting time per configuration."""
    keys = [
        "dataset",
        "variant",
        "orientation",
        "schedule",
        "chunk",
        "schedule_label",
        "threads",
    ]
    grouped = samples.groupby(keys, sort=False)["count_ms"]

    table = grouped.agg(
        n="size",
        median="median",
        mean="mean",
        std="std",
        min="min",
        max="max",
        p10=lambda x: np.percentile(x, 10),
        p90=lambda x: np.percentile(x, 90),
    ).reset_index()
    table["cv"] = table["std"] / table["mean"]

    # Self speed-up: T_1 / T_p of the same variant + schedule.
    ref = table[table["threads"] == 1][
        ["dataset", "variant", "schedule", "chunk", "median"]
    ].rename(columns={"median": "t1_self"})
    table = table.merge(
        ref, on=["dataset", "variant", "schedule", "chunk"], how="left"
    )
    table["speedup_self"] = table["t1_self"] / table["median"]
    table["efficiency_self"] = table["speedup_self"] / table["threads"]

    # Sequential speed-up: T_1 of the matching *sequential* binary / T_p.
    seq = (
        table[table["variant"].isin(SEQ_OF.values())]
        .set_index(["dataset", "variant"])["median"]
        .to_dict()
    )
    table["seq_variant"] = table["variant"].map(SEQ_OF)
    table["t1_seq"] = [
        seq.get((d, v), np.nan)
        for d, v in zip(table["dataset"], table["seq_variant"])
    ]
    table["speedup_seq"] = table["t1_seq"] / table["median"]
    table["efficiency_seq"] = table["speedup_seq"] / table["threads"]

    return table


def structural_table(meta: pd.DataFrame) -> pd.DataFrame:
    """Structural statistics for the three orientations (omp builds only)."""
    wanted = [
        "|V|",
        "|E|",
        "T(G)",
        "d(v) max",
        "d(v) mean",
        "d+(v) max",
        "d+(v) mean",
        "sqrt(2 |E|)",
        "sum d+(v) d(v)",
    ]
    m = meta[meta["variant"].isin(ORIENTATION) & meta["variant"].str.startswith("omp")]
    pivot = (
        m.pivot_table(
            index=["dataset", "variant"], columns="label", values="value", aggfunc="first"
        )
        .reset_index()
    )
    pivot = pivot[["dataset", "variant"] + [c for c in wanted if c in pivot]].copy()
    for col in wanted:
        if col in pivot:
            pivot[col] = pd.to_numeric(pivot[col], errors="coerce")
    pivot["orientation"] = pivot["variant"].map(ORIENTATION)
    pivot = pivot.rename(
        columns={
            "|V|": "vertices",
            "|E|": "edges",
            "T(G)": "triangles",
            "d(v) max": "d_max",
            "d(v) mean": "d_mean",
            "d+(v) max": "dp_max",
            "d+(v) mean": "dp_mean",
            "sqrt(2 |E|)": "sqrt2m",
            "sum d+(v) d(v)": "W",
        }
    )
    # W relative to the ascending orientation.
    base = (
        pivot[pivot["orientation"] == "ascending"]
        .set_index("dataset")["W"]
        .to_dict()
    )
    pivot["W_over_asc"] = pivot.apply(
        lambda r: r["W"] / base[r["dataset"]] if r["dataset"] in base else np.nan,
        axis=1,
    )
    pivot["dp_max_over_d_max"] = pivot["dp_max"] / pivot["d_max"]
    return pivot


def preprocessing_table(
    samples: pd.DataFrame, phases: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Median preprocessing time and median phase times per variant/threads."""
    pre = (
        samples.groupby(["dataset", "variant", "orientation", "threads"])[
            "preprocess_ms"
        ]
        .agg(
            preprocess_median="median",
            preprocess_p90=lambda x: np.percentile(x, 90),
            n="size",
        )
        .reset_index()
    )
    individual = phases[
        ~phases["phase"].isin(["preprocess", "count_triangles"])
    ]
    phase = (
        individual.groupby(
            ["dataset", "variant", "orientation", "threads", "phase"]
        )["ms"]
        .median()
        .reset_index()
    )
    phase["group"] = phase["phase"].map(PHASE_GROUPS)
    return pre, phase


# --------------------------------------------------------------------------
# Figures
# --------------------------------------------------------------------------


def save(fig: plt.Figure, name: str) -> None:
    fig.savefig(OUT / f"{name}.png")
    fig.savefig(OUT / f"{name}.svg")
    plt.close(fig)


def plot_thread_scaling(t: pd.DataFrame) -> None:
    fig, axes = plt.subplots(2, 3, figsize=(11, 7), sharex=True)
    for ax, dataset in zip(axes.ravel(), DATASETS):
        for variant in ["omp-degree", "omp-id", "omp-degree-desc"]:
            orientation = ORIENTATION[variant]
            sub = t[
                (t["dataset"] == dataset)
                & (t["variant"] == variant)
                & (t["schedule"] == "dynamic")
                & (t["chunk"] == 64)
            ].sort_values("threads")
            if sub.empty:
                continue
            ax.plot(
                sub["threads"],
                sub["median"],
                marker=MARKER[orientation],
                color=COLOR[orientation],
                label=orientation,
                lw=1.8,
                ms=5,
            )
            ax.fill_between(
                sub["threads"],
                sub["p10"],
                sub["p90"],
                color=COLOR[orientation],
                alpha=0.15,
                lw=0,
            )
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ax.set_xticks([1, 2, 4, 8, 16])
        ax.set_xticklabels(["1", "2", "4", "8", "16"])
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.yaxis.set_major_locator(LogLocator(base=10))
        style_log_y(ax)
        ax.tick_params(labelbottom=True)
        ax.grid(True, which="both", axis="both", alpha=0.22)
        ax.set_title(SHORT[dataset])
        ax.set_xlabel("threads $p$")
        ax.set_ylabel("count time [ms] (log)")

    handles = [
        Line2D([], [], color=COLOR[o], marker=MARKER[o], label=o)
        for o in ["ascending", "id", "descending"]
    ]
    fig.suptitle(
        "Triangle-counting kernel: median time vs threads (schedule dynamic,64; "
        "band = 10th-90th percentile)",
        y=0.995,
        fontsize=10,
    )
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.95),
        ncol=3,
        frameon=False,
        title="edge orientation",
    )
    fig.tight_layout(rect=(0, 0, 1, 0.89))
    save(fig, "fig_thread_scaling")


def plot_speedup(t: pd.DataFrame) -> None:
    fig, axes = plt.subplots(2, 3, figsize=(11, 6.6), sharex=True, sharey=True)
    for ax, dataset in zip(axes.ravel(), DATASETS):
        threads = np.array([1, 2, 4, 8, 16])
        ax.plot(threads, threads, "k--", lw=1, label="ideal")
        for variant in ["omp-degree", "omp-id", "omp-degree-desc"]:
            orientation = ORIENTATION[variant]
            sub = t[
                (t["dataset"] == dataset)
                & (t["variant"] == variant)
                & (t["schedule"] == "dynamic")
                & (t["chunk"] == 64)
            ].sort_values("threads")
            if sub.empty:
                continue
            ax.plot(
                sub["threads"],
                sub["speedup_self"],
                marker=MARKER[orientation],
                color=COLOR[orientation],
                label=orientation,
                lw=1.8,
                ms=5,
            )
        ax.set_xscale("log", base=2)
        ax.set_xticks(threads)
        ax.set_xticklabels([str(p) for p in threads])
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_ylim(0, 17)
        ax.tick_params(labelbottom=True)
        ax.grid(True, which="both", alpha=0.22)
        ax.set_title(SHORT[dataset])
        ax.set_xlabel("threads $p$")
        ax.set_ylabel("$T_1/T_p$ (same variant)")
    handles = [
        Line2D([], [], color=COLOR[o], marker=MARKER[o], label=o)
        for o in ["ascending", "id", "descending"]
    ] + [Line2D([], [], color="k", ls="--", label="ideal")]
    fig.suptitle(
        "Strong scaling of the counting kernel (dynamic,64; $T_1$ = same variant at $p=1$)",
        y=0.995,
        fontsize=10,
    )
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.95),
        ncol=4,
        frameon=False,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.89))
    save(fig, "fig_speedup")


def plot_efficiency(t: pd.DataFrame) -> None:
    fig, axes = plt.subplots(2, 3, figsize=(11, 6.6), sharex=True, sharey=True)
    for ax, dataset in zip(axes.ravel(), DATASETS):
        threads = np.array([1, 2, 4, 8, 16])
        ax.axhline(1.0, color="k", ls="--", lw=1, label="ideal")
        for variant in ["omp-degree", "omp-id", "omp-degree-desc"]:
            orientation = ORIENTATION[variant]
            sub = t[
                (t["dataset"] == dataset)
                & (t["variant"] == variant)
                & (t["schedule"] == "dynamic")
                & (t["chunk"] == 64)
            ].sort_values("threads")
            if sub.empty:
                continue
            ax.plot(
                sub["threads"],
                sub["efficiency_self"],
                marker=MARKER[orientation],
                color=COLOR[orientation],
                label=orientation,
                lw=1.8,
                ms=5,
            )
        ax.set_xscale("log", base=2)
        ax.set_xticks(threads)
        ax.set_xticklabels([str(p) for p in threads])
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_ylim(0, 1.15)
        ax.tick_params(labelbottom=True)
        ax.grid(True, which="both", alpha=0.22)
        ax.set_title(SHORT[dataset])
        ax.set_xlabel("threads $p$")
        ax.set_ylabel("efficiency $S_p/p$")
    handles = [
        Line2D([], [], color=COLOR[o], marker=MARKER[o], label=o)
        for o in ["ascending", "id", "descending"]
    ] + [Line2D([], [], color="k", ls="--", label="ideal")]
    fig.suptitle(
        "Parallel efficiency of the counting kernel (dynamic,64; $T_1$ = same variant at $p=1$)",
        y=0.995,
        fontsize=10,
    )
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.95),
        ncol=4,
        frameon=False,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.89))
    save(fig, "fig_efficiency")


def plot_schedule_chunk(t: pd.DataFrame) -> None:
    fig, axes = plt.subplots(2, 3, figsize=(11, 7), sharex=True)
    for ax, dataset in zip(axes.ravel(), DATASETS):
        sub = t[
            (t["dataset"] == dataset)
            & (t["variant"] == "omp-degree")
            & (t["threads"] == 16)
        ]
        if sub.empty:
            continue
        dyn = sub[(sub["schedule"] == "dynamic") & (sub["chunk"] > 0)].sort_values(
            "chunk"
        )
        sta = sub[(sub["schedule"] == "static") & (sub["chunk"] > 0)].sort_values(
            "chunk"
        )
        gui = sub[(sub["schedule"] == "guided") & (sub["chunk"] > 0)].sort_values(
            "chunk"
        )
        sta0 = sub[(sub["schedule"] == "static") & (sub["chunk"] == 0)]

        if not dyn.empty:
            ax.plot(
                dyn["chunk"],
                dyn["median"],
                marker="o",
                color="#2b6cb0",
                label="dynamic",
                lw=1.8,
                ms=5,
            )
            ax.fill_between(
                dyn["chunk"],
                dyn["p10"],
                dyn["p90"],
                color="#2b6cb0",
                alpha=0.15,
                lw=0,
            )
        if not sta.empty:
            ax.plot(
                sta["chunk"],
                sta["median"],
                marker="s",
                color="#1b7f4b",
                label="static",
                lw=1.8,
                ms=5,
            )
        if not gui.empty:
            ax.scatter(
                gui["chunk"],
                gui["median"],
                marker="D",
                color="#c2410c",
                label="guided,64",
                zorder=5,
                s=34,
            )
        if not sta0.empty:
            ax.axhline(
                sta0["median"].iloc[0],
                color="#1b7f4b",
                ls="--",
                lw=1.3,
                label="static (default split)",
            )
        best = sub.loc[sub["median"].idxmin()]
        best_x = best["chunk"] if best["chunk"] > 0 else 1.0
        ax.scatter(
            [best_x],
            [best["median"]],
            marker="*",
            s=140,
            color="#111111",
            zorder=6,
            label="_nolegend_",
        )
        ax.annotate(
            f"best: {best['schedule_label']}",
            (best_x, best["median"]),
            xytext=(8, 6),
            textcoords="offset points",
            fontsize=6.5,
            fontweight="bold",
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=0.6),
        )
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ax.set_xticks([1, 8, 64, 512, 4096])
        ax.set_xticklabels(["1", "8", "64", "512", "4096"], rotation=0)
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.yaxis.set_major_locator(LogLocator(base=10))
        style_log_y(ax)
        ax.tick_params(labelbottom=True)
        ax.grid(True, which="both", alpha=0.22)
        ax.set_title(SHORT[dataset])
        ax.set_xlabel("chunk size (rows)")
        ax.set_ylabel("count time [ms] (log)")

    handles, labels = [], []
    for ax in axes.ravel():
        for h, l in zip(*ax.get_legend_handles_labels()):
            if l not in labels and not l.startswith("_"):
                handles.append(h)
                labels.append(l)
    handles.append(
        Line2D([], [], marker="*", color="#111111", ls="None", ms=10)
    )
    labels.append("best configuration")
    fig.suptitle(
        "OpenMP schedule and chunk size at $p=16$ (ascending orientation; median, "
        "band = 10th-90th percentile)",
        y=0.995,
        fontsize=10,
    )
    fig.legend(
        handles=handles,
        labels=labels,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.95),
        ncol=5,
        frameon=False,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.89))
    save(fig, "fig_schedule_chunk")


def plot_schedule_heatmap(t: pd.DataFrame) -> None:
    sub = t[
        (t["variant"] == "omp-degree")
        & (t["threads"] == 16)
        & t["dataset"].isin(DATASETS)
    ].copy()
    if sub.empty:
        return

    row_order = [
        "static",
        "static:1",
        "static:64",
        "static:4096",
        "dynamic:1",
        "dynamic:8",
        "dynamic:64",
        "dynamic:512",
        "dynamic:4096",
        "guided:64",
    ]
    sub = sub[sub["schedule_label"].isin(row_order)]
    matrix = sub.pivot(index="schedule_label", columns="dataset", values="median")
    matrix = matrix.reindex(index=[r for r in row_order if r in matrix.index])
    matrix = matrix.reindex(columns=[d for d in DATASETS if d in matrix.columns])

    base = matrix.loc["static"] if "static" in matrix.index else matrix.iloc[0]
    ratio = matrix.divide(base, axis=1)
    log2r = np.log2(ratio)

    vmax = max(1.0, float(np.nanmax(log2r.values)))
    vmin = min(-4.0, float(np.nanmin(log2r.values)))
    norm = matplotlib.colors.TwoSlopeNorm(vmin=vmin, vcenter=0.0, vmax=vmax)

    fig, ax = plt.subplots(figsize=(9.2, 4.4))
    im = ax.imshow(
        log2r.values,
        cmap="RdYlGn_r",
        norm=norm,
        aspect="auto",
        interpolation="nearest",
    )
    ax.set_xticks(np.arange(len(matrix.columns)))
    ax.set_xticklabels([SHORT[d] for d in matrix.columns], rotation=25, ha="right")
    ax.set_yticks(np.arange(len(matrix.index)))
    ax.set_yticklabels(
        ["static (default)" if x == "static" else x for x in matrix.index]
    )
    ax.set_title(
        "Count time relative to static (default split) at p=16 - "
        "green is faster, red is slower"
    )
    ax.set_xlabel("dataset")
    ax.set_ylabel("schedule")

    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            r = ratio.values[i, j]
            if np.isnan(r):
                continue
            text = f"{r:.2f}x" if r >= 0.1 else f"{r:.3f}x"
            color = "white" if abs(log2r.values[i, j]) > 1.8 else "black"
            ax.text(j, i, text, ha="center", va="center", fontsize=6.8, color=color)

    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label(r"$\log_2(\mathrm{time}/\mathrm{static})$")
    fig.tight_layout()
    save(fig, "fig_schedule_heatmap")


def plot_orientation(t: pd.DataFrame) -> None:
    variants = ["omp-degree", "omp-id", "omp-degree-desc"]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
    width = 0.26
    x = np.arange(len(DATASETS))
    for ax, threads in zip(axes, [1, 16]):
        for k, variant in enumerate(variants):
            orientation = ORIENTATION[variant]
            med = []
            lo = []
            hi = []
            for dataset in DATASETS:
                row = t[
                    (t["dataset"] == dataset)
                    & (t["variant"] == variant)
                    & (t["schedule"] == "dynamic")
                    & (t["chunk"] == 64)
                    & (t["threads"] == threads)
                ]
                if row.empty:
                    med.append(np.nan)
                    lo.append(np.nan)
                    hi.append(np.nan)
                else:
                    r = row.iloc[0]
                    med.append(r["median"])
                    lo.append(r["median"] - r["p10"])
                    hi.append(r["p90"] - r["median"])
            ax.bar(
                x + (k - 1) * width,
                med,
                width,
                color=COLOR[orientation],
                label=orientation,
                yerr=[lo, hi],
                capsize=2,
                error_kw={"elinewidth": 0.8, "alpha": 0.7},
            )
        ax.set_yscale("log")
        ax.set_xticks(x)
        ax.set_xticklabels([SHORT[d] for d in DATASETS], rotation=25, ha="right")
        ax.set_ylabel("count time [ms] (log)")
        ax.set_title(f"$p = {threads}$")
        ax.grid(True, which="both", axis="y", alpha=0.22)
        ax.set_axisbelow(True)
    axes[0].legend(frameon=False, loc="upper left")
    fig.suptitle(
        "Orientation matters: id / ascending / descending degree (schedule dynamic,64; "
        "bars = median, whiskers = 10th-90th percentile)",
        y=1.02,
        fontsize=10,
    )
    fig.tight_layout()
    save(fig, "fig_orientation")


def plot_cost_model(t: pd.DataFrame, struct: pd.DataFrame) -> dict[str, float]:
    points = []
    for dataset in DATASETS:
        for variant in ["omp-degree", "omp-id", "omp-degree-desc"]:
            orientation = ORIENTATION[variant]
            row = t[
                (t["dataset"] == dataset)
                & (t["variant"] == variant)
                & (t["schedule"] == "dynamic")
                & (t["chunk"] == 64)
                & (t["threads"] == 1)
            ]
            srow = struct[
                (struct["dataset"] == dataset) & (struct["variant"] == variant)
            ]
            if row.empty or srow.empty:
                continue
            points.append(
                {
                    "dataset": dataset,
                    "orientation": orientation,
                    "W": srow["W"].iloc[0],
                    "median": row["median"].iloc[0],
                }
            )
    df = pd.DataFrame(points).dropna()
    x = np.log10(df["W"].values)
    y = np.log10(df["median"].values)
    slope, intercept = np.polyfit(x, y, 1)
    yhat = slope * x + intercept
    ss_res = np.sum((y - yhat) ** 2)
    ss_tot = np.sum((y - y.mean()) ** 2)
    r2 = 1 - ss_res / ss_tot
    ns_per_step = df["median"] * 1e6 / df["W"]

    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    for orientation in ["ascending", "id", "descending"]:
        sub = df[df["orientation"] == orientation]
        ax.scatter(
            sub["W"],
            sub["median"],
            color=COLOR[orientation],
            marker=MARKER[orientation],
            s=42,
            label=orientation,
            zorder=3,
        )
    # Label only the ascending points: the id/descending points are visibly
    # clustered and would otherwise overprint each other.
    for _, row in df[df["orientation"] == "ascending"].iterrows():
        ax.annotate(
            SHORT[row["dataset"]],
            (row["W"], row["median"]),
            xytext=(5, 4),
            textcoords="offset points",
            fontsize=7,
            alpha=0.95,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.65, pad=0.4),
        )
    xs = np.logspace(x.min(), x.max(), 100)
    ax.plot(
        xs,
        10**intercept * xs**slope,
        color="k",
        ls="--",
        lw=1.2,
        label=f"fit: $t \\propto W^{{{slope:.2f}}}$, $R^2={r2:.3f}$",
    )
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("predicted merge steps $W=\\sum_v d^+(v)\\,d(v)$")
    ax.set_ylabel("median count time at $p=1$ [ms] (log)")
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(frameon=False)
    ax.set_title("Cost model: measured time vs predicted merge steps (dynamic,64)")
    fig.tight_layout()
    save(fig, "fig_cost_model")

    return {
        "slope": float(slope),
        "intercept": float(intercept),
        "r2": float(r2),
        "ns_per_merge_step_median": float(ns_per_step.median()),
        "ns_per_merge_step_p10": float(ns_per_step.quantile(0.10)),
        "ns_per_merge_step_p90": float(ns_per_step.quantile(0.90)),
        "n_points": int(len(df)),
    }


def plot_preprocessing_time(t: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(9.2, 4.4))
    x = np.arange(len(DATASETS))
    width = 0.2
    series = [
        ("preprocess", 1, "preprocess, $p=1$", "#4a5568"),
        ("preprocess", 16, "preprocess, $p=16$", "#a0aec0"),
        ("count", 1, "count, $p=1$", "#c2410c"),
        ("count", 16, "count, $p=16$", "#f6ad55"),
    ]
    for k, (kind, threads, label, color) in enumerate(series):
        values = []
        for dataset in DATASETS:
            row = t[
                (t["dataset"] == dataset)
                & (t["variant"] == "omp-degree")
                & (t["schedule"] == "dynamic")
                & (t["chunk"] == 64)
                & (t["threads"] == threads)
            ]
            if row.empty:
                values.append(np.nan)
                continue
            values.append(
                row["median"].iloc[0]
                if kind == "count"
                else row["preprocess_median"].iloc[0]
            )
        ax.bar(x + (k - 1.5) * width, values, width, color=color, label=label)
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels([SHORT[d] for d in DATASETS], rotation=25, ha="right")
    ax.set_ylabel("time [ms] (log)")
    ax.grid(True, which="both", axis="y", alpha=0.22)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, ncol=2)
    ax.set_title(
        "Preprocessing dominates the counting kernel (ascending, dynamic,64; median)"
    )
    fig.tight_layout()
    save(fig, "fig_preprocess_time")


def plot_preprocessing_phases(phase: pd.DataFrame) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True)
    colors = {
        "parse": "#4a5568",
        "sort/dedup": "#2b6cb0",
        "dense remap": "#805ad5",
        "degree orient": "#1b7f4b",
        "CSR": "#c2410c",
    }
    for ax, threads in zip(axes, [1, 16]):
        sub = phase[
            (phase["variant"] == "omp-degree") & (phase["threads"] == threads)
        ]
        table = (
            sub.groupby(["dataset", "group"])["ms"].sum().unstack(fill_value=0.0)
        )
        table = table.reindex(index=DATASETS)
        for g in PHASE_ORDER:
            if g not in table:
                table[g] = 0.0
        table = table[PHASE_ORDER]
        shares = table.div(table.sum(axis=1), axis=0)
        left = np.zeros(len(table))
        y = np.arange(len(table))
        for g in PHASE_ORDER:
            vals = shares[g].values
            ax.barh(y, vals, left=left, color=colors[g], label=g, height=0.7)
            for yi, (l, v) in enumerate(zip(left, vals)):
                if v >= 0.08:
                    ax.text(
                        l + v / 2,
                        yi,
                        f"{100 * v:.0f}%",
                        ha="center",
                        va="center",
                        fontsize=7,
                        color="white",
                    )
            left += vals
        ax.set_yticks(y)
        ax.set_yticklabels([SHORT[d] for d in table.index])
        ax.set_xlim(0, 1)
        ax.set_xlabel("share of preprocessing time")
        ax.set_title(f"$p = {threads}$")
        ax.grid(True, axis="x", alpha=0.2)
        ax.set_axisbelow(True)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.suptitle(
        "Where the preprocessing time goes (ascending orientation): parsing, "
        "the two sorts and the dense remap dominate",
        y=0.995,
        fontsize=10,
    )
    fig.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.95),
        ncol=5,
        frameon=False,
        title="phase group",
    )
    fig.tight_layout(rect=(0, 0, 1, 0.88))
    save(fig, "fig_preprocess_phases")


def plot_breakeven(be: pd.DataFrame) -> None:
    if be.empty:
        return
    fig, ax = plt.subplots(figsize=(8.6, 4.2))
    x = np.arange(len(DATASETS))
    width = 0.36
    for k, threads in enumerate([1, 16]):
        sub = be[be["threads"] == threads].set_index("dataset").reindex(DATASETS)
        vals = []
        annotations = []
        for dataset in DATASETS:
            if dataset not in sub.index:
                vals.append(np.nan)
                annotations.append("")
                continue
            extra = sub.loc[dataset, "extra_preprocess_ms"]
            if pd.notna(extra) and extra <= 0:
                vals.append(0.02)
                annotations.append("free")
                continue
            r = sub.loc[dataset, "break_even_runs"]
            if pd.isna(r):
                vals.append(np.nan)
                annotations.append("")
                continue
            vals.append(r)
            annotations.append(f"{r:.2f}")
        bars = ax.bar(
            x + (k - 0.5) * width,
            vals,
            width,
            label=f"$p={threads}$",
            color=["#2b6cb0", "#1b7f4b"][k],
        )
        for bar, ann, v in zip(bars, annotations, vals):
            if not np.isnan(v):
                ax.text(
                    bar.get_x() + bar.get_width() / 2,
                    v * 1.12,
                    ann,
                    ha="center",
                    va="bottom",
                    fontsize=6.5,
                    rotation=0,
                )
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels([SHORT[d] for d in DATASETS], rotation=25, ha="right")
    ax.set_ylabel("break-even counting runs (log)")
    ax.axhline(1, color="k", ls="--", lw=1, label="break-even = 1")
    ax.grid(True, which="both", axis="y", alpha=0.22)
    ax.set_axisbelow(True)
    ax.legend(frameon=False)
    ax.set_title(
        "Break-even of the degree orientation: extra preprocessing / counting time "
        "saved per run"
    )
    fig.tight_layout()
    save(fig, "fig_breakeven")


def plot_schedule_scaling(t: pd.DataFrame) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.9), sharey=False)
    for ax, dataset in zip(axes, ["wiki-Talk.txt", "com-dblp.ungraph.txt"]):
        for label, schedule, chunk, color, ls in [
            ("static (default split)", "static", 0, "#1b7f4b", "--"),
            ("static:64", "static", 64, "#1b7f4b", "-"),
            ("dynamic:64", "dynamic", 64, "#2b6cb0", "-"),
            ("guided:64", "guided", 64, "#c2410c", "-"),
        ]:
            sub = t[
                (t["dataset"] == dataset)
                & (t["variant"] == "omp-degree")
                & (t["schedule"] == schedule)
                & (t["chunk"] == chunk)
            ].sort_values("threads")
            if sub.empty:
                continue
            ax.plot(
                sub["threads"],
                sub["median"],
                marker="o" if "dynamic" in label else ("s" if "static" in label else "D"),
                color=color,
                ls=ls,
                lw=1.6,
                ms=4.5,
                label=label,
            )
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ax.set_xticks([1, 2, 4, 8, 16])
        ax.set_xticklabels(["1", "2", "4", "8", "16"])
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.yaxis.set_major_locator(LogLocator(base=10))
        style_log_y(ax)
        ax.grid(True, which="both", alpha=0.22)
        ax.set_xlabel("threads $p$")
        ax.set_ylabel("count time [ms] (log)")
        ax.set_title(SHORT[dataset])
    axes[0].legend(frameon=False, fontsize=7)
    fig.suptitle(
        "Why the schedule matters on skewed graphs: static vs dynamic vs guided",
        y=1.02,
        fontsize=10,
    )
    fig.tight_layout()
    save(fig, "fig_schedule_scaling")


# --------------------------------------------------------------------------
# Tables
# --------------------------------------------------------------------------


def write_tables(
    t: pd.DataFrame,
    struct: pd.DataFrame,
    pre: pd.DataFrame,
    phase: pd.DataFrame,
    schedule: pd.DataFrame,
    be: pd.DataFrame,
) -> None:
    t.to_csv(OUT / "timings.csv", index=False)
    struct.to_csv(OUT / "structural.csv", index=False)
    pre.to_csv(OUT / "preprocessing.csv", index=False)
    phase.to_csv(OUT / "preprocessing_phases.csv", index=False)
    schedule.to_csv(OUT / "schedule_p16.csv", index=False)
    be.to_csv(OUT / "breakeven.csv", index=False)


def _value(t: pd.DataFrame, dataset: str, variant: str, threads: int) -> float:
    r = t[
        (t["dataset"] == dataset)
        & (t["variant"] == variant)
        & (t["schedule"] == "dynamic")
        & (t["chunk"] == 64)
        & (t["threads"] == threads)
    ]
    return float(r["median"].iloc[0]) if not r.empty else float("nan")


def consistency_checks(
    samples: pd.DataFrame, meta: pd.DataFrame, t: pd.DataFrame
) -> dict:
    triangles_consistent = True
    for _, g in samples.groupby("dataset"):
        if g["triangles"].nunique() != 1:
            triangles_consistent = False

    meta_threads = meta[meta["label"] == "threads"].copy()
    meta_threads["value"] = pd.to_numeric(meta_threads["value"], errors="coerce")
    threads_consistent = bool(
        (meta_threads["value"] == meta_threads["threads"]).all()
    )

    present = set(zip(samples["dataset"], samples["variant"]))
    missing = []
    for dataset in DATASETS:
        for variant in [
            "omp-degree",
            "omp-id",
            "omp-degree-desc",
            "seq-degree",
            "seq-id",
            "seq-degree-desc",
        ]:
            if (dataset, variant) not in present:
                missing.append(f"{SHORT[dataset]}/{variant}")

    runs = samples.groupby(
        ["dataset", "variant", "schedule", "chunk", "threads"]
    ).size()
    return {
        "n_configurations": int(len(t)),
        "n_runs": int(len(samples)),
        "runs_min": int(runs.min()),
        "runs_max": int(runs.max()),
        "triangles_consistent": bool(triangles_consistent),
        "threads_consistent": threads_consistent,
        "missing_combos": missing,
    }


def main() -> None:
    samples, phases, meta = load_data()
    t = summarise(samples)
    struct = structural_table(meta)
    pre, phase = preprocessing_table(samples, phases)

    # Attach the per-run preprocessing median to the counting table as well.
    t = t.merge(
        pre[["dataset", "variant", "threads", "preprocess_median"]],
        on=["dataset", "variant", "threads"],
        how="left",
    )

    # Schedule grid at p = 16 (ascending only; that is what run.sh sweeps).
    schedule = t[
        (t["variant"] == "omp-degree") & (t["threads"] == 16)
    ].copy()
    schedule = schedule[
        [
            "dataset",
            "schedule",
            "chunk",
            "schedule_label",
            "n",
            "median",
            "p10",
            "p90",
            "min",
            "max",
        ]
    ].sort_values(["dataset", "median"])

    # Break-even of the degree orientation vs the id orientation.
    be_rows = []
    for dataset in DATASETS:
        for threads in [1, 16]:
            pre_deg = pre[
                (pre["dataset"] == dataset)
                & (pre["variant"] == "omp-degree")
                & (pre["threads"] == threads)
            ]["preprocess_median"]
            pre_id = pre[
                (pre["dataset"] == dataset)
                & (pre["variant"] == "omp-id")
                & (pre["threads"] == threads)
            ]["preprocess_median"]
            count_deg = _value(t, dataset, "omp-degree", threads)
            count_id = _value(t, dataset, "omp-id", threads)
            if pre_deg.empty or pre_id.empty or np.isnan(count_id):
                continue
            extra = float(pre_deg.iloc[0]) - float(pre_id.iloc[0])
            saved = float(count_id) - float(count_deg)
            be_rows.append(
                {
                    "dataset": dataset,
                    "threads": threads,
                    "preprocess_degree_ms": float(pre_deg.iloc[0]),
                    "preprocess_id_ms": float(pre_id.iloc[0]),
                    "count_degree_ms": float(count_deg),
                    "count_id_ms": float(count_id),
                    "extra_preprocess_ms": extra,
                    "saved_count_ms": saved,
                    "break_even_runs": (
                        extra / saved
                        if saved > 0 and extra > 0
                        else float("nan")
                    ),
                }
            )
    be = pd.DataFrame(be_rows)

    write_tables(t, struct, pre, phase, schedule, be)

    plot_thread_scaling(t)
    plot_speedup(t)
    plot_efficiency(t)
    plot_schedule_chunk(t)
    plot_schedule_heatmap(t)
    plot_orientation(t)
    plot_cost_model(t, struct)
    plot_preprocessing_time(t)
    plot_preprocessing_phases(phase)
    plot_breakeven(be)
    plot_schedule_scaling(t)

    # Phase-group medians across graphs: convenient for the report's phase table.
    phase_med = (
        phase[phase["variant"] == "omp-degree"]
        .groupby(["threads", "group"])["ms"]
        .median()
        .unstack(fill_value=np.nan)
    )
    phase_med = phase_med.reindex(
        columns=[g for g in PHASE_ORDER if g in phase_med]
    )
    phase_med.to_csv(OUT / "preprocessing_phase_summary.csv")

    consistency = consistency_checks(samples, meta, t)
    if not consistency["triangles_consistent"]:
        raise SystemExit("ERROR: triangle counts differ across runs")
    if not consistency["threads_consistent"]:
        raise SystemExit("ERROR: STAT,threads disagrees with the configuration")

    print(
        f"integrity: {consistency['n_configurations']} configurations, "
        f"{consistency['n_runs']} runs, "
        f"{consistency['runs_min']}-{consistency['runs_max']} runs/configuration, "
        f"triangles consistent, threads consistent"
    )

    scaling = []
    for p in [1, 2, 4, 8, 16]:
        sub = t[
            (t["variant"] == "omp-degree")
            & (t["schedule"] == "dynamic")
            & (t["chunk"] == 64)
            & (t["threads"] == p)
        ]
        if sub.empty:
            continue
        speedup = float(np.mean(sub["speedup_seq"].dropna().values))
        scaling.append((p, speedup, speedup / p))
    print("\nascending, dynamic:64 (arithmetic mean over the six graphs)")
    print("  p   speedup   efficiency")
    for p, speedup, efficiency in scaling:
        print(f"  {p:2d}   {speedup:7.2f}   {efficiency:10.2f}")

    print("\norientation at p=16, dynamic:64 (median ms)")
    header = f"  {'graph':12s} {'ascending':>10s} {'id':>10s} {'descending':>11s}"
    print(header)
    for dataset in DATASETS:
        vals = [
            _value(t, dataset, variant, 16)
            for variant in ["omp-degree", "omp-id", "omp-degree-desc"]
        ]
        print(
            f"  {SHORT[dataset]:12s} {vals[0]:10.2f} {vals[1]:10.2f} "
            f"{vals[2]:11.2f}"
        )

    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
