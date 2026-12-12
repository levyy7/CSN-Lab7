"""Plot the SIS simulation results

Run from the repository root:

    uv run src/python/plot_sis.py [DATA_DIR] [--out DIR] [--beta BETA]

Produces:
  threshold.png                      prevalence vs beta/gamma, with the
                                     predicted thresholds 1/lambda1 (dashed)
  prevalence_over_time_beta<B>.png   prevalence over time for one beta, median
                                     and 10-90% band over runs
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
MODELS = ["er", "ws", "ba"]
LABELS = {"er": "ER", "ws": "WS", "ba": "BA"}


def read_all(data_dir: Path, suffix: str) -> pd.DataFrame:
    files = sorted(data_dir.glob(f"g*_b*_{suffix}.csv"))
    if not files:
        raise SystemExit(f"No *_{suffix}.csv files in {data_dir}")
    return pd.concat((pd.read_csv(f) for f in files), ignore_index=True)


def plot_threshold(summary: pd.DataFrame, out: Path) -> None:
    summary = summary.assign(ratio=summary["beta"] / summary["gamma"])
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for model in MODELS:
        s = summary[summary.model == model]
        if s.empty:
            continue
        g = s.groupby("ratio")["prevalence"].agg(["mean", "std"])
        line = ax.errorbar(
            g.index,
            g["mean"],
            yerr=g["std"],
            marker="o",
            ms=3,
            capsize=2,
            label=LABELS[model],
        )
        color = line.lines[0].get_color()
        ax.axvline(1 / s["lambda1"].mean(), ls="--", lw=1, color=color)

    ax.set_xlabel(r"$\beta / \gamma$")
    ax.set_ylabel("fracton infected I/N (steady state)")
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(out / "threshold.png", dpi=150)
    plt.close(fig)


def plot_timeseries(data_dir: Path, beta: float, out: Path) -> None:
    files = list(data_dir.glob(f"*_b{beta:.3f}_series.csv"))
    if not files:
        raise SystemExit(f"No series file for beta={beta:.3f} in {data_dir}")
    s = pd.read_csv(files[0])
    s["prevalence"] = s["I"] / s["N"]

    fig, ax = plt.subplots(figsize=(7, 4.5))
    for model in MODELS:
        g = s[s.model == model].groupby("t")["prevalence"]
        (line,) = ax.plot(g.median().index, g.median(), label=LABELS[model])
        ax.fill_between(
            g.median().index,
            g.quantile(0.1),
            g.quantile(0.9),
            color=line.get_color(),
            alpha=0.2,
        )

    ax.set_xlabel("time step t")
    ax.set_ylabel("fraction infected I/N")
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(out / f"prevalence_over_time_beta{beta:.3f}.png", dpi=150)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument(
        "data_dir", nargs="?", type=Path, default=REPO / "results" / "sis"
    )
    parser.add_argument("--out", type=Path, default=REPO / "plots")
    parser.add_argument(
        "--beta", type=float, default=0.05, help="beta value for the time-series plot"
    )
    args = parser.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    plot_threshold(read_all(args.data_dir, "summary"), args.out)
    plot_timeseries(args.data_dir, args.beta, args.out)
    print(f"Plots written to {args.out}")


if __name__ == "__main__":
    main()
