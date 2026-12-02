import sys
from pathlib import Path

import matplotlib.pyplot as plt


def read_intervals(path):
    tokens = Path(path).read_text().split()
    n, k = int(tokens[0]), int(tokens[1])
    values = list(map(int, tokens[2:2 + 3 * n]))
    intervals = [tuple(values[i:i + 3]) for i in range(0, len(values), 3)]
    return k, intervals

# greedy assignment of intervals to rows, minimizing the number of rows used
def assign_rows(intervals):
    row_end = []  # last endpoint in each row
    placed = []
    for l, r, w in sorted(intervals):
        for row, end in enumerate(row_end):
            if end < l:
                row_end[row] = r
                break
        else:
            row = len(row_end)
            row_end.append(r)
        placed.append((row, l, r, w))
    return placed


def plot_intervals(intervals, k):
    placed = assign_rows(intervals)
    num_rows = max((row for row, *_ in placed), default=-1) + 1
    fig, ax = plt.subplots(figsize=(10, 0.6 * num_rows + 1.5))

    for row, l, r, w in placed:
        ax.barh(row, r - l, left=l, height=0.5, color="tab:blue", alpha=0.7)
        ax.text((l + r) / 2, row, f"{w}", ha="center", va="center")

    ax.set_yticks([])
    ax.set_xlabel("position")
    ax.set_title(f"{len(intervals)} intervals in {num_rows} rows, k = {k}")
    ax.grid(axis="x", linestyle=":", alpha=0.5)
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    path = sys.argv[1] if len(sys.argv) > 1 else Path(__file__).with_name("sample.in")
    k, intervals = read_intervals(path)
    plot_intervals(intervals, k)
