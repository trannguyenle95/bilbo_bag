#!/usr/bin/env python3
"""Read the curves of Fig. 5-8 of the paper from the vector figures of its arXiv source.

Usage (needs poppler's pdftocairo):
    curl -L https://arxiv.org/e-print/2403.12685v1 | tar -xz -C <new empty folder>
    python3 extract_paper_curves.py <that folder>/figures_tex paper_curves.csv

Every panel is a Matplotlib axis with y from 0 to 1.2 and x from 0 to the largest
number of actions, so the corners of the axis rectangle give the scale. Each row of
the output is one curve at one action: the mean line and the two edges of the band
of one standard deviation.
"""
import csv
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from defusedxml import ElementTree

SVG = "{http://www.w3.org/2000/svg}"
HREF = "{http://www.w3.org/1999/xlink}href"
COLOURS = {(31, 119, 180): "blue", (44, 160, 44): "green", (255, 127, 14): "orange"}
FLIP = {"blue": "tau_DMP", "green": "TC_DMP", "orange": "Opt_DMP"}
FIGURES = [
    # file, columns of metrics, rows, name of each colour, largest number of actions
    ("results_flip_Easy_Hard_ABC", ["Easy", "Hard"], ["A", "B", "C"], "flip", FLIP, 10),
    ("results_refine_Hard_A", ["Hard"], ["A"], "refine", {"orange": "none"}, 20),
    ("results_full_pipeline_Hard_ABC", ["Hard"], ["A", "B", "C"], "full_pipeline",
     {"orange": "Opt_DMP", "blue": "flip_only_Opt_DMP"}, 20),
    ("results_full_pipeline_Hard_DE", ["Hard"], ["D", "E"], "full_pipeline",
     {"orange": "Opt_DMP"}, 20),
]


def compose(m, n):
    a, b, c, d, e, f = m
    g, h, i, j, k, l_ = n
    return (a * g + c * h, b * g + d * h, a * i + c * j, b * i + d * j,
            a * k + c * l_ + e, b * k + d * l_ + f)


def matrix(node):
    text = node.get("transform")
    if not text:
        return (1, 0, 0, 1, 0, 0)
    return tuple(float(v) for v in re.findall(r"-?[\d.]+(?:e-?\d+)?", text)[:6])


def rgb(text):
    values = re.findall(r"([\d.]+)%", text or "")
    return tuple(round(float(v) * 2.55) for v in values) if len(values) == 3 else None


def paths(root):
    ids = {n.get("id"): n for n in root.iter() if n.get("id")}
    found = []

    def walk(node, m):
        if node.tag in (SVG + "defs", SVG + "clipPath", SVG + "mask"):
            return
        m = compose(m, matrix(node))
        if node.tag == SVG + "use":
            walk(ids[node.get(HREF)[1:]], m)
            return
        if node.tag == SVG + "path":
            xy = [float(v) for v in re.findall(r"-?\d+\.?\d*", node.get("d"))]
            points = [(m[0] * x + m[2] * y + m[4], m[1] * x + m[3] * y + m[5])
                      for x, y in zip(xy[::2], xy[1::2])]
            found.append((node, points))
        for child in node:
            walk(child, m)

    walk(root, (1, 0, 0, 1, 0, 0))
    return found


def interpolate(points, x):
    """Value of a polyline at x (Matplotlib leaves out points on a straight line)."""
    for (x0, y0), (x1, y1) in zip(points, points[1:]):
        if min(x0, x1) - 1e-6 <= x <= max(x0, x1) + 1e-6 and x0 != x1:
            return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
    near = min(points, key=lambda p: abs(p[0] - x))
    return near[1]


def read_figure(pdf, states, bags, mode, names, actions):
    with tempfile.TemporaryDirectory() as folder:
        svg = Path(folder) / "figure.svg"
        subprocess.run(["pdftocairo", "-svg", str(pdf), str(svg)], check=True)
        items = paths(ElementTree.parse(svg).getroot())
    axes = set()
    for node, points in items:
        if rgb(node.get("fill")) == (255, 255, 255) and node.get("stroke") is None:
            xs, ys = [p[0] for p in points], [p[1] for p in points]
            if 50 < max(xs) - min(xs) < 300 and 50 < max(ys) - min(ys) < 300:
                axes.add((min(xs), max(xs), min(ys), max(ys)))
    axes = sorted(axes)
    if len(axes) != 3 * len(states) * len(bags):
        raise SystemExit(f"{pdf}: {len(axes)} panels found")
    tops = sorted({round(a[2]) for a in axes})
    lefts = sorted({round(a[0]) for a in axes})
    if len(tops) != len(bags) or len(lefts) != 3 * len(states):
        raise SystemExit(f"{pdf}: panels are not on a grid")
    rows = {}
    for node, points in items:
        colour = COLOURS.get(rgb(node.get("stroke")))
        if colour is None or len(points) < 3:
            continue
        band = float(node.get("stroke-opacity", 1)) < 0.9
        cx = sum(p[0] for p in points) / len(points)
        cy = sum(p[1] for p in points) / len(points)
        for x0, x1, y0, y1 in axes:
            if not (x0 <= cx <= x1 and y0 - 30 <= cy <= y1 + 30):
                continue
            column = lefts.index(round(x0))
            metric = "AVE"[column % 3]
            state = states[column // 3]
            bag = bags[tops.index(round(y0))]
            last = 10 if names[colour] == "flip_only_Opt_DMP" else actions
            scaled = [((p[0] - points[0][0]) / (x1 - x0) * actions,
                       (y1 - p[1]) / (y1 - y0) * 1.2) for p in points]
            parts = {"mean": scaled}
            if band:
                # fill_between: first lower edge forward, then upper edge backward
                far = max(p[0] for p in scaled)
                turn = [i for i, p in enumerate(scaled) if far - p[0] < 0.02]
                parts = {"edge1": scaled[:turn[0] + 1], "edge2": scaled[turn[-1]:]}
            for part, line in parts.items():
                for action in range(last + 1):
                    key = (mode, bag, state, names[colour], metric, action)
                    rows.setdefault(key, {})[part] = interpolate(line, action)
            break
    return rows


def main():
    source, target = Path(sys.argv[1]), Path(sys.argv[2])
    with target.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["mode", "bag", "state", "method", "metric", "action",
                         "mean", "band_low", "band_high"])
        for name, states, bags, mode, names, actions in FIGURES:
            rows = read_figure(source / f"{name}.pdf", states, bags, mode, names, actions)
            for key, value in sorted(rows.items()):
                low, high = sorted((value["edge1"], value["edge2"]))
                writer.writerow([*key, *(f"{v:.4f}" for v in (value["mean"], low, high))])
            print(f"{name}: {len(rows)} points")


if __name__ == "__main__":
    main()
