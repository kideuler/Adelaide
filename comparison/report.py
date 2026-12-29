"""Prints the tables in both READMEs from the results, and draws the chart.

    python report.py RESULTS.csv CHART.svg
"""
import csv
import math
import sys
from collections import Counter, defaultdict
from statistics import mean, median

SETS = {
    "cad": "CAD parts",
    "tessellated": "CAD parts, coarse triangles",
    "stl": "STL files",
    "hard": "made-up shapes",
}
MESHERS = {
    "adelaide": "Adelaide",
    "tetgen": "TetGen",
    "tetgen-tuned": "TetGen, tuned",
    "gmsh": "Gmsh",
    "gmsh-tuned": "Gmsh, tuned",
}
COLORS = {"adelaide": "#257de0", "tetgen-tuned": "#f47230", "gmsh-tuned": "#00b894"}
FAILURES = {
    "surface changed": "The surface is not the same",
    "bad mesh": "Tetrahedra are flat or overlap",
    "no mesh": "The mesher has given up",
    "crash": "It has crashed",
    "time limit": "Not done after 5 minutes",
}


def read(path):
    """The rows for each solid: {(set, solid): {mesher: row}}."""
    solids = defaultdict(dict)
    with open(path, newline="") as file:
        for row in csv.DictReader(file):
            solids[row["set"], row["solid"]][row["mesher"]] = row
    return solids


def table(head, rows):
    print("| " + " | ".join(head) + " |")
    print("| --- " + "| --: " * (len(head) - 1) + "|")
    for row in rows:
        print("| " + " | ".join(row) + " |")
    print()


def is_good(row):
    return row["outcome"] == "good"


def capital(name):
    return name[0].upper() + name[1:]


def failures(solids):
    """How many solids were not meshed right, and why."""

    def line(label, chosen, is_bold=False):
        cells = [capital(label), f"{len(chosen):,}"]
        for m in MESHERS:
            bad = sum(not is_good(rows[m]) for rows in chosen)
            cells.append(f"{bad:,} ({100 * bad / len(chosen):.1f}\u00a0%)" if bad else "0")
        return [f"**{cell}**" for cell in cells] if is_bold else cells

    done = {key: rows for key, rows in solids.items() if all(m in rows for m in MESHERS)}
    lines = []
    for group, label in SETS.items():
        chosen = [rows for (g, _), rows in done.items() if g == group]
        lines += [line(label, chosen)] if chosen else []
    lines.append(line("All", list(done.values()), True))
    for failure, label in FAILURES.items():
        count = Counter(m for rows in done.values() for m in MESHERS if rows[m]["outcome"] == failure)
        lines.append([label, "", *(str(count[m]) for m in MESHERS)])
    table(["Not meshed right", "Solids", *MESHERS.values()], lines)


def degrees(angle):
    return f"{angle:.1f}°" if angle >= 1 else f"{angle:.2g}°"


def qualities(solids, meshers, groups):
    """The shapes of the tetrahedra, for the solids that all of them have meshed right. The numbers
    are means of these solids, only the smallest angle is the median."""
    lines = []
    for group in groups:
        common = [
            rows
            for (g, _), rows in solids.items()
            if g == group and all(m in rows and is_good(rows[m]) for m in MESHERS)
        ]
        if not common:
            continue
        lines.append([f"**{len(common):,} {SETS[group]}**"] + 6 * [""])
        for m in meshers:
            counts = "tets", "below_10", "below_20", "above_150"
            lines.append(
                [MESHERS[m]]
                + [f"{mean(float(r[m][column]) for r in common):,.0f}" for column in counts]
                + [degrees(median(float(r[m]["smallest_angle"]) for r in common))]
                + [f"{mean(float(r[m]['mean_quality']) for r in common):.2f}"]
            )
    head = "Tetrahedra", "Below 10°", "Below 20°", "Above 150°", "Smallest angle", "Mean quality"
    table(["", *head], lines)


def duels(solids):
    """On how many solids Adelaide is better or worse than another mesher."""
    for column, name in ("smallest_angle", "smallest angle"), ("mean_quality", "mean quality"):
        lines = []
        for m, label in list(MESHERS.items())[1:]:
            line = [label]
            for group in SETS:
                score = Counter()
                for (g, _), rows in solids.items():
                    if g != group or not all(k in rows and is_good(rows[k]) for k in ("adelaide", m)):
                        continue
                    ours, theirs = (float(rows[k][column]) for k in ("adelaide", m))
                    score[(ours > 1.01 * theirs) - (theirs > 1.01 * ours)] += 1
                line.append(f"{score[1]:,} / {score[0]:,} / {score[-1]:,}")
            lines.append(line)
        table([capital(name) for name in (name, *SETS.values())], lines)


def chart(solids, path):
    """Draws for how many solids the smallest angle of the mesh is at least so large."""
    width, height, left, top, gap = 1000, 400, 60, 104, 28
    panel, bottom = (width - left - 24 - 2 * gap) / 3, height - 62
    low, high = math.log10(0.01), math.log10(40)
    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" font-family="Inter,Helvetica,Arial,sans-serif">',
        '<rect width="100%" height="100%" fill="#fff"/>',
    ]

    def text(x, y, words, size=13, color="#666666", anchor="start", weight=400):
        out.append(
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{color}" '
            f'text-anchor="{anchor}" font-weight="{weight}">{words}</text>'
        )

    def line(x1, y1, x2, y2, color, thickness):
        out.append(
            f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
            f'stroke="{color}" stroke-width="{thickness}"/>'
        )

    def y(share):
        return bottom - share * (bottom - top)

    title = "In how many solids is the smallest angle at least this large?"
    text(24, 34, title, 18, "#191919", weight=600)
    x = 24
    for mesher, color in COLORS.items():
        line(x, 58, x + 18, 58, color, 3)
        text(x + 24, 62.5, MESHERS[mesher], color="#191919")
        x += 42 + 7.4 * len(MESHERS[mesher])
    text(x, 62.5, "A solid that was not meshed right never counts.")

    for i, group in enumerate(("cad", "tessellated", "stl")):
        start = left + i * (panel + gap)

        def at(angle):
            return start + (math.log10(angle) - low) / (high - low) * panel

        text(start, top - 12, SETS[group], color="#191919", weight=600)
        for share in (0, 0.25, 0.5, 0.75, 1):
            line(start, y(share), start + panel, y(share), "#e6e6e6", 1)
            if i == 0:
                text(start - 8, y(share) + 4.5, f"{100 * share:.0f} %", 12.5, anchor="end")
        for angle in (0.01, 0.1, 1, 10):
            line(at(angle), bottom, at(angle), bottom + 4, "#b3b3b3", 1)
            text(at(angle), bottom + 20, f"{angle:g}°", 12.5, anchor="middle")
        rows = [r for (g, _), r in solids.items() if g == group and all(m in r for m in COLORS)]
        for mesher, color in COLORS.items():
            angles = [float(r[mesher]["smallest_angle"]) for r in rows if is_good(r[mesher])]
            points = []
            for k in range(141):
                angle = 10 ** (low + k / 140 * (high - low))
                share = sum(a >= angle for a in angles) / len(rows)
                points.append(f"{at(angle):.1f} {y(share):.1f}")
            out.append(
                f'<path d="M{" ".join(points)}" fill="none" stroke="{color}" stroke-width="2" '
                'stroke-linejoin="round"/>'
            )
            if i == 0:  # the names once more, beside the lines
                share, anchor, shift = {
                    "adelaide": (0.8, "start", 13),
                    "tetgen-tuned": (0.4, "end", -8),
                    "gmsh-tuned": (0.12, "end", -7),
                }[mesher]
                angle = sorted(angles)[-round(share * len(rows))]
                name = MESHERS[mesher].split(",")[0]
                text(at(angle) + shift, y(share) + 4.5, name, color="#191919", anchor=anchor)
    label = "smallest angle between two faces in the whole mesh"
    text(left + (width - left - 24) / 2, height - 14, label, anchor="middle")
    out.append("</svg>")
    with open(path, "w", encoding="utf-8") as file:
        file.write("\n".join(out) + "\n")


if __name__ == "__main__":
    solids = read(sys.argv[1])
    failures(solids)
    qualities(solids, COLORS, list(SETS)[:3])
    print("The same for all meshers and solids:\n")
    qualities(solids, MESHERS, SETS)
    print("On how many solids Adelaide is better / equal / worse:\n")
    duels(solids)
    if len(sys.argv) > 2:
        chart(solids, sys.argv[2])
