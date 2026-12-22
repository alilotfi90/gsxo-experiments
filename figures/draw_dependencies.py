"""Draw the README diagram from the nodes and edges in dependencies.mmd."""
from pathlib import Path
import re

from matplotlib.figure import Figure
from matplotlib.patches import FancyBboxPatch

SOURCE = Path(__file__).resolve().with_name("dependencies.mmd")

# Centre, width and height in points, measured from the top left.
BOX = {
    "Alg": (211, 50, 340, 62),
    "Other": (540, 50, 204, 62),
    "Inputs": (770, 50, 204, 62),
    "Local": (211, 146, 340, 62),
    "Factors": (655, 146, 434, 62),
    "Ind": (211, 242, 340, 62),
    "Errors": (655, 242, 434, 62),
    "Bounds": (211, 338, 340, 62),
    "Compare": (310, 434, 420, 54),
    "Sweep": (161, 530, 290, 70),
    "Ratios": (458, 530, 264, 70),
    "Order": (749, 530, 252, 70),
}


def draw():
    labels, edges = {}, []
    for line in SOURCE.read_text("utf8").splitlines()[1:]:
        a, b = line.strip().split(" --> ")
        for token in (a, b):
            if "[" in token:
                name, label = re.fullmatch(r'(\w+)\["(.+)"\]', token).groups()
                labels[name] = label.split("<br/>")
        edges.append((a.split("[")[0], b.split("[")[0]))
    if labels.keys() != BOX.keys():
        raise ValueError("Check the layout against the graph source")

    fig = Figure(figsize=(900/72, 584/72), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 900), ylim=(584, 0))
    ax.set_axis_off()
    for a, b in edges:
        x, y, w, h = BOX[a]
        u, v, width, height = BOX[b]
        if (a, b) == ("Alg", "Factors"):
            start, end = (x+w/2, y+16), (u-width/2, v-16)
        else:
            x0 = min(max(u, x-w/2+34), x+w/2-34)
            x1 = min(max(x0, u-width/2+34), u+width/2-34)
            start, end = (x0, y+h/2), (x1, v-height/2)
        ax.annotate("", end, start, arrowprops=dict(arrowstyle="-|>", color="#51687a",
                    lw=1.5, mutation_scale=14, shrinkA=0, shrinkB=1))

    for key, lines in labels.items():
        x, y, w, h = BOX[key]
        fill, stroke, title, detail = "#eff5fb", "#89a9c6", "#123958", "#345b7d"
        if key in {"Other", "Inputs", "Factors", "Errors"}:
            fill, stroke, title, detail = "#eaf7f5", "#78aba8", "#0e4b52", "#265d62"
        if key in {"Sweep", "Ratios", "Order"}:
            fill, stroke, title, detail = "#143b56", "#143b56", "white", "#d5e9f4"
        ax.add_patch(FancyBboxPatch((x-w/2, y-h/2), w, h, boxstyle="round,pad=0,rounding_size=8",
                                    edgecolor=stroke, facecolor=fill, lw=1.1))
        ax.text(x, y-10 if len(lines) > 1 else y, lines[0], color=title, weight="bold",
                fontsize=15, ha="center", va="center")
        if len(lines) > 1:
            ax.text(x, y+12, lines[1], color=detail, fontsize=14, ha="center", va="center")
    output = SOURCE.parents[1] / "build" / "figures" / "dependencies.png"
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=216, metadata={"Software": None})
    print(output)


if __name__ == "__main__":
    draw()
