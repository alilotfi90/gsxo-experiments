"""Check the directed graphs in the manuscript and numerical notes."""
from graphlib import TopologicalSorter
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]


def graph(block):
    data = {}
    labels = {}
    links = set()
    node = re.compile(r'(\w+)(?:\["([^"]+)"\])?')
    lines = block.strip().splitlines()
    if lines[0] != "flowchart TD":
        raise ValueError(lines[0])
    for line in lines[1:]:
        a, b = re.split(r"\s+-->(?:\|[^|]+\|)?\s+", line.strip())
        pair = []
        for token in (a, b):
            match = node.fullmatch(token)
            if match is None:
                raise ValueError(token)
            name, label = match.groups()
            if label:
                if name in labels and labels[name] != label:
                    raise ValueError(name)
                labels[name] = label
            data.setdefault(name, set())
            pair.append(name)
        u, v = pair
        if (u, v) in links:
            raise ValueError(pair)
        links.add((u, v))
        data[v].add(u)
    if set(data) != set(labels):
        raise ValueError("Missing node descriptions")
    ancestors = {}
    for v in TopologicalSorter(data).static_order():
        ancestors[v] = data[v].union(*(ancestors[u] for u in data[v]))
    return ancestors, len(links)


def main():
    blocks = []
    for filename in ("MANUSCRIPT_DAG.md", "NUMERICAL_DAG.md", "README.md"):
        text = (ROOT/filename).read_text(encoding="utf8")
        if filename == "README.md" and not re.search(r"!\[[^\]]+\]\(figures/dependencies\.png\)", text):
            raise ValueError("The README must display the dependency graph")
        blocks.extend(re.findall(r"\x60{3}mermaid\n(.+?)\n\x60{3}", text, re.S))
        for target in re.findall(r"\]\(([^)]+\.(?:md|pdf|mmd|png))\)", text):
            if not (ROOT/target).is_file():
                raise ValueError(target)
    blocks.append((ROOT/"figures/dependencies.mmd").read_text(encoding="utf8"))
    requirements = [
        {"Loc": {"FP", "Nu", "Eta", "Alg"}, "Hyp": {"K", "Eta"}, "Rep": {"Err", "Beta"}},
        {"P36": {"L31", "L32", "L33", "L34", "L35"},
         "P39": {"K", "P36", "L37", "L38"}, "C24": {"P39"},
         "Many": {"T21", "T22"}, "C23": {"Many", "One"}, "One": {"L32"},
         "R310": {"P39"}},
        {"Pos": {"Old", "Pre", "Rank", "Margin"}, "Norm": {"Pos"},
         "Done": {"OldInner", "Old", "Inner", "New", "Norm"}},
        {"Table": {"Inside", "Prefix", "Bounds", "Loss"}, "Figure": {"Measured", "Bounds", "Loss"},
         "Outside": {"Region", "Loss"}, "Decay": {"Rows", "QR"}},
        {"Fig": {"Pair", "Spectrum", "Ratios"}, "Compare": {"Id", "Runs"},
         "Diff": {"Fixed", "Solve"}, "Obs": {"Rev", "Compare", "Diff", "Ratios"}},
        {"Local": {"Alg"}, "Ind": {"Local"}, "Bounds": {"Ind"},
         "Factors": {"Alg", "Inputs", "Other"}, "Errors": {"Factors"},
         "Compare": {"Bounds", "Errors"}, "Order": {"Errors"},
         "Sweep": {"Compare"}, "Ratios": {"Compare"}},
    ]
    exclusions = [{}, {"One": {"T21", "T22"}, "P39": {"T21", "T22", "C24", "C23"}},
                  {"Pos": {"Norm", "Cross", "New"}}, {"Outside": {"Divide", "Table"}},
                  {"Exact": {"Runs"}},
                  {"Bounds": {"Errors", "Inputs", "Other"}, "Order": {"Bounds"},
                   "Errors": {"Bounds", "Local", "Ind"}}]
    for i, (block, needed, excluded) in enumerate(zip(blocks, requirements, exclusions, strict=True), 1):
        ancestors, edges = graph(block)
        for target, names in needed.items():
            if not names.issubset(ancestors[target]):
                raise ValueError((target, names-ancestors[target]))
        for target, names in excluded.items():
            if names & ancestors[target]:
                raise ValueError((target, names & ancestors[target]))
        print(f"Graph {i}: {len(ancestors)} nodes, {edges} edges, acyclic")


if __name__ == "__main__":
    main()
