from pathlib import Path
import argparse
import shutil
import subprocess
import tempfile
import xml.etree.ElementTree as ET


HERE = Path(__file__).resolve().parent
REPOS = HERE.parents[1]
SOURCE = REPOS / "multiCSN_manuscript" / "figures" / "fig1.svg"
LIGHT = HERE / "multiCSN.svg"

DARK = {
    "#221815": "#f1f5f9",
    "#040000": "#f1f5f9",
    "#e9eaf0": "#323b47",
    "#eceff3": "#222b36",
    "#c4ccd2": "#64758a",
    "#9fa0a0": "#738295",
    "#98a4ae": "#8d9cad",
    "#182d48": "#b4c5dc",
    "#3c4d68": "#d2dfee",
    "#5f6d87": "#9eb3d1",
    "#8994aa": "#859cb9",
    "#b5b6b6": "#9daebb",
    "#3569a8": "#71b6f7",
    "#55a07b": "#69c7a0",
    "#7966a8": "#b09aeb",
    "#e4a33c": "#f2b551",
    "#c84b3c": "#ff8172",
    "#2d6298": "#70baff",
    "#60b455": "#79d56d",
    "#ea5514": "#ff873f",
    "#1b7a6e": "#63dec9",
    "#145a51": "#9decdc",
    "#5f4b1a": "#ffe0a0",
    "#c0392b": "#ff8172",
    "#4d8fc1": "#74b6df",
    "#187d3e": "#61cf8a",
    "#036eb8": "#5eb7ff",
    "#de2a25": "#ff7268",
    "#e61673": "#ff68a2",
}

CONVERT = """
args <- commandArgs(trailingOnly = TRUE)
if (!"color_map" %in% names(formals(thisplot::invert_svg))) {
  stop("Install thisplot with color_map support before generating the dark SVG.")
}
pairs <- matrix(args[-(1:2)], nrow = 2)
palette <- setNames(pairs[2, ], pairs[1, ])
thisplot::invert_svg(args[1], args[2], color_map = palette, quiet = TRUE)
"""


def heatmap_colors(root):
    return {
        cell.get("id"): cell.get("fill")
        for cell in root.findall(".//{*}rect")
        if cell.get("id", "").startswith("b_state_matrices-rect-")
        and cell.get("width") in {"1.96", "1.97"}
    }


def main():
    parser = argparse.ArgumentParser(description="Generate the multiCSN homepage SVGs.")
    parser.add_argument(
        "--source", type=Path, default=SOURCE,
        help="Figure 1 SVG exported by the manuscript, or the existing light SVG.",
    )
    args = parser.parse_args()
    source = args.source.resolve()
    if not source.is_file():
        parser.error(f"Missing {source}. Use --source to select a Figure 1 SVG.")
    root = ET.parse(source).getroot()
    background = root.find("{*}rect[@id='background']")
    bounds = tuple(map(float, root.get("viewBox").replace(",", " ").split()))
    if background is None or bounds != tuple(
        float(background.get(key, "0")) for key in ("x", "y", "width", "height")
    ):
        raise ValueError("Regenerate fig1.svg with a full-canvas background.")
    if background.get("fill", "").lower() not in {"#fff", "#ffffff"}:
        raise ValueError("Use a light Figure 1 SVG with a white background.")
    with tempfile.TemporaryDirectory(dir=HERE) as directory:
        light = Path(directory) / LIGHT.name
        if source != LIGHT:
            shutil.copyfile(source, light)
        ET.register_namespace("", "http://www.w3.org/2000/svg")
        ET.register_namespace("inkscape", "http://www.inkscape.org/namespaces/inkscape")
        background.set("fill", "#212529")
        prepared = Path(directory) / "prepared.svg"
        ET.ElementTree(root).write(prepared, encoding="utf-8", xml_declaration=True)
        dark = Path(directory) / "multiCSN-dark.svg"
        colors = [color for pair in DARK.items() for color in pair]
        subprocess.run(
            ["Rscript", "--vanilla", "-e", CONVERT, prepared, dark, *colors],
            check=True,
        )
        cells = heatmap_colors(root)
        if not cells or heatmap_colors(ET.parse(dark)) != cells:
            raise ValueError("Missing heatmap cells or changed heatmap colours.")
        if source != LIGHT:
            light.replace(LIGHT)
        dark.replace(HERE / dark.name)


if __name__ == "__main__":
    main()
