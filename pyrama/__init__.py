import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import polars as pl
from Bio.PDB import PDBParser, PPBuilder
from matplotlib import colors
from matplotlib.axes import Axes

from .config import RAMA_PREFERENCES


def load_ramachandran_data():
    if "data" in next(iter(RAMA_PREFERENCES.values())):
        return

    for aa_type, val in RAMA_PREFERENCES.items():
        array = np.zeros((360, 360), dtype=np.float64)
        with open(val["file"]) as fn:
            for line in fn:
                if line.startswith("#"):
                    continue
                y, x, v = map(float, line.split())

                ix, iy = int(x) + 179, int(y) + 179
                array[ix : ix + 2, iy : iy + 2] = v
        RAMA_PREFERENCES[aa_type]["data"] = array


def calc_ramachandran(file: str):
    load_ramachandran_data()

    structure = PDBParser().get_structure("input_structure", file)
    assert structure is not None

    results: dict[str, list[dict]] = {}
    for chain in structure.get_chains():
        results[chain.id] = []
        polypeptides = PPBuilder().build_peptides(chain)
        for poly in polypeptides:
            for idx, (residue, (phi, psi)) in enumerate(zip(poly, poly.get_phi_psi_list())):
                resname = str(residue.resname)
                if phi is None or psi is None:
                    continue

                phi_deg, psi_deg = math.degrees(phi), math.degrees(psi)

                if idx + 1 < len(poly) and str(poly[idx + 1].resname) == "PRO":
                    aa_type = "PRE-PRO"
                elif resname == "PRO":
                    aa_type = "PRO"
                elif resname == "GLY":
                    aa_type = "GLY"
                else:
                    aa_type = "General"

                prefs = RAMA_PREFERENCES[aa_type]

                is_outlier = prefs["data"][int(psi_deg) + 180][int(phi_deg) + 180] < prefs["bounds"][1]

                resdata = dict(
                    resnum=int(residue.id[1]),
                    resname=resname,
                    phi=phi_deg,
                    psi=psi_deg,
                    aa_type=aa_type,
                    is_outlier=bool(is_outlier),
                )
                results[chain.id].append(resdata)

    return {ch: pl.from_dicts(data) for ch, data in results.items()}


def plot_ramachandran(data: pl.DataFrame, title: str, visible_grid: bool = False, legend: str | bool = "auto"):
    load_ramachandran_data()

    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    fig.suptitle(title)

    legend = legend == "auto" and data.n_unique("label") > 1

    for i, aa_type in enumerate(["General", "GLY", "PRE-PRO", "PRO"]):
        prefs = RAMA_PREFERENCES[aa_type]
        ax: Axes = axes[i // 2, i % 2]

        ax.set_title(aa_type)

        ax.imshow(
            prefs["data"],
            cmap=prefs["cmap"],
            norm=colors.BoundaryNorm(prefs["bounds"], prefs["cmap"].N),
            extent=(-180, 180, 180, -180),
        )

        for (label, *_), subdata in data.filter(aa_type=aa_type).group_by("label"):
            ax.scatter(data=subdata, x="phi", y="psi", c="color", label=label)

        for res in data.filter(aa_type=aa_type, annotate=True).iter_rows(named=True):
            ax.annotate(
                f"{res['resname']}{res['resnum']}",
                (res["phi"], res["psi"]),
                textcoords="offset points",
                xytext=(0, 5),
                ha="center",
                fontsize=7,
                color="black",
            )

        ax.set_xlim(-180, 180)
        ax.set_ylim(-180, 180)
        ax.plot([-180, 180], [0, 0], color="black")
        ax.plot([0, 0], [-180, 180], color="black")
        ax.set_xticks(range(-180, 181, 45))
        ax.set_yticks(range(-180, 181, 45))
        ax.set_xlabel(r"$\phi$")
        ax.set_ylabel(r"$\psi$")
        ax.grid(visible_grid)

        if legend:
            ax.legend()

    fig.tight_layout()

    return (fig, axes)


def main(files: list[str], outdir: str | None, show: bool):
    fp = Path(outdir or "")
    fp.mkdir(exist_ok=True)

    for file in files:
        results = calc_ramachandran(file)
        fname = Path(file).stem

        for chain, df in results.items():
            df = df.with_columns(
                label=pl.when("is_outlier").then(pl.lit("Outlier")).otherwise(pl.lit("Normal")),
                color=pl.when("is_outlier").then(pl.lit("red")).otherwise(pl.lit("C0")),
                annotate=pl.col("is_outlier")
            )
            fig, _ = plot_ramachandran(df, title=f"Ramachandran Plot - Chain {chain}", legend="auto")
            fig.savefig(fp / f"ramachandran_{fname}_chain_{chain}.png")

            if show:
                plt.show()
