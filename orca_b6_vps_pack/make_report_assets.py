#!/usr/bin/env python3
"""Generate report figures for the B6 ORCA study."""

from __future__ import annotations

import csv
import itertools
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyBboxPatch


ROOT = Path(__file__).resolve().parent
RESULTS_DIR = ROOT / "results"
FIGURES_DIR = RESULTS_DIR / "figures"
JOBS_DFT_DIR = ROOT / "jobs" / "02_r2scan"
EH_TO_KJMOL = 2625.49962
BOND_THRESHOLD = 1.95


@dataclass
class FinalRow:
    base: str
    multiplicity: int
    energy_eh: float
    delta_kjmol: float
    min_freq: float
    n_imag: int
    status: str


def ensure_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def load_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def load_final_rows() -> list[FinalRow]:
    rows: list[FinalRow] = []
    for row in load_csv(RESULTS_DIR / "final_numfreq_report.csv"):
        rows.append(
            FinalRow(
                base=row["base"],
                multiplicity=int(row["multiplicity"]),
                energy_eh=float(row["dft_energy_Eh"]),
                delta_kjmol=float(row["dft_energy_rel_kJmol"]),
                min_freq=float(row["min_freq_cm-1"]),
                n_imag=int(row["n_imag_strict"]),
                status=row["status"],
            )
        )
    rows.sort(key=lambda item: item.energy_eh)
    return rows


def load_xtb_best_unique() -> list[dict[str, float | str]]:
    ranked_rows = load_csv(RESULTS_DIR / "xtb_ranked_all.csv")
    best_by_base: dict[str, dict[str, float | str]] = {}
    for row in ranked_rows:
        energy = float(row["energy_Eh"])
        base = row["base"]
        if base not in best_by_base or energy < float(best_by_base[base]["energy_Eh"]):
            best_by_base[base] = {
                "base": base,
                "multiplicity": int(row["multiplicity"]),
                "energy_Eh": energy,
            }
    best_unique = sorted(best_by_base.values(), key=lambda item: float(item["energy_Eh"]))
    min_energy = float(best_unique[0]["energy_Eh"])
    for row in best_unique:
        row["delta_kjmol"] = (float(row["energy_Eh"]) - min_energy) * EH_TO_KJMOL
    return best_unique


def load_xyz(path: Path) -> np.ndarray:
    lines = path.read_text(encoding="utf-8").splitlines()[2:]
    return np.array([[float(value) for value in line.split()[1:4]] for line in lines], dtype=float)


def project_to_plane(coords: np.ndarray) -> np.ndarray:
    centered = coords - coords.mean(axis=0)
    _, _, vh = np.linalg.svd(centered, full_matrices=False)
    basis = vh[:2]
    return centered @ basis.T


def save_figure(fig: plt.Figure, name: str) -> None:
    fig.savefig(FIGURES_DIR / f"{name}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGURES_DIR / f"{name}.svg", bbox_inches="tight")
    plt.close(fig)


def make_funnel_chart(
    total_starts: int,
    xtb_jobs: int,
    xtb_usable: int,
    unique_structures: int,
    dft_candidates: int,
    stable_structures: int,
) -> None:
    labels = [
        "Стартовые геометрии",
        "xTB-расчёты",
        "xTB для ранжирования",
        "Уникальные структуры",
        "Кандидаты на DFT",
        "Минимумы без мнимых частот",
    ]
    values = [total_starts, xtb_jobs, xtb_usable, unique_structures, dft_candidates, stable_structures]

    fig, ax = plt.subplots(figsize=(9, 7.2))
    colors = ["#244B5A", "#35687A", "#4D8B8B", "#7EA66A", "#B5B34C", "#D4963B"]
    box_left = 0.17
    box_width = 0.66
    box_height = 0.11
    y_positions = np.linspace(0.85, 0.1, len(values))

    for idx, (y_pos, label, value, color) in enumerate(zip(y_positions, labels, values, colors)):
        box = FancyBboxPatch(
            (box_left, y_pos),
            box_width,
            box_height,
            boxstyle="round,pad=0.012,rounding_size=0.025",
            facecolor=color,
            edgecolor="white",
            linewidth=1.6,
        )
        ax.add_patch(box)
        ax.text(
            box_left + box_width / 2.0,
            y_pos + box_height / 2.0,
            f"{label}: {value}",
            ha="center",
            va="center",
            color="white",
            fontsize=12,
            fontweight="bold",
        )
        if idx < len(values) - 1:
            ax.annotate(
                "",
                xy=(0.5, y_positions[idx + 1] + box_height + 0.01),
                xytext=(0.5, y_pos - 0.005),
                arrowprops=dict(arrowstyle="-|>", lw=1.7, color="#4A4A4A"),
            )

    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.set_title("Воронка отбора структур B₆", fontsize=15, fontweight="bold", pad=14)
    fig.text(
        0.5,
        0.03,
        "Число конфигураций показано для каждого этапа: от генерации стартов до подтверждённых минимумов.",
        ha="center",
        fontsize=10,
    )
    save_figure(fig, "b6_funnel")


def make_final_energy_chart(rows: list[FinalRow]) -> None:
    labels = [row.base for row in rows]
    values = [row.delta_kjmol for row in rows]

    fig, ax = plt.subplots(figsize=(9, 5.2))
    bars = ax.bar(labels, values, color=["#1D5C63", "#4C956C", "#D17B49"], edgecolor="#20343B")
    ax.set_ylabel("ΔE, кДж/моль")
    ax.set_title("Относительные энергии финальных DFT-структур", fontsize=15, fontweight="bold")
    ax.set_ylim(0, max(values) + 0.25)
    ax.grid(axis="y", alpha=0.25)
    ax.set_axisbelow(True)
    plt.setp(ax.get_xticklabels(), rotation=15, ha="right")

    for bar, value in zip(bars, values):
        ax.text(bar.get_x() + bar.get_width() / 2.0, bar.get_height() + 0.03, f"{value:.2f}", ha="center", va="bottom", fontsize=10)

    save_figure(fig, "b6_final_relative_energies")


def make_min_freq_chart(rows: list[FinalRow]) -> None:
    labels = [row.base for row in rows]
    values = [row.min_freq for row in rows]

    fig, ax = plt.subplots(figsize=(9, 5.2))
    bars = ax.bar(labels, values, color=["#33658A", "#2F8F9D", "#55A630"], edgecolor="#213547")
    ax.set_ylabel("νmin, см⁻¹")
    ax.set_title("Минимальные колебательные частоты финальных структур", fontsize=15, fontweight="bold")
    ax.grid(axis="y", alpha=0.25)
    ax.set_axisbelow(True)
    plt.setp(ax.get_xticklabels(), rotation=15, ha="right")

    for bar, row in zip(bars, rows):
        label = f"{row.min_freq:.2f}\nn_imag={row.n_imag}"
        ax.text(bar.get_x() + bar.get_width() / 2.0, bar.get_height() + 3, label, ha="center", va="bottom", fontsize=10)

    save_figure(fig, "b6_min_frequencies")


def make_xtb_top_chart(best_unique_rows: list[dict[str, float | str]], top_n: int = 10) -> None:
    rows = best_unique_rows[:top_n]
    labels = [str(row["base"]) for row in rows]
    values = [float(row["delta_kjmol"]) for row in rows]
    colors = []
    for label in labels:
        if label.startswith("random"):
            colors.append("#2A6F97")
        elif label.startswith("ring6"):
            colors.append("#A44A3F")
        else:
            colors.append("#8B6C42")

    fig, ax = plt.subplots(figsize=(10.5, 5.4))
    bars = ax.bar(labels, values, color=colors, edgecolor="#22333B")
    ax.set_ylabel("ΔE, кДж/моль")
    ax.set_title("Предварительный xTB-скрининг: 10 лучших уникальных структур", fontsize=15, fontweight="bold")
    ax.grid(axis="y", alpha=0.25)
    ax.set_axisbelow(True)
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right")

    for bar, value in zip(bars, values):
        ax.text(bar.get_x() + bar.get_width() / 2.0, bar.get_height() + max(values) * 0.01 + 0.2, f"{value:.2f}", ha="center", va="bottom", fontsize=9)

    legend_handles = [
        plt.Rectangle((0, 0), 1, 1, color="#2A6F97", label="random"),
        plt.Rectangle((0, 0), 1, 1, color="#A44A3F", label="ring"),
        plt.Rectangle((0, 0), 1, 1, color="#8B6C42", label="zigzag"),
    ]
    ax.legend(handles=legend_handles, frameon=False, loc="upper left")
    save_figure(fig, "b6_xtb_top10")


def draw_structure(ax: plt.Axes, coords_2d: np.ndarray, coords_3d: np.ndarray, row: FinalRow) -> None:
    for i, j in itertools.combinations(range(len(coords_3d)), 2):
        dist = np.linalg.norm(coords_3d[i] - coords_3d[j])
        if dist <= BOND_THRESHOLD:
            ax.plot(
                [coords_2d[i, 0], coords_2d[j, 0]],
                [coords_2d[i, 1], coords_2d[j, 1]],
                color="#7A7A7A",
                linewidth=2.2,
                zorder=1,
            )

    ax.scatter(coords_2d[:, 0], coords_2d[:, 1], s=380, color="#C56E3D", edgecolors="#3A2D2A", linewidths=1.4, zorder=2)
    for idx, (x, y) in enumerate(coords_2d, start=1):
        ax.text(x, y, str(idx), ha="center", va="center", fontsize=10, color="white", fontweight="bold", zorder=3)

    ax.set_title(row.base, fontsize=12, fontweight="bold", pad=8)
    ax.text(
        0.5,
        -0.15,
        (
            f"E = {row.energy_eh:.6f} Eh\n"
            f"ΔE = {row.delta_kjmol:.2f} кДж/моль\n"
            f"νmin = {row.min_freq:.2f} см⁻¹, n_imag = {row.n_imag}"
        ),
        transform=ax.transAxes,
        ha="center",
        va="top",
        fontsize=9.5,
    )
    ax.set_aspect("equal")
    ax.axis("off")


def make_geometry_figure(rows: list[FinalRow]) -> None:
    fig, axes = plt.subplots(1, len(rows), figsize=(13.5, 4.8))
    if len(rows) == 1:
        axes = [axes]

    for ax, row in zip(axes, rows):
        xyz_path = JOBS_DFT_DIR / f"{row.base}_r2scan.xyz"
        coords_3d = load_xyz(xyz_path)
        coords_2d = project_to_plane(coords_3d)
        draw_structure(ax, coords_2d, coords_3d, row)

    fig.suptitle("Три наиболее низкоэнергетические структуры B₆", fontsize=16, fontweight="bold", y=1.03)
    save_figure(fig, "b6_top3_geometries")


def main() -> None:
    plt.rcParams["font.family"] = "DejaVu Sans"
    plt.rcParams["axes.titlesize"] = 14
    plt.rcParams["axes.labelsize"] = 12

    ensure_dir(FIGURES_DIR)

    final_rows = load_final_rows()
    xtb_best_unique = load_xtb_best_unique()

    total_starts = len(list((ROOT / "starts").glob("*.xyz")))
    xtb_jobs = len([path for path in (ROOT / "jobs" / "01_xtb").rglob("*.inp") if path.name != "manual_test.inp"])
    xtb_usable = len(load_csv(RESULTS_DIR / "xtb_ranked_all.csv"))
    unique_structures = len(xtb_best_unique)
    dft_candidates = len(load_csv(RESULTS_DIR / "xtb_top_for_dft.csv"))
    stable_structures = len([row for row in final_rows if row.status == "OK_NO_IMAG"])

    make_funnel_chart(total_starts, xtb_jobs, xtb_usable, unique_structures, dft_candidates, stable_structures)
    make_final_energy_chart(final_rows)
    make_min_freq_chart(final_rows)
    make_xtb_top_chart(xtb_best_unique, top_n=10)
    make_geometry_figure(final_rows)

    print(f"Figures saved to: {FIGURES_DIR}")


if __name__ == "__main__":
    main()
