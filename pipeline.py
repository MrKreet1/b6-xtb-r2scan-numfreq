#!/usr/bin/env python3
"""
Pipeline for B6 cluster calculations in ORCA.

This script automates generation of starting structures, creation of ORCA
input files for xTB, DFT (r2SCAN‑3c) and frequency calculations,
parsing of results and compiling of reports. It follows a similar
workflow to that used for the B12 calculations but is simplified for
the smaller B6 cluster.

Usage::

    python3 pipeline.py make-starts        # generate starting .xyz files
    python3 pipeline.py make-xtb-inputs    # create xTB input files
    python3 pipeline.py rank-xtb           # rank xTB results and select candidates
    python3 pipeline.py make-dft-inputs    # create DFT input files
    python3 pipeline.py make-numfreq-inputs# create NumFreq input files
    python3 pipeline.py final-report       # compile final report

The script assumes it is run from inside the ``orca_b6_vps_pack``
directory. All relative paths are resolved with respect to the script
location.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import random
import re
import sys
from collections import defaultdict
from pathlib import Path

# ------------------------------- configuration -------------------------------

# Cluster size (number of B atoms)
CLUSTER_SIZE = 6

# List of initial B–B distances (Å) to generate regular and zigzag structures.
# Feel free to adjust these to explore other configurations.
DISTANCES = [1.4, 1.5, 1.6, 1.7, 1.8]

# Number of random structures to generate for each distance value.
N_RANDOM_PER_DISTANCE = 3

# Number of top candidates (unique by base name) to carry forward to DFT.
TOP_N_FOR_DFT = 3

# Conversion from hartree to kJ/mol
EH_TO_KJMOL = 2625.49962

# Small negative frequency magnitude threshold (cm⁻¹) below which we treat
# the frequency as numerical noise rather than a true imaginary mode.
SMALL_IMAG_THRESHOLD = 20.0

STATUS_LABELS_RU = {
    "OK_NO_IMAG": "устойчивый минимум",
    "TINY_NEG_ONLY": "малые отрицательные частоты",
    "REJECT_IMAG": "есть мнимые частоты",
    "NO_FREQ": "нет данных по частотам",
}

# ------------------------------ helper functions -----------------------------

def ensure_directory(path: Path) -> None:
    """Ensure that a directory exists."""
    path.mkdir(parents=True, exist_ok=True)


def write_xyz(path: Path, coords: list[tuple[float, float, float]]) -> None:
    """Write a .xyz file given a list of coordinates."""
    lines = [str(len(coords)), f"B6 generated start"]
    for x, y, z in coords:
        lines.append(f"B {x:.8f} {y:.8f} {z:.8f}")
    path.write_text("\n".join(lines) + "\n")


def generate_ring6(distance: float) -> list[tuple[float, float, float]]:
    """Generate coordinates for a regular hexagon (planar)."""
    coords = []
    # radius for regular hexagon: R = s/(2*sin(pi/6)) = s/(2*0.5) = s
    r = distance
    for k in range(6):
        angle = 2.0 * math.pi * k / 6.0
        x = r * math.cos(angle)
        y = r * math.sin(angle)
        coords.append((x, y, 0.0))
    return coords


def generate_zigzag_chain6(distance: float) -> list[tuple[float, float, float]]:
    """Generate a zigzag linear chain of six atoms."""
    coords = []
    # amplitude of zigzag offset as a fraction of bond length
    amp = 0.3 * distance
    for i in range(6):
        x = i * distance
        y = amp if i % 2 == 0 else -amp
        coords.append((x, y, 0.0))
    # centre the structure around origin for better numerical stability
    xs, ys, zs = zip(*coords)
    cx = sum(xs) / len(xs)
    cy = sum(ys) / len(ys)
    cz = sum(zs) / len(zs)
    centred = [(x - cx, y - cy, z - cz) for x, y, z in coords]
    return centred


def generate_random6(distance: float, seed: int) -> list[tuple[float, float, float]]:
    """Generate a random configuration of six atoms within a sphere."""
    rnd = random.Random(seed)
    radius = 2.0 * distance  # radius scales with distance for diversity
    coords = []
    for _ in range(6):
        # sample random point in a sphere of radius 'radius'
        while True:
            x = rnd.uniform(-radius, radius)
            y = rnd.uniform(-radius, radius)
            z = rnd.uniform(-radius, radius)
            if x * x + y * y + z * z <= radius * radius:
                coords.append((x, y, z))
                break
    # centre geometry at origin
    xs, ys, zs = zip(*coords)
    cx = sum(xs) / len(xs)
    cy = sum(ys) / len(ys)
    cz = sum(zs) / len(zs)
    centred = [(x - cx, y - cy, z - cz) for x, y, z in coords]
    return centred


def parse_orca_energy(out_path: Path) -> float | None:
    """Parse the final energy in hartree from an ORCA .out file.

    Returns None if no final energy could be found.
    """
    try:
        with out_path.open("r", errors="ignore") as f:
            lines = f.readlines()
    except FileNotFoundError:
        return None

    # search backwards for a line containing energy information
    energy = None
    for line in reversed(lines):
        # typical final energy lines:
        #  "FINAL SINGLE POINT ENERGY     -297.805239027148"
        #  "FINAL ENERGY:   -297.8052390271480"
        m = re.search(r"FINAL\s+(?:SINGLE\s+POINT\s+)?ENERGY\s+([-\d\.]+)", line)
        if m:
            try:
                energy = float(m.group(1))
                break
            except ValueError:
                continue
        # try match simpler pattern
        m2 = re.search(r"FINAL ENERGY\s*[:=]\s*([-\d\.]+)", line)
        if m2:
            try:
                energy = float(m2.group(1))
                break
            except ValueError:
                continue
    return energy


def parse_min_frequency(out_path: Path) -> tuple[float | None, int]:
    """Parse the final ORCA frequency block and return its lowest vibrational mode.

    ORCA may print multiple ``VIBRATIONAL FREQUENCIES`` sections during numerical
    frequency calculations. For stability analysis we must inspect the last block
    only, because it corresponds to the final geometry.

    Returns ``(min_freq_cm-1, n_imag_strict)`` where ``min_freq_cm-1`` is the
    lowest vibrational mode after removing the six translational/rotational zero
    modes, and ``n_imag_strict`` counts frequencies below
    ``-SMALL_IMAG_THRESHOLD`` in that final vibrational subset.
    """
    try:
        lines = out_path.read_text(errors="ignore").splitlines()
    except FileNotFoundError:
        return (None, 0)

    freq_blocks: list[list[tuple[int, float]]] = []
    current_block: list[tuple[int, float]] | None = None

    for line in lines:
        if "VIBRATIONAL FREQUENCIES" in line:
            current_block = []
            continue

        if current_block is None:
            continue

        match = re.match(r"\s*(\d+):\s+(-?\d+\.\d+)\s+cm\*\*-1", line)
        if match:
            mode_idx = int(match.group(1))
            freq = float(match.group(2))
            current_block.append((mode_idx, freq))
            continue

        if current_block and line.strip().startswith("------------"):
            freq_blocks.append(current_block)
            current_block = None

    if current_block:
        freq_blocks.append(current_block)

    if not freq_blocks:
        return (None, 0)

    final_block = freq_blocks[-1]
    vibrational_freqs = [freq for mode_idx, freq in final_block if mode_idx >= 6]

    if not vibrational_freqs:
        return (None, 0)

    min_freq = min(vibrational_freqs)
    n_imag_strict = sum(1 for freq in vibrational_freqs if freq < -SMALL_IMAG_THRESHOLD)
    return (min_freq, n_imag_strict)


def write_csv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    """Write CSV with UTF-8 encoding."""
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


# ----------------------------- pipeline commands -----------------------------

def make_starts(root: Path) -> None:
    """Generate starting geometries for B6 cluster."""
    starts_dir = root / "starts"
    ensure_directory(starts_dir)
    count = 0
    for d in DISTANCES:
        # ring
        ring_coords = generate_ring6(d)
        fname = f"ring6_d{d:.2f}.xyz"
        write_xyz(starts_dir / fname, ring_coords)
        count += 1
        # zigzag chain
        zig_coords = generate_zigzag_chain6(d)
        fname = f"zigzag_chain6_d{d:.2f}.xyz"
        write_xyz(starts_dir / fname, zig_coords)
        count += 1
        # random structures
        for i in range(1, N_RANDOM_PER_DISTANCE + 1):
            r_coords = generate_random6(d, seed=int(d * 100) * 1000 + i)
            fname = f"random_d{d:.2f}_{i:03d}.xyz"
            write_xyz(starts_dir / fname, r_coords)
            count += 1
    print(f"Сгенерировано стартовых структур: {count}")


def make_xtb_inputs(root: Path) -> None:
    """Create xTB input files for each starting geometry and multiplicity."""
    # Load settings
    cfg = json.load(open(root / "settings.json", "r"))
    xtb_nprocs = cfg.get("xtb_nprocs", 1)
    maxcore_mb = cfg.get("maxcore_mb", 2000)
    starts_dir = root / "starts"
    jobs_xtb = root / "jobs" / "01_xtb"
    # ensure directories for each multiplicity
    for m in [1, 3]:
        ensure_directory(jobs_xtb / f"mult_{m}")
    # iterate through .xyz
    count = 0
    for xyz_file in sorted(starts_dir.glob("*.xyz")):
        base = xyz_file.stem  # e.g. ring6_d1.40
        for m in [1, 3]:
            out_dir = jobs_xtb / f"mult_{m}"
            inp_path = out_dir / f"{base}_m{m}.inp"
            # relative path from input dir to starts dir: ../../../starts/<xyz>
            rel_xyz = Path("../../../starts") / xyz_file.name
            lines = []
            lines.append("! GFN2-xTB TightSCF TightOpt")
            lines.append("")
            lines.append("%pal")
            lines.append(f"  nprocs {xtb_nprocs}")
            lines.append("end")
            lines.append("")
            lines.append(f"%maxcore {maxcore_mb}")
            lines.append("")
            lines.append(f"* xyzfile 0 {m} {rel_xyz.as_posix()}")
            inp_path.write_text("\n".join(lines) + "\n")
            count += 1
    print(f"Созданы input‑файлы xTB: {count}")


def rank_xtb(root: Path) -> None:
    """Parse all xTB outputs and select top candidates for DFT."""
    jobs_xtb = root / "jobs" / "01_xtb"
    results_dir = root / "results"
    ensure_directory(results_dir)
    records: list[dict] = []
    for out_file in jobs_xtb.rglob("*.out"):
        energy = parse_orca_energy(out_file)
        if energy is None:
            continue
        inp_name = out_file.stem  # e.g. ring6_d1.50_m1
        # base name before _m
        m_match = re.match(r"(.+)_m(\d+)$", inp_name)
        if not m_match:
            continue
        base_name, mult = m_match.group(1), int(m_match.group(2))
        records.append({
            "base": base_name,
            "multiplicity": mult,
            "energy_Eh": energy,
            "out_file": str(out_file.relative_to(root)),
        })
    # write all results
    ranked_rows = sorted(records, key=lambda r: r["energy_Eh"])
    write_csv(
        results_dir / "xtb_ranked_all.csv",
        ["base", "multiplicity", "energy_Eh", "out_file"],
        ranked_rows,
    )
    write_csv(
        results_dir / "xtb_ranked_all_ru.csv",
        ["структура", "мультиплетность", "энергия_Eh", "выходной_файл"],
        [
            {
                "структура": row["base"],
                "мультиплетность": row["multiplicity"],
                "энергия_Eh": row["energy_Eh"],
                "выходной_файл": row["out_file"],
            }
            for row in ranked_rows
        ],
    )
    # group by base and pick best multiplicity (lowest energy)
    best_by_base = {}
    for rec in records:
        base = rec["base"]
        if base not in best_by_base or rec["energy_Eh"] < best_by_base[base]["energy_Eh"]:
            best_by_base[base] = rec
    # sort by energy and select top N
    top_candidates = sorted(best_by_base.values(), key=lambda r: r["energy_Eh"])[:TOP_N_FOR_DFT]
    # write candidates
    write_csv(
        results_dir / "xtb_top_for_dft.csv",
        ["base", "multiplicity", "energy_Eh", "out_file"],
        top_candidates,
    )
    write_csv(
        results_dir / "xtb_top_for_dft_ru.csv",
        ["структура", "мультиплетность", "энергия_Eh", "выходной_файл"],
        [
            {
                "структура": row["base"],
                "мультиплетность": row["multiplicity"],
                "энергия_Eh": row["energy_Eh"],
                "выходной_файл": row["out_file"],
            }
            for row in top_candidates
        ],
    )
    print(f"Отобрано кандидатов для DFT: {len(top_candidates)} (из {len(best_by_base)})")


def make_dft_inputs(root: Path) -> None:
    """Create DFT (r2SCAN‑3c) input files from top xTB candidates."""
    cfg = json.load(open(root / "settings.json", "r"))
    dft_nprocs = cfg.get("dft_nprocs", 8)
    maxcore_mb = cfg.get("maxcore_mb", 2000)
    # read candidates
    results_dir = root / "results"
    top_path = results_dir / "xtb_top_for_dft.csv"
    if not top_path.exists():
        print("Файл xtb_top_for_dft.csv не найден. Сначала выполните rank-xtb.")
        return
    rows = list(csv.DictReader(open(top_path, "r", encoding="utf-8")))
    jobs_dft = root / "jobs" / "02_r2scan"
    ensure_directory(jobs_dft)
    count = 0
    for row in rows:
        base = row["base"]
        mult = int(row["multiplicity"])
        inp_name = f"{base}_r2scan.inp"
        inp_path = jobs_dft / inp_name
        # relative path to the original xyz
        rel_xyz = Path("../../starts") / f"{base}.xyz"
        lines = []
        lines.append("! r2SCAN-3c TightOpt TightSCF")
        lines.append("")
        lines.append("%pal")
        lines.append(f"  nprocs {dft_nprocs}")
        lines.append("end")
        lines.append("")
        lines.append(f"%maxcore {maxcore_mb}")
        lines.append("")
        lines.append(f"* xyzfile 0 {mult} {rel_xyz.as_posix()}")
        inp_path.write_text("\n".join(lines) + "\n")
        count += 1
    print(f"Созданы input‑файлы DFT: {count}")


def make_numfreq_inputs(root: Path) -> None:
    """Create NumFreq input files for each successful DFT calculation."""
    cfg = json.load(open(root / "settings.json", "r"))
    dft_nprocs = cfg.get("dft_nprocs", 8)
    maxcore_mb = cfg.get("maxcore_mb", 2000)
    jobs_dft = root / "jobs" / "02_r2scan"
    jobs_freq = root / "jobs" / "03_numfreq"
    ensure_directory(jobs_freq)
    count = 0
    # iterate through dft outputs to determine multiplicity and base name
    for out_path in jobs_dft.glob("*.out"):
        # only consider successful DFT calculations
        if not out_path.exists():
            continue
        if "ORCA TERMINATED NORMALLY" not in out_path.read_text(errors="ignore"):
            continue
        inp_name = out_path.stem  # e.g. ring6_d1.50_m1_r2scan
        # derive base and multiplicity from xtb path
        m = re.match(r"(.+)_r2scan", inp_name)
        if not m:
            continue
        base = m.group(1)
        # locate multiplicity used in DFT by reading corresponding input file
        inp_file = jobs_dft / f"{inp_name}.inp"
        mult = 1
        if inp_file.exists():
            for line in inp_file.read_text().splitlines():
                m_line = re.search(r"\*\s+xyzfile\s+0\s+(\d+)\s", line)
                if m_line:
                    mult = int(m_line.group(1))
                    break
        # locate an .xyz file generated by ORCA in DFT job dir
        xyz_candidates = list(out_path.parent.glob(f"{base}_r2scan*.xyz"))
        if not xyz_candidates:
            # fallback to original xyz
            rel_xyz = Path("../../starts") / f"{base}.xyz"
        else:
            # pick the first candidate
            rel_xyz = Path("../../jobs/02_r2scan") / xyz_candidates[0].name
        # create freq input
        inp_freq_name = f"{base}_r2scan_numfreq.inp"
        inp_freq_path = jobs_freq / inp_freq_name
        lines = []
        lines.append("! r2SCAN-3c NumFreq TightSCF")
        lines.append("")
        lines.append("%pal")
        lines.append(f"  nprocs {dft_nprocs}")
        lines.append("end")
        lines.append("")
        lines.append(f"%maxcore {maxcore_mb}")
        lines.append("")
        lines.append(f"* xyzfile 0 {mult} {rel_xyz.as_posix()}")
        inp_freq_path.write_text("\n".join(lines) + "\n")
        count += 1
    print(f"Созданы input‑файлы NumFreq: {count}")


def final_report(root: Path) -> None:
    """Compile final report summarising DFT energies and frequency analysis."""
    results_dir = root / "results"
    ensure_directory(results_dir)
    jobs_dft = root / "jobs" / "02_r2scan"
    jobs_freq = root / "jobs" / "03_numfreq"
    # gather DFT energies
    dft_energies: dict[str, float] = {}
    dft_mults: dict[str, int] = {}
    for out_file in jobs_dft.glob("*.out"):
        base = re.sub(r"_r2scan$", "", out_file.stem)
        energy = parse_orca_energy(out_file)
        if energy is None:
            continue
        dft_energies[base] = energy
        # parse multiplicity from input
        inp = jobs_dft / f"{out_file.stem}.inp"
        mult = 1
        if inp.exists():
            for line in inp.read_text().splitlines():
                m = re.search(r"\*\s+xyzfile\s+0\s+(\d+)\s", line)
                if m:
                    mult = int(m.group(1))
                    break
        dft_mults[base] = mult
    if not dft_energies:
        print("Не найдено успешных DFT‑результатов")
        return
    # min energy for relative energies
    min_energy = min(dft_energies.values())
    # gather frequency info
    freq_info: dict[str, tuple[float | None, int]] = {}
    for out_file in jobs_freq.glob("*.out"):
        base = re.sub(r"_r2scan_numfreq$", "", out_file.stem)
        freq_info[base] = parse_min_frequency(out_file)
    # write full report
    report_rows = []
    for base, energy in sorted(dft_energies.items(), key=lambda kv: kv[1]):
        mult = dft_mults.get(base, 1)
        rel_kjmol = (energy - min_energy) * EH_TO_KJMOL
        min_freq, n_imag = freq_info.get(base, (None, 0))
        # determine status
        if min_freq is None:
            status = "NO_FREQ"
        elif n_imag == 0 and min_freq >= 0.0:
            status = "OK_NO_IMAG"
        elif n_imag == 0 and min_freq < 0.0:
            status = "TINY_NEG_ONLY"
        else:
            status = "REJECT_IMAG"
        report_rows.append({
            "base": base,
            "multiplicity": mult,
            "dft_energy_Eh": energy,
            "dft_energy_rel_kJmol": rel_kjmol,
            "min_freq_cm-1": min_freq if min_freq is not None else "",
            "n_imag_strict": n_imag,
            "status": status,
        })
    write_csv(
        results_dir / "final_numfreq_report.csv",
        ["base", "multiplicity", "dft_energy_Eh", "dft_energy_rel_kJmol", "min_freq_cm-1", "n_imag_strict", "status"],
        report_rows,
    )
    write_csv(
        results_dir / "final_numfreq_report_ru.csv",
        [
            "структура",
            "мультиплетность",
            "энергия_DFT_Eh",
            "относительная_энергия_кДж_моль",
            "минимальная_частота_см-1",
            "число_мнимых_частот",
            "статус",
        ],
        [
            {
                "структура": row["base"],
                "мультиплетность": row["multiplicity"],
                "энергия_DFT_Eh": row["dft_energy_Eh"],
                "относительная_энергия_кДж_моль": row["dft_energy_rel_kJmol"],
                "минимальная_частота_см-1": row["min_freq_cm-1"],
                "число_мнимых_частот": row["n_imag_strict"],
                "статус": STATUS_LABELS_RU.get(row["status"], row["status"]),
            }
            for row in report_rows
        ],
    )
    # filter good structures
    good_rows = [r for r in report_rows if r["status"] == "OK_NO_IMAG"]
    write_csv(
        results_dir / "final_good_no_imag.csv",
        ["base", "multiplicity", "dft_energy_Eh", "dft_energy_rel_kJmol", "min_freq_cm-1", "n_imag_strict", "status"],
        good_rows,
    )
    write_csv(
        results_dir / "final_good_no_imag_ru.csv",
        [
            "структура",
            "мультиплетность",
            "энергия_DFT_Eh",
            "относительная_энергия_кДж_моль",
            "минимальная_частота_см-1",
            "число_мнимых_частот",
            "статус",
        ],
        [
            {
                "структура": row["base"],
                "мультиплетность": row["multiplicity"],
                "энергия_DFT_Eh": row["dft_energy_Eh"],
                "относительная_энергия_кДж_моль": row["dft_energy_rel_kJmol"],
                "минимальная_частота_см-1": row["min_freq_cm-1"],
                "число_мнимых_частот": row["n_imag_strict"],
                "статус": STATUS_LABELS_RU.get(row["status"], row["status"]),
            }
            for row in good_rows
        ],
    )
    # produce summary
    summary_lines = []
    summary_lines.append("Финальный отчёт по расчётам B6\n")
    summary_lines.append(f"Всего структур после DFT: {len(report_rows)}\n")
    summary_lines.append(f"Структур без мнимых частот: {len(good_rows)}\n")
    if good_rows:
        best = min(good_rows, key=lambda r: r["dft_energy_Eh"])
        summary_lines.append("\nНаиболее стабильная структура среди полученных:\n")
        summary_lines.append(f"  Структура: {best['base']}\n")
        summary_lines.append(f"  Спиновая мультиплетность: {best['multiplicity']}\n")
        summary_lines.append(f"  Энергия (Eh): {best['dft_energy_Eh']:.6f}\n")
        summary_lines.append(f"  Энергия относительно минимума (кДж/моль): {best['dft_energy_rel_kJmol']:.2f}\n")
        summary_lines.append(f"  Минимальная колебательная частота (см⁻¹): {best['min_freq_cm-1']:.2f}\n")
    else:
        summary_lines.append("\nНе найдено структур без мнимых частот.\n")
    summary_text = "".join(summary_lines)
    (results_dir / "final_summary.txt").write_text(summary_text, encoding="utf-8")
    (results_dir / "final_summary_ru.txt").write_text(summary_text, encoding="utf-8")
    print("Финальный отчёт создан. См. results/final_summary.txt")


def main():
    parser = argparse.ArgumentParser(description="ORCA B6 pipeline")
    parser.add_argument("command", choices=[
        "make-starts", "make-xtb-inputs", "rank-xtb",
        "make-dft-inputs", "make-numfreq-inputs", "final-report"
    ], help="Команда для выполнения")
    args = parser.parse_args()

    root = Path(__file__).resolve().parent

    if args.command == "make-starts":
        make_starts(root)
    elif args.command == "make-xtb-inputs":
        make_xtb_inputs(root)
    elif args.command == "rank-xtb":
        rank_xtb(root)
    elif args.command == "make-dft-inputs":
        make_dft_inputs(root)
    elif args.command == "make-numfreq-inputs":
        make_numfreq_inputs(root)
    elif args.command == "final-report":
        final_report(root)
    else:
        print(f"Неизвестная команда: {args.command}")


if __name__ == "__main__":
    main()
