"""Compare the numerical outputs of two SIRIO runs.

Usage:
    python tools/compare_outputs.py OLD_DIR NEW_DIR [--rtol 1e-6] [--all]

OLD_DIR and NEW_DIR are run directories (each containing an OUTPUT/ folder, as
written by tools/reference_run.sh) or OUTPUT/ folders themselves.

Files are matched by their path, after removing the parts of the file names
that depend on the results (planetary field value, efficiency range), so that
a run still matches when, e.g., the planetary field changes.

For every CSV column and every number in the TXT summaries the script reports
the ratio NEW/OLD (median, min and max over the rows) and changes in the
number of NaN values. Only differences larger than --rtol are listed, unless
--all is given.
"""
import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

NUMBER = re.compile(r'[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?')


def normalise(name):
    """Remove result-dependent parts of a SIRIO output file name."""
    name = re.sub(r'Bplanet\[[^\]]*\]', 'Bplanet[*]', name)
    name = re.sub(r'-\d\.\de[-+]\d\d-\d\.\de[-+]\d\d-', '-BETA-', name)
    return name


def collect(run_dir):
    root = Path(run_dir)
    if (root / 'OUTPUT').is_dir():
        root = root / 'OUTPUT'
    files = {}
    for path in root.rglob('*'):
        if path.suffix in ('.csv', '.txt') and path.is_file():
            files[normalise(str(path.relative_to(root)))] = path
    return files


def ratio_stats(old, new):
    """Return (n_differing, median, min, max) of new/old over finite pairs."""
    old = np.asarray(old, dtype=float)
    new = np.asarray(new, dtype=float)
    ok = np.isfinite(old) & np.isfinite(new) & (old != 0)
    if not ok.any():
        return 0, np.nan, np.nan, np.nan
    r = new[ok] / old[ok]
    return ok.sum(), np.median(r), r.min(), r.max()


def compare_csv(old_path, new_path, rtol, show_all):
    old = pd.read_csv(old_path)
    new = pd.read_csv(new_path)
    lines = []
    if len(old) != len(new):
        return [f'    number of rows changed: {len(old)} -> {len(new)}']
    for col in old.columns:
        if col.startswith('Unnamed') or col not in new.columns:
            continue
        if not (pd.api.types.is_numeric_dtype(old[col]) and pd.api.types.is_numeric_dtype(new[col])):
            continue
        n, med, lo, hi = ratio_stats(old[col], new[col])
        nan_old = int(old[col].isna().sum())
        nan_new = int(new[col].isna().sum())
        changed = (np.isfinite(lo) and (abs(lo - 1) > rtol or abs(hi - 1) > rtol)) or nan_old != nan_new
        if changed or show_all:
            text = f'    {col:30s} NEW/OLD median {med:.4g}  [min {lo:.4g}, max {hi:.4g}]'
            if nan_old != nan_new:
                text += f'  NaN: {nan_old} -> {nan_new}'
            lines.append(text)
    missing = [c for c in old.columns if c not in new.columns and not c.startswith('Unnamed')]
    added = [c for c in new.columns if c not in old.columns and not c.startswith('Unnamed')]
    if missing:
        lines.append(f'    columns only in OLD: {missing}')
    if added:
        lines.append(f'    columns only in NEW: {added}')
    return lines


def parse_txt(path):
    """Map 'label' -> list of numbers, for every line of a TXT summary."""
    values = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith('#'):
            continue
        for sep in ('=', ':'):
            if sep in line:
                label, rest = line.split(sep, 1)
                nums = [float(x) for x in NUMBER.findall(rest)]
                if nums:
                    values[label.strip()] = nums
                break
    return values


def compare_txt(old_path, new_path, rtol, show_all):
    old = parse_txt(old_path)
    new = parse_txt(new_path)
    lines = []
    for label, old_nums in old.items():
        new_nums = new.get(label)
        if new_nums is None:
            lines.append(f'    {label}: only in OLD')
            continue
        if len(new_nums) != len(old_nums):
            lines.append(f'    {label}: {old_nums} -> {new_nums}')
            continue
        diff = any(not np.isclose(a, b, rtol=rtol, atol=0, equal_nan=True) for a, b in zip(old_nums, new_nums))
        if diff or show_all:
            lines.append(f'    {label}: {old_nums} -> {new_nums}')
    return lines


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('old_dir')
    parser.add_argument('new_dir')
    parser.add_argument('--rtol', type=float, default=1e-6, help='relative tolerance (default 1e-6)')
    parser.add_argument('--all', action='store_true', help='also list values that did not change')
    args = parser.parse_args()

    old_files = collect(args.old_dir)
    new_files = collect(args.new_dir)
    if not old_files or not new_files:
        sys.exit('No output files found; check the directories.')

    n_changed = 0
    for key in sorted(set(old_files) | set(new_files)):
        if key not in new_files:
            print(f'ONLY IN OLD: {key}')
            continue
        if key not in old_files:
            print(f'ONLY IN NEW: {key}')
            continue
        compare = compare_csv if key.endswith('.csv') else compare_txt
        lines = compare(old_files[key], new_files[key], args.rtol, args.all)
        if lines:
            n_changed += 1
            print(key)
            print('\n'.join(lines))
    print(f'\n{n_changed} of {len(set(old_files) & set(new_files))} matched files differ (rtol = {args.rtol:g}).')


if __name__ == '__main__':
    main()
