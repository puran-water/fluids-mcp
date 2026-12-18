"""The minimum chromium content per stainless grade, from the ASTM A240 composition limits, as the house rules.

HOUSE-STAINLESS-MIN-CHROMIUM-PER-GRADE-A240-20261204 (house ruling, 2026-12-04): the house
holds the minimum Cr (wt %) per stainless grade, each row read from the ASTM A240 limits with its source and that
source's as-of date; a grade no accessible source gives is BASIS REQUIRED, never filled; a corrosion-tool input that
names a grade and gives less Cr than its minimum is refused; no single floor across grades.

The table is ``data/stainless_min_chromium.csv``: one row per UNS, ``names`` (``;``-separated) the names a caller may
give for it, matched after NAME_FOLD (case, spaces, hyphens and underscores ignored).
"""
from __future__ import annotations
import csv
import math
import re
from functools import lru_cache
from pathlib import Path
from typing import Any
__all__ = ['MIN_CHROMIUM_RULING_ID', 'MIN_CHROMIUM_RULE', 'TABLE_PATH', 'BASIS_REQUIRED', 'ChromiumBelowGradeMinimum', 'fold_name', 'table', 'grade_row', 'minimum_chromium', 'check_chromium']
MIN_CHROMIUM_RULING_ID = 'HOUSE-STAINLESS-MIN-CHROMIUM-PER-GRADE-A240-20261204'
TABLE_PATH = Path(__file__).resolve().parent / 'data' / 'stainless_min_chromium.csv'
BASIS_REQUIRED = 'BASIS REQUIRED'
MIN_CHROMIUM_RULE = "[CODE] house_standards.stainless_min_chromium.MIN_CHROMIUM_RULE: a corrosion-tool input that names a stainless grade and gives a chromium content below that grade's ASTM A240 minimum (data/stainless_min_chromium.csv, each row with its source and as-of date) is refused (ChromiumBelowGradeMinimum); a grade the table holds as BASIS REQUIRED, or does not hold, is not judged and says so; no single floor across grades (" + MIN_CHROMIUM_RULING_ID + ')'
NAME_FOLD = re.compile('[\\s\\-_]+')

class ChromiumBelowGradeMinimum(ValueError):
    """A chromium content below the named grade's minimum (MIN_CHROMIUM_RULE)."""

def fold_name(name: Any) -> str:
    return NAME_FOLD.sub('', str(name or '')).upper()

@lru_cache(maxsize=1)
def table() -> tuple[dict, ...]:
    """The table's rows, each with ``min_cr`` (a float, or None where BASIS REQUIRED). A row that states a status other
    than ``sourced`` / BASIS REQUIRED, a sourced row without a finite minimum, URL and as-of date, or a name two rows
    claim, raises ValueError (the table is refused whole, never read in part)."""
    rows, seen = ([], {})
    with TABLE_PATH.open(newline='', encoding='utf-8') as handle:
        for line, row in enumerate(csv.DictReader(handle), start=2):
            status = row.get('status')
            if status == 'sourced':
                try:
                    value = float(row['min_cr_wt_pct'])
                except (TypeError, ValueError):
                    raise ValueError(f'{TABLE_PATH.name} line {line}: a sourced row needs a numeric minimum') from None
                if not math.isfinite(value) or value <= 0 or (not row.get('source_url')) or (not row.get('retrieved')):
                    raise ValueError(f'{TABLE_PATH.name} line {line}: a sourced row needs a positive minimum, its source URL and its as-of date')
            elif status == BASIS_REQUIRED and row.get('min_cr_wt_pct') == BASIS_REQUIRED:
                value = None
            else:
                raise ValueError(f'{TABLE_PATH.name} line {line}: status {status!r} with minimum {row.get('min_cr_wt_pct')!r} is neither sourced nor BASIS REQUIRED')
            names = [fold_name(n) for n in str(row.get('names') or '').split(';') if fold_name(n)]
            for name in names:
                if name in seen:
                    raise ValueError(f"{TABLE_PATH.name} line {line}: the name {name} is also line {seen[name]}'s")
                seen[name] = line
            rows.append({**row, 'min_cr': value, 'folded_names': tuple(names)})
    return tuple(rows)

def grade_row(grade: Any) -> dict | None:
    """The table row a grade name (or UNS) folds to, else None."""
    key = fold_name(grade)
    if not key:
        return None
    return next((row for row in table() if key in row['folded_names']), None)

def minimum_chromium(grade: Any) -> dict:
    """``{"grade", "uns", "min_cr_wt_pct", "status", "source", "retrieved", "rule"}`` for a named grade; status
    ``sourced``, BASIS REQUIRED (the table holds the grade without a sourced limit) or ``not_in_table``."""
    row = grade_row(grade)
    if row is None:
        return {'grade': str(grade), 'uns': None, 'min_cr_wt_pct': None, 'status': 'not_in_table', 'source': f'{BASIS_REQUIRED}: {grade!r} is not a grade of the house minimum-chromium table', 'retrieved': None, 'rule': MIN_CHROMIUM_RULE}
    source = f'{row['source_title']} ({row['source_url']}; {row['a240_citation']}; retrieved {row['retrieved']})' if row['min_cr'] is not None else row['note']
    return {'grade': row['grade'], 'uns': row['uns'], 'min_cr_wt_pct': row['min_cr'], 'status': row['status'], 'source': source, 'retrieved': row['retrieved'], 'rule': MIN_CHROMIUM_RULE}

def check_chromium(grade: Any, cr_wt_pct: Any) -> dict:
    """MIN_CHROMIUM_RULE: raise ChromiumBelowGradeMinimum where ``grade`` names a sourced row and ``cr_wt_pct`` is below
    its minimum; else return minimum_chromium(grade) with ``verdict`` ``meets`` or ``not_judged``. A non-finite or
    non-numeric content raises ValueError."""
    if isinstance(cr_wt_pct, bool) or not isinstance(cr_wt_pct, (int, float)) or (not math.isfinite(float(cr_wt_pct))):
        raise ValueError(f'the chromium content {cr_wt_pct!r} is not a finite number')
    found = minimum_chromium(grade)
    floor = found['min_cr_wt_pct']
    if floor is None:
        return {**found, 'verdict': 'not_judged'}
    if float(cr_wt_pct) < floor:
        raise ChromiumBelowGradeMinimum(f'Cr {float(cr_wt_pct):g} wt% is below the {found['grade']} ({found['uns']}) minimum of {floor:g} wt% (ASTM A240 composition limits, {found['source']}; {MIN_CHROMIUM_RULING_ID})')
    return {**found, 'verdict': 'meets'}
