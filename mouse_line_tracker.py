#!/usr/bin/env python3
"""
Mouse line refresh tracker for MCMS "RepAllMice" CSV exports.

Usage:
    python mouse_line_tracker.py                 # uses the newest CSV in this folder
    python mouse_line_tracker.py export.csv      # or name a file
Options:
    --out FOLDER        where to write the reports (default: results)
    --since YYYY-MM-DD  only report mice born on/after this date (default: all)
    --exclude A B ...   colony prefixes to leave out of the report

Colonies in which every animal is wild type (stock colonies such as a C57BL/6J
breeding colony) are detected automatically and not reported as lines; they are
still used to trace ancestry.

Produces:
    Mouse_line_tracker_<date>.xlsx   - summary, breeders, pairings, refresh history, all mice
    Mouse_line_pedigrees_<date>.pdf  - one breeding tree per line (needs Graphviz 'dot' installed)

Requires: pandas, numpy, openpyxl. Graphviz is optional (trees are skipped without it).

Metrics (computed on the FULL pedigree in the export, all years and all colonies,
so ancestry before the reporting window is still counted):
  * F (Wright's inbreeding coefficient) from the pedigree, tabular kinship method.
    Founders and parents missing from the export are assumed unrelated and non-inbred,
    so F measures inbreeding *since those founders*.
  * Drift generations: average number of in-colony generations the mouse's genome has
    passed through since it left fresh wild-type stock. Fresh WT import = 0;
    offspring = 1 + (sire + dam) / 2. Pure intercrossing adds 1 per generation;
    each backcross to fresh WT roughly halves it (10 -> 6 -> 4 -> 3).
  * Generations since last backcross: 1 + min(sire, dam). Resets to 1 on any cross to
    fresh WT; the simple "how many generations since we last outcrossed" count.
"""
import argparse
import re
import sys
import shutil
import subprocess
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

# ----------------------------------------------------------------- settings
WT_GENOTYPES = {"WT", "Wildtype", "Wild type", "wt"}
DRIFT_AMBER, DRIFT_RED = 5, 10      # JAX: refresh every 5-10 generations
F_AMBER, F_RED = 0.375, 0.5         # F after 2 / 3 consecutive generations of full-sib mating
# --------------------------------------------------------------------------


def parse_date(s):
    return pd.to_datetime(s, format="%d-%b-%Y", errors="coerce")


def litter_id(name):
    m = re.match(r"^([A-Z]+\d+)\.(\d+)[a-z]+$", str(name))
    return (m.group(1), f"{m.group(1)}.{m.group(2)}") if m else (None, None)


def load(csv_path):
    df = pd.read_csv(csv_path, dtype=str)
    df.columns = [c.strip() for c in df.columns]
    df["Animal Name"] = df["Animal Name"].str.strip()
    for c in ["Birth Date", "Death Date", "Arrival Date", "Created Date", "Current Mating Start Date"]:
        if c in df:
            df[c + "_dt"] = parse_date(df[c])
    df["dob"] = df["Birth Date_dt"].fillna(df["Arrival Date_dt"]).fillna(df["Created Date_dt"])
    return df


def build_pedigree(df):
    """Return node table (one row per animal incl. placeholders) in topological order."""
    rec = df.set_index("Animal Name")
    nodes = {}
    for name, r in rec.iterrows():
        s, d = r.get("Father Name"), r.get("Mother Name")
        s = s.strip() if isinstance(s, str) and s.strip() else None
        d = d.strip() if isinstance(d, str) and d.strip() else None
        nodes[name] = dict(sire=s, dam=d, in_export=True)
    # placeholders for parents not in export
    for name in list(nodes):
        for p in (nodes[name]["sire"], nodes[name]["dam"]):
            if p and p not in nodes:
                nodes[p] = dict(sire=None, dam=None, in_export=False)
    # founder classification
    for name, n in nodes.items():
        if n["sire"] or n["dam"]:
            n["kind"] = "bred"
        elif not n["in_export"]:
            n["kind"] = "not_in_export"
        else:
            g = str(rec.at[name, "Genotype"]).strip()
            n["kind"] = "fresh_wt" if g in WT_GENOTYPES else "founder_no_parents"
    # topological order (parents before offspring); break any cycles defensively
    order, state = [], {}

    def visit(x):
        stack = [(x, False)]
        while stack:
            v, done = stack.pop()
            if done:
                state[v] = 2
                order.append(v)
                continue
            if state.get(v):
                continue
            state[v] = 1
            stack.append((v, True))
            for p in (nodes[v]["sire"], nodes[v]["dam"]):
                if p and not state.get(p):
                    stack.append((p, False))

    for v in nodes:
        if not state.get(v):
            visit(v)
    idx = {v: i for i, v in enumerate(order)}
    for v in order:  # drop parent links that point forward (data errors / cycles)
        for k in ("sire", "dam"):
            p = nodes[v][k]
            if p and idx[p] >= idx[v]:
                nodes[v][k] = None
    return nodes, order, idx


def compute_metrics(nodes, order, idx):
    n = len(order)
    K = np.zeros((n, n), dtype=np.float64)  # kinship matrix
    F = np.zeros(n)
    drift = np.zeros(n)
    since_bx = np.zeros(n)
    lower_bound = np.zeros(n, dtype=bool)
    depth = np.zeros(n, dtype=int)  # generations of known ancestry (max)
    for i, v in enumerate(order):
        s, d = nodes[v]["sire"], nodes[v]["dam"]
        si = idx[s] if s else None
        di = idx[d] if d else None
        if si is not None and di is not None:
            F[i] = K[si, di]
            K[i, :i] = 0.5 * (K[si, :i] + K[di, :i])
        elif si is not None or di is not None:
            p = si if si is not None else di
            K[i, :i] = 0.5 * K[p, :i]
        K[:i, i] = K[i, :i]
        K[i, i] = 0.5 * (1 + F[i])
        kind = nodes[v]["kind"]
        if si is None and di is None:
            drift[i] = since_bx[i] = 0
            lower_bound[i] = kind != "fresh_wt"
            depth[i] = 0
        else:
            ps = [p for p in (si, di) if p is not None]
            drift[i] = 1 + np.mean([drift[p] for p in ps]) if len(ps) == 2 else 1 + drift[ps[0]]
            m = min(since_bx[p] for p in ps)
            since_bx[i] = 1 + m
            lower_bound[i] = any(lower_bound[p] for p in ps)
            depth[i] = 1 + max(depth[p] for p in ps)
    return K, F, drift, since_bx, lower_bound, depth


def stock_colonies(df):
    """Colonies in which every animal is wild type (blank genotypes count as WT)."""
    g = df["Genotype"].fillna("WT").str.strip()
    is_wt = g.isin(WT_GENOTYPES)
    return set(is_wt.groupby(df["Colony Prefix"]).all().loc[lambda x: x].index)


def find_csv(folders):
    """Newest MCMS export in the given folders (prefers names containing 'RepAllMice')."""
    files = []
    for f in folders:
        files += [p for p in Path(f).glob("*.csv") if p.is_file()]
    files = list(dict.fromkeys(p.resolve() for p in files))
    if not files:
        return None, 0
    mcms = [p for p in files if "repallmice" in p.name.lower()]
    pool = mcms or files
    return max(pool, key=lambda p: p.stat().st_mtime), len(pool)


def analyse(csv_path, since=None, exclude=()):
    df = load(csv_path)
    nodes, order, idx = build_pedigree(df)
    K, F, drift, since_bx, lb, depth = compute_metrics(nodes, order, idx)
    met = pd.DataFrame({
        "Animal Name": order,
        "F": F, "Drift gens": drift, "Gens since backcross": since_bx,
        "Unknown ancestry": lb, "Known gens of ancestry": depth,
        "kind": [nodes[v]["kind"] for v in order],
    })
    mice = df.merge(met, on="Animal Name", how="left")
    mice["Line"] = mice["Colony Prefix"]
    mice["Mating ID"], mice["Litter ID"] = zip(*mice["Animal Name"].map(litter_id))
    colony_of = df.set_index("Animal Name")["Colony Prefix"].to_dict()
    mice["Sire line"] = mice["Father Name"].map(lambda x: colony_of.get(x, "not in export") if isinstance(x, str) else "")
    mice["Dam line"] = mice["Mother Name"].map(lambda x: colony_of.get(x, "not in export") if isinstance(x, str) else "")
    mice["Alive"] = mice["Life Status"].eq("Alive")
    stock = stock_colonies(df)
    excluded = stock | set(exclude)
    keep = ~mice["Line"].isin(excluded)
    if since:
        keep &= mice["dob"] >= pd.Timestamp(since)
    scope = mice[keep].copy()
    return dict(df=df, nodes=nodes, idx=idx, K=K, mice=mice, scope=scope,
                stock=stock, excluded=excluded, since=since, src=str(csv_path))


# ---------------------------------------------------------------- tables
def matings_table(A):
    """One row per sire x dam pair that produced offspring in a reported line."""
    s = A["scope"]
    allm = A["mice"].set_index("Animal Name")
    bred = s[s["Father Name"].notna() & s["Mother Name"].notna()]
    rows = []
    for (sire, dam), g in bred.groupby(["Father Name", "Mother Name"]):
        line = g["Line"].mode().iat[0]
        mid = g["Mating ID"].dropna()
        def info(x, col, default=""):
            return allm.at[x, col] if x in allm.index else default
        kinds = {p: A["nodes"][p]["kind"] for p in (sire, dam)}
        fresh = [p for p in (sire, dam) if kinds[p] == "fresh_wt"]
        rows.append({
            "Line": line,
            "Mating ID": mid.mode().iat[0] if len(mid) else "",
            "Sire": sire, "Sire line": info(sire, "Colony Prefix", "not in export"),
            "Dam": dam, "Dam line": info(dam, "Colony Prefix", "not in export"),
            "First litter": g["dob"].min(), "Last litter": g["dob"].max(),
            "Litters": g["Litter ID"].nunique() if g["Litter ID"].notna().any() else np.nan,
            "Offspring recorded": len(g),
            "Offspring alive": int(g["Alive"].sum()),
            "Offspring F": g["F"].iat[0],
            "Offspring drift gens": g["Drift gens"].iat[0],
            "Offspring gens since backcross": g["Gens since backcross"].iat[0],
            "Fresh WT parent": ", ".join(fresh),
            "Fresh WT background": ", ".join(str(info(p, "Genetic Background")) for p in fresh),
            "Sire drift gens": info(sire, "Drift gens", np.nan),
            "Dam drift gens": info(dam, "Drift gens", np.nan),
        })
    return pd.DataFrame(rows).sort_values(["Line", "First litter"])


def line_summary(A, matings):
    s, mice = A["scope"], A["mice"]
    rows = []
    for line, g in s.groupby("Line"):
        allg = mice[mice["Line"] == line]
        alive = allg[allg["Alive"]]
        if len(alive):
            ref, ref_label = alive, "Live mice"
        else:
            last = g["dob"].max()
            ref, ref_label = g[g["dob"] >= last - pd.Timedelta(days=60)], "Last litters (no live mice)"
        bred_ref = ref[ref["kind"] == "bred"]
        ref_m = bred_ref if len(bred_ref) else ref
        mt = matings[matings["Line"] == line]
        refresh = mt[mt["Fresh WT parent"] != ""]
        bgs = g["Genetic Background"].dropna()
        rows.append({
            "Line": line,
            "Colony name": g["Colony Name"].mode().iat[0],
            "Main background": bgs.mode().iat[0] if len(bgs) else "",
            "Mice": len(g),
            "Alive now": int(allg["Alive"].sum()),
            "Breeding pairs": len(mt),
            "First birth": g["dob"].min(),
            "Last birth": g["dob"].max(),
            "Assessed on": ref_label,
            "Max drift gens": ref_m["Drift gens"].max(),
            "Median drift gens": ref_m["Drift gens"].median(),
            "Max gens since backcross": ref_m["Gens since backcross"].max(),
            "Max F": ref_m["F"].max(),
            "Mean F": ref_m["F"].mean(),
            "Last fresh-WT cross (litter date)": refresh["Last litter"].max() if len(refresh) else pd.NaT,
            "Fresh-WT crosses": len(refresh),
            "Ancestry incomplete": "Yes" if ref_m["Unknown ancestry"].any() else "No",
        })
    return pd.DataFrame(rows).sort_values(["Alive now", "Line"], ascending=[False, True])


def breeders_and_pairs(A):
    mice, K, idx = A["mice"], A["K"], A["idx"]
    alive = mice[mice["Alive"] & ~mice["Line"].isin(A["excluded"])].copy()
    alive["Age (weeks)"] = ((pd.Timestamp(date.today()) - alive["dob"]).dt.days / 7).round(1)
    alive["Drift if crossed to fresh WT"] = 1 + alive["Drift gens"] / 2
    pairs = []
    for line, g in alive.groupby("Line"):
        males = g[g["Sex"] == "Male"]
        females = g[g["Sex"] == "Female"]
        for _, m in males.iterrows():
            for _, f in females.iterrows():
                i, j = idx[m["Animal Name"]], idx[f["Animal Name"]]
                if m["kind"] == "fresh_wt" and f["kind"] == "fresh_wt":
                    continue  # WT x WT gives no transgene carriers
                ms, md, fs, fd = m["Father Name"], m["Mother Name"], f["Father Name"], f["Mother Name"]
                ok = lambda x: isinstance(x, str)
                if f["Animal Name"] in (ms, md) or m["Animal Name"] in (fs, fd):
                    rel = "Parent-offspring"
                elif ok(ms) and ms == fs and md == fd:
                    rel = "Full sibs"
                elif (ok(ms) and ms == fs) or (ok(md) and md == fd):
                    rel = "Half sibs"
                else:
                    rel = ""
                pairs.append({
                    "Line": line, "Male": m["Animal Name"], "Male genotype": m["Genotype"],
                    "Male age (wk)": m["Age (weeks)"],
                    "Female": f["Animal Name"], "Female genotype": f["Genotype"],
                    "Female age (wk)": f["Age (weeks)"],
                    "Relationship": rel,
                    "Kinship": K[i, j],
                    "Pups' F": K[i, j],
                    "Pups' drift gens": 1 + (m["Drift gens"] + f["Drift gens"]) / 2,
                    "Pups' gens since backcross": 1 + min(m["Gens since backcross"], f["Gens since backcross"]),
                    "Current mating together": (isinstance(m["Current Mating"], str)
                                                and m["Current Mating"] == f["Current Mating"]),
                })
    pairs = pd.DataFrame(pairs)
    if len(pairs):
        pairs["Risk score"] = np.maximum(pairs["Pups' drift gens"] / DRIFT_RED, pairs["Pups' F"] / F_RED)
        pairs = pairs.sort_values(["Line", "Risk score", "Pups' drift gens"])
        pairs["Current mating together"] = pairs["Current mating together"].map({True: "Yes", False: ""})
    return alive, pairs


# ---------------------------------------------------------------- Excel
def write_excel(A, summary, matings, alive, pairs, out_xlsx):
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
    from openpyxl.formatting.rule import FormulaRule, ColorScaleRule
    from openpyxl.utils import get_column_letter
    from openpyxl.comments import Comment

    FONT = "Arial"
    hdr_fill = PatternFill("solid", fgColor="1F3864")
    hdr_font = Font(name=FONT, bold=True, color="FFFFFF")
    base = Font(name=FONT, size=10)
    inp_fill = PatternFill("solid", fgColor="FFFF00")
    blue = Font(name=FONT, size=10, color="0000FF", bold=True)
    RED = PatternFill("solid", fgColor="F8CBAD")
    AMB = PatternFill("solid", fgColor="FFE699")
    GRN = PatternFill("solid", fgColor="C6E0B4")
    GRY = PatternFill("solid", fgColor="D9D9D9")
    thin = Side(style="thin", color="BFBFBF")

    wb = Workbook()

    def table(ws, df, r0, formats=None, widths=None):
        formats = formats or {}
        for j, c in enumerate(df.columns, 1):
            cell = ws.cell(r0, j, c)
            cell.font, cell.fill = hdr_font, hdr_fill
            cell.alignment = Alignment(wrap_text=True, vertical="center")
        for i, row in enumerate(df.itertuples(index=False), r0 + 1):
            for j, v in enumerate(row, 1):
                if isinstance(v, float) and np.isnan(v):
                    v = None
                if v is pd.NaT:
                    v = None
                if isinstance(v, pd.Timestamp):
                    v = v.to_pydatetime()
                if isinstance(v, (np.bool_, bool)):
                    v = "Yes" if v else "No"
                if isinstance(v, np.generic):
                    v = v.item()
                c = ws.cell(i, j, v)
                c.font = base
                col = df.columns[j - 1]
                if col in formats:
                    c.number_format = formats[col]
                elif isinstance(v, (pd.Timestamp,)) or hasattr(v, "year"):
                    c.number_format = "dd-mmm-yyyy"
        ws.row_dimensions[r0].height = 42
        for j, c in enumerate(df.columns, 1):
            w = (widths or {}).get(c, max(10, min(40, int(df[c].astype(str).str.len().quantile(0.9) if len(df) else 10) + 2, len(c) + 2)))
            ws.column_dimensions[get_column_letter(j)].width = w
        ws.auto_filter.ref = f"A{r0}:{get_column_letter(len(df.columns))}{r0 + max(len(df), 1)}"
        ws.freeze_panes = ws.cell(r0 + 1, 2)
        return r0 + 1, r0 + len(df)

    f3 = "0.000"
    g1 = "0.0"

    # ---- Summary
    ws = wb.active
    ws.title = "Line summary"
    ws["A1"] = "Mouse line refresh tracker"
    ws["A1"].font = Font(name=FONT, size=14, bold=True)
    period = f"mice born since {A['since']}" if A["since"] else "all mice"
    stock = ", ".join(sorted(A["stock"])) or "none"
    other = ", ".join(sorted(A["excluded"] - A["stock"]))
    ws["A2"] = (f"Source: {Path(A['src']).name} | {period} | stock (all-WT) colonies not assessed: {stock}"
                + (f" | also excluded: {other}" if other else "") + f" | generated {date.today():%d-%b-%Y}")
    ws["A2"].font = Font(name=FONT, size=9, italic=True)
    ws["A4"], ws["B4"], ws["C4"] = "Thresholds (edit yellow cells)", "Amber at", "Red at"
    for c in ("A4", "B4", "C4"):
        ws[c].font = Font(name=FONT, bold=True)
    ws["A5"], ws["B5"], ws["C5"] = "Drift generations", DRIFT_AMBER, DRIFT_RED
    ws["A6"], ws["B6"], ws["C6"] = "Inbreeding coefficient F", F_AMBER, F_RED
    for c in ("B5", "C5", "B6", "C6"):
        ws[c].fill, ws[c].font = inp_fill, blue
    ws["B6"].number_format = ws["C6"].number_format = f3
    ws["D5"] = "JAX guidance: refresh by backcrossing to the inbred control strain every 5-10 generations (jax.org blog, 19 Apr 2018)"
    ws["D6"] = "F after consecutive full-sib matings from unrelated founders: 1 gen = 0.25, 2 = 0.375, 3 = 0.5, 4 = 0.59"
    for c in ("A5", "A6", "D5", "D6"):
        ws[c].font = Font(name=FONT, size=9)

    summ = summary.copy()
    summ.insert(1, "Status", "")
    summ.insert(2, "Action", "")
    r1, r2 = table(ws, summ, 8, formats={
        "Max drift gens": g1, "Median drift gens": g1, "Max gens since backcross": "0",
        "Max F": f3, "Mean F": f3, "First birth": "dd-mmm-yyyy", "Last birth": "dd-mmm-yyyy",
        "Last fresh-WT cross (litter date)": "dd-mmm-yyyy"},
        widths={"Colony name": 34, "Main background": 26, "Status": 12, "Action": 40, "Assessed on": 18})
    col = {c: get_column_letter(j) for j, c in enumerate(summ.columns, 1)}
    for r in range(r1, r2 + 1):
        dr, fm, al = f"{col['Max drift gens']}{r}", f"{col['Max F']}{r}", f"{col['Alive now']}{r}"
        st = f"{col['Status']}{r}"
        ws[st] = (f'=IF(OR({dr}>=$C$5,{fm}>=$C$6),"RED",IF(OR({dr}>=$B$5,{fm}>=$B$6),"AMBER","GREEN"))'
                  f'&IF({al}=0," (inactive)","")')
        ws[f"{col['Action']}{r}"] = (
            f'=IF({al}=0,"No live mice - check before reviving from cryo/other stock",'
            f'IF(LEFT({st},3)="RED","Refresh now: 2-3 backcrosses to fresh WT",'
            f'IF(LEFT({st},5)="AMBER","Plan a refresh; avoid sib/close matings","OK - keep avoiding close matings")))')
        ws[st].font = Font(name=FONT, size=10, bold=True)
        ws[f"{col['Action']}{r}"].font = base
    rng = f"A{r1}:{get_column_letter(len(summ.columns))}{r2}"
    ws.conditional_formatting.add(f"{col['Status']}{r1}:{col['Status']}{r2}",
                                  FormulaRule(formula=[f'ISNUMBER(SEARCH("inactive",{col["Status"]}{r1}))'], fill=GRY, stopIfTrue=True))
    for word, fill in (("RED", RED), ("AMBER", AMB), ("GREEN", GRN)):
        ws.conditional_formatting.add(f"{col['Status']}{r1}:{col['Status']}{r2}",
                                      FormulaRule(formula=[f'LEFT({col["Status"]}{r1},{len(word)})="{word}"'], fill=fill))
    ws[f"{col['Max drift gens']}8"].comment = Comment(
        "Average number of in-colony generations since fresh wild-type stock, for the live mice "
        "(or the last litters if none are alive). Fresh WT = 0; pups = 1 + mean of parents.", "tracker")
    ws[f"{col['Ancestry incomplete']}8"].comment = Comment(
        "Yes = some ancestors trace back to animals with no recorded parents or parents not in this export "
        "(e.g. imported transgenic founders). Their earlier history is unknown, so drift and F are minimums.", "tracker")

    # ---- Breeders (alive)
    ws = wb.create_sheet("Live mice")
    cols = ["Line", "Animal Name", "Sex", "Age (weeks)", "Birth Date", "Genotype", "Current Mating",
            "Father Name", "Mother Name", "F", "Drift gens", "Gens since backcross",
            "Drift if crossed to fresh WT", "Unknown ancestry", "Genetic Background", "Cage"]
    a = alive[cols].sort_values(["Line", "Sex", "Animal Name"])
    r1, r2 = table(ws, a, 1, formats={"F": f3, "Drift gens": g1, "Gens since backcross": "0",
                                       "Drift if crossed to fresh WT": g1},
                   widths={"Genotype": 45, "Genetic Background": 30})
    dcol = get_column_letter(cols.index("Drift gens") + 1)
    for rule_f, fill in ((f"${dcol}{r1}>='Line summary'!$C$5", RED), (f"${dcol}{r1}>='Line summary'!$B$5", AMB)):
        ws.conditional_formatting.add(f"A{r1}:{get_column_letter(len(cols))}{r2}", FormulaRule(formula=[rule_f], fill=fill, stopIfTrue=True))

    # ---- Pairings
    ws = wb.create_sheet("Possible pairings")
    ws["A1"] = ("Every live male x live female within each line (WT x WT excluded), ranked by risk score = the worse of "
                "pups' drift / red threshold and pups' F / red threshold (lower is better; 1.0 = red). "
                "Filter on genotype columns to keep only pairings that give the genotypes you need. "
                "If even the best pair is amber/red, bring in fresh WT (see 'Drift if crossed to fresh WT' on 'Live mice').")
    ws["A1"].font = Font(name=FONT, size=9, italic=True)
    if len(pairs):
        r1, r2 = table(ws, pairs, 3, formats={"Kinship": f3, "Pups' F": f3, "Risk score": "0.00", "Pups' drift gens": g1,
                                              "Pups' gens since backcross": "0"},
                       widths={"Male genotype": 40, "Female genotype": 40})
        pc = get_column_letter(list(pairs.columns).index("Pups' drift gens") + 1)
        fc = get_column_letter(list(pairs.columns).index("Pups' F") + 1)
        last = get_column_letter(len(pairs.columns))
        ws.conditional_formatting.add(f"A{r1}:{last}{r2}", FormulaRule(
            formula=[f"OR(${pc}{r1}>='Line summary'!$C$5,${fc}{r1}>='Line summary'!$C$6)"], fill=RED, stopIfTrue=True))
        ws.conditional_formatting.add(f"A{r1}:{last}{r2}", FormulaRule(
            formula=[f"OR(${pc}{r1}>='Line summary'!$B$5,${fc}{r1}>='Line summary'!$B$6)"], fill=AMB, stopIfTrue=True))

    # ---- Matings / refresh history
    ws = wb.create_sheet("Matings")
    mt = matings.copy()
    r1, r2 = table(ws, mt, 1, formats={"First litter": "dd-mmm-yyyy", "Last litter": "dd-mmm-yyyy",
                                       "Offspring F": f3, "Offspring drift gens": g1,
                                       "Offspring gens since backcross": "0", "Sire drift gens": g1, "Dam drift gens": g1},
                   widths={"Fresh WT background": 22})
    fw = get_column_letter(list(mt.columns).index("Fresh WT parent") + 1)
    ws.conditional_formatting.add(f"A{r1}:{get_column_letter(len(mt.columns))}{r2}",
                                  FormulaRule(formula=[f'${fw}{r1}<>""'], fill=PatternFill("solid", fgColor="DDEBF7")))

    # ---- All mice
    ws = wb.create_sheet("All mice")
    cols = ["Line", "Animal Name", "Mating ID", "Litter ID", "Sex", "Birth Date", "Life Status", "Fate",
            "Genotype", "Father Name", "Sire line", "Mother Name", "Dam line", "F", "Drift gens",
            "Gens since backcross", "Unknown ancestry", "Known gens of ancestry", "Genetic Background"]
    s = A["scope"].sort_values(["Line", "dob", "Animal Name"])[cols]
    table(ws, s, 1, formats={"F": f3, "Drift gens": g1, "Gens since backcross": "0"},
          widths={"Genotype": 45, "Genetic Background": 30, "Fate": 20})

    # ---- Notes
    ws = wb.create_sheet("How to read this")
    notes = [
        ("What it does", "Builds the full pedigree from every animal in the MCMS export (all years, all colonies, "
         "including stock colonies, so ancestors are traced), then reports every colony that carries a "
         "transgene or mutation. Colonies where every animal is wild type are treated as stock and not reported "
         "as lines (they are listed at the top of 'Line summary')."),
        ("Drift generations", "Average number of in-colony breeding generations since fresh wild-type stock. "
         "A WT animal with no recorded parents (e.g. a vendor C57BL/6J) = 0. Pups = 1 + mean of the parents. "
         "Intercrossing adds 1 per generation; one backcross to fresh WT roughly halves it (10 -> 6 -> 4 -> 3 "
         "after three backcrosses), matching JAX's advice to do 2-3 backcrosses when refreshing."),
        ("Gens since backcross", "Simple count: 1 + the lower of the two parents. Resets to 1 whenever a fresh WT is used."),
        ("F", "Wright's inbreeding coefficient from the recorded pedigree. Founders are assumed unrelated, so for a "
         "C57BL/6 line it measures extra inbreeding within your colony (sib matings), not the strain's own inbreeding. "
         "Most informative for lines on mixed backgrounds."),
        ("Status", "Uses the live mice in each line (or its last litters if none are alive). RED/AMBER if max drift "
         "generations or max F pass the yellow thresholds on 'Line summary'. Edit those cells and the status, "
         "colours and pairing highlights all update."),
        ("Unknown ancestry", "Yes when any ancestor has no recorded parents or a parent outside this export "
         "(e.g. NFAB, NROR, MZHB animals or imported transgenic founders). History before that point is not "
         "counted, so drift and F are minimums for those mice."),
        ("Fresh WT", "Any wild-type animal with no recorded parents. Check the 'Fresh WT background' column on "
         "'Matings': a CD-1 used as a breeder resets drift but changes the background."),
        ("Possible pairings", "All live male x female combinations per line with the pups' predicted F and drift. "
         "Genotype is not used to rank; filter for the genotypes you need."),
        ("Rerun", "Download a fresh RepAllMice CSV from MCMS into the script's folder and run: python mouse_line_tracker.py "
         "(it picks the newest CSV). Options: --since YYYY-MM-DD, --exclude PREFIX ..., --out FOLDER. "
         "Default thresholds are at the top of the script."),
        ("Source", "Jackson Laboratory, 'How to refresh your mutant or transgenic mouse strains' (19 Apr 2018): "
         "refresh every 5-10 generations by backcrossing to the inbred control strain."),
    ]
    ws.column_dimensions["A"].width, ws.column_dimensions["B"].width = 22, 110
    for i, (k, v) in enumerate(notes, 1):
        ws.cell(i, 1, k).font = Font(name=FONT, bold=True)
        c = ws.cell(i, 2, v)
        c.font, c.alignment = base, Alignment(wrap_text=True, vertical="top")
        ws.cell(i, 1).alignment = Alignment(vertical="top")
    wb.save(out_xlsx)


# ---------------------------------------------------------------- trees
def draw_trees(A, matings, out_pdf, tmpdir):
    if not shutil.which("dot"):
        print("Graphviz 'dot' not found - skipping pedigree trees.")
        return []
    mice = A["mice"].set_index("Animal Name")
    nodes = A["nodes"]
    pdfs = []

    def colour(dv, kind):
        if kind == "fresh_wt":
            return "#9DC3E6"
        if kind == "not_in_export":
            return "#EDEDED"
        if dv >= DRIFT_RED:
            return "#F4B183"
        if dv >= DRIFT_AMBER:
            return "#FFE699"
        return "#C5E0B4"

    def esc(x):
        return str(x).replace('"', "'")

    title_since = f", litters since {A['since']}" if A["since"] else ""
    for line in sorted(matings["Line"].unique()):
        mt = matings[matings["Line"] == line]
        if mt.empty:
            continue
        lines = [f'digraph "{line}" {{', 'graph [rankdir=TB, nodesep=0.15, ranksep=0.35, fontname="Arial", '
                 f'labelloc=t, fontsize=20, label="{line}: breeding pedigree{title_since}\\n'
                 f'green <{DRIFT_AMBER} drift gens | amber {DRIFT_AMBER}-{DRIFT_RED} | red >={DRIFT_RED} | blue = fresh WT | grey = not in export | '
                 'box = male, oval = female, bold border = alive"];',
                 'node [fontname="Arial", fontsize=9, style=filled, margin="0.05,0.02"];', 'edge [arrowsize=0.4, color="#7F7F7F"];']
        shown = set()

        def add_animal(a):
            if a in shown:
                return
            shown.add(a)
            kind = nodes[a]["kind"] if a in nodes else "not_in_export"
            if a in mice.index:
                r = mice.loc[a]
                dv, fv = r["Drift gens"], r["F"]
                shape = "box" if r["Sex"] == "Male" else "ellipse"
                pen = "3" if r["Life Status"] == "Alive" else "1"
                lab = f"{a}\\n{r['Colony Prefix']}  D={dv:.1f}  F={fv:.2f}"
                if kind == "fresh_wt":
                    lab = f"{a}\\nfresh WT ({esc(r['Genetic Background'])})"
            else:
                dv, shape, pen, lab = 0, "box", "1", f"{a}\\n(not in export)"
            lines.append(f'"{a}" [label="{lab}", shape={shape}, penwidth={pen}, fillcolor="{colour(dv, kind)}"'
                         + (', style="filled,dashed"' if kind == "not_in_export" else "") + "];")

        for _, m in mt.iterrows():
            mnode = f"m_{m['Sire']}_{m['Dam']}"
            add_animal(m["Sire"])
            add_animal(m["Dam"])
            lab = f'{esc(m["Mating ID"])} ({m["Offspring recorded"]} pups)'
            lines.append(f'"{mnode}" [label="", xlabel="{lab}", fontsize=7, shape=point, width=0.08, fillcolor=black];')
            lines.append(f'"{m["Sire"]}" -> "{mnode}" [dir=none];')
            lines.append(f'"{m["Dam"]}" -> "{mnode}" [dir=none];')
        # offspring: breeders shown individually, others collapsed
        breeders = set(mt["Sire"]) | set(mt["Dam"])
        for _, m in mt.iterrows():
            mnode = f"m_{m['Sire']}_{m['Dam']}"
            ch = A["scope"][(A["scope"]["Father Name"] == m["Sire"]) & (A["scope"]["Mother Name"] == m["Dam"])]
            for c in ch["Animal Name"]:
                if c in breeders:
                    add_animal(c)
                    lines.append(f'"{mnode}" -> "{c}";')
            rest = ch[~ch["Animal Name"].isin(breeders)]
            n_alive = int(rest["Alive"].sum())
            if n_alive:
                lab = f"{n_alive} alive"
                lines.append(f'"{mnode}_alive" [label="{lab}", shape=note, fillcolor="{colour(rest["Drift gens"].max(), "bred")}", penwidth=3];')
                lines.append(f'"{mnode}" -> "{mnode}_alive";')
        lines.append("}")
        dotf = Path(tmpdir) / f"{line}.dot"
        dotf.write_text("\n".join(lines))
        pdf = Path(tmpdir) / f"{line}.pdf"
        subprocess.run(["dot", "-Tpdf", str(dotf), "-o", str(pdf)], check=True)
        subprocess.run(["dot", "-Tpng", "-Gdpi=70", str(dotf), "-o", str(Path(tmpdir) / f"{line}.png")], check=True)
        pdfs.append(pdf)
    # merge
    try:
        from pypdf import PdfWriter
        w = PdfWriter()
        for p in pdfs:
            w.append(str(p))
        w.write(out_pdf)
    except ImportError:
        subprocess.run(["pdfunite", *map(str, pdfs), str(out_pdf)], check=True)
    return pdfs


def main(argv=None):
    ap = argparse.ArgumentParser(description="Mouse line refresh tracker for MCMS exports")
    ap.add_argument("csv", nargs="?", help="MCMS export (default: newest CSV in this folder)")
    ap.add_argument("--out", default="results", help="output folder (default: results)")
    ap.add_argument("--since", help="only report mice born on/after this date, e.g. 2022-01-01")
    ap.add_argument("--exclude", nargs="*", default=[], help="colony prefixes to leave out of the report")
    args = ap.parse_args(argv)
    if args.csv:
        csv = Path(args.csv)
    else:
        here, script_dir = Path.cwd(), Path(__file__).resolve().parent
        csv, n = find_csv([here, script_dir])
        if csv is None:
            sys.exit(f"No CSV file found in {here}"
                     + (f" or {script_dir}" if script_dir != here.resolve() else "")
                     + ". Download the MCMS 'All Animals' report into this folder, or give the file name.")
        print(f"Using {csv.name}" + (f" (newest of {n} CSV files)" if n > 1 else ""))
    if not csv.exists():
        sys.exit(f"File not found: {csv}")
    if args.since:
        try:
            pd.Timestamp(args.since)
        except ValueError:
            sys.exit(f"--since must be a date like 2022-01-01, got {args.since!r}")
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    A = analyse(csv, since=args.since, exclude=args.exclude)
    print("Stock (all-WT) colonies, used for ancestry only:", ", ".join(sorted(A["stock"])) or "none")
    matings = matings_table(A)
    summary = line_summary(A, matings)
    alive, pairs = breeders_and_pairs(A)
    stamp = f"{date.today():%Y-%m-%d}"
    xlsx = out / f"Mouse_line_tracker_{stamp}.xlsx"
    write_excel(A, summary, matings, alive, pairs, xlsx)
    tmp = out / "trees"
    tmp.mkdir(exist_ok=True)
    draw_trees(A, matings, out / f"Mouse_line_pedigrees_{stamp}.pdf", tmp)
    pd.set_option("display.width", 250)
    print(summary[["Line", "Alive now", "Assessed on", "Max drift gens", "Max gens since backcross",
                   "Max F", "Fresh-WT crosses", "Ancestry incomplete"]].to_string(index=False))
    print("Wrote", xlsx)


if __name__ == "__main__":
    main()
