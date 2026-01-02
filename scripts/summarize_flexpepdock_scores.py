#!/usr/bin/env python3
"""
Summarize Rosetta scorefiles (.sc) from FlexPepDocking and compare WT vs pT quickly.

This parser is robust to typical Rosetta scorefile format:
  - lines start with "SCORE:" and contain key/value columns
  - header line: "SCORE: total_score ... description"

Outputs:
  - a TSV with extracted columns + group label
  - a short text summary (median of top-K by I_sc / total_score)
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Row:
    group: str
    source: str
    description: str
    cols: dict[str, float]


def parse_scorefile(path: Path, group: str) -> list[Row]:
    header: list[str] | None = None
    rows: list[Row] = []
    for ln in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not ln.startswith("SCORE:"):
            continue
        parts = ln.split()
        if len(parts) < 3:
            continue
        # parts[0] == "SCORE:"
        if parts[1] == "total_score" or (header is None and "description" in parts):
            header = parts[1:]
            continue
        if header is None:
            continue
        vals = parts[1:]
        if len(vals) != len(header):
            continue
        rec: dict[str, float] = {}
        description = ""
        for k, v in zip(header, vals, strict=True):
            if k == "description":
                description = v
                continue
            try:
                rec[k] = float(v)
            except ValueError:
                continue
        rows.append(Row(group=group, source=path.name, description=description, cols=rec))
    return rows


def pick_score(row: Row, keys: list[str]) -> float | None:
    for k in keys:
        if k in row.cols:
            return row.cols[k]
    return None


def summarize(rows: list[Row], topk: int, sort_keys: list[str]) -> str:
    def key_fn(r: Row) -> float:
        v = pick_score(r, sort_keys)
        return v if v is not None else float("inf")

    out: list[str] = []
    for group in sorted({r.group for r in rows}):
        grp = [r for r in rows if r.group == group]
        grp_sorted = sorted(grp, key=key_fn)
        chosen = grp_sorted[:topk]

        def median(xs: list[float]) -> float | None:
            xs = sorted(xs)
            if not xs:
                return None
            m = len(xs) // 2
            if len(xs) % 2 == 1:
                return xs[m]
            return 0.5 * (xs[m - 1] + xs[m])

        vals_total = [v for r in chosen if (v := pick_score(r, ["total_score"])) is not None]
        vals_isc = [v for r in chosen if (v := pick_score(r, ["I_sc", "interface_delta"])) is not None]

        out.append(f"[{group}] n={len(grp)}; top{topk} median(total_score)={median(vals_total)}; median(I_sc)={median(vals_isc)}")
    return "\n".join(out)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--score_dir", type=Path, default=Path("docking_runs/scorefiles"))
    ap.add_argument("--out_tsv", type=Path, default=Path("docking_runs/score_summary.tsv"))
    ap.add_argument("--topk", type=int, default=50)
    ap.add_argument("--sort_by", type=str, default="I_sc,total_score", help="comma-separated keys to try in order")
    ap.add_argument(
        "--group_rule",
        type=str,
        default="pT777: pT777, WT: _WT_",
        help="grouping rules like 'pT: pT777, WT: _WT_' (label: substring)",
    )
    args = ap.parse_args()

    score_dir = args.score_dir.resolve()
    out_tsv = args.out_tsv.resolve()
    sort_keys = [k.strip() for k in args.sort_by.split(",") if k.strip()]

    rules: list[tuple[str, str]] = []
    for chunk in args.group_rule.split(","):
        chunk = chunk.strip()
        if not chunk:
            continue
        if ":" not in chunk:
            raise ValueError(f"Bad group_rule chunk: {chunk!r}")
        label, substr = chunk.split(":", 1)
        rules.append((label.strip(), substr.strip()))

    def group_for(name: str) -> str:
        for label, substr in rules:
            if substr and substr in name:
                return label
        return "other"

    all_rows: list[Row] = []
    for sc in sorted(score_dir.glob("*.sc")):
        g = group_for(sc.name)
        all_rows.extend(parse_scorefile(sc, group=g))

    if not all_rows:
        raise FileNotFoundError(f"No SCORE lines parsed from {score_dir}/*.sc")

    # Write TSV
    # Collect union of numeric cols
    keys = sorted({k for r in all_rows for k in r.cols.keys()})
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_tsv.open("w", encoding="utf-8") as f:
        f.write("group\tsource\tdescription\t" + "\t".join(keys) + "\n")
        for r in all_rows:
            f.write(r.group + "\t" + r.source + "\t" + r.description)
            for k in keys:
                v = r.cols.get(k)
                f.write("\t" + ("" if v is None else str(v)))
            f.write("\n")

    print(f"[OK] wrote: {out_tsv}")
    print(summarize(all_rows, topk=args.topk, sort_keys=sort_keys))


if __name__ == "__main__":
    main()


