"""End-to-end FASTQ / count-matrix preprocessing into a VaxScope modeling table."""

from __future__ import annotations

import json
import shlex
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from .biology import score as score_btm


def register(commands):
    p = commands.add_parser(
        "prep",
        help="Convert FASTQ files or count matrices into a VaxScope modeling table",
    )
    p.add_argument("--out", required=True, type=Path)
    p.add_argument(
        "--samples",
        required=True,
        type=Path,
        help="Sample sheet CSV with id,sample_id,visit and (r1[,r2] or count column)",
    )
    p.add_argument(
        "--counts",
        type=Path,
        default=None,
        help="Optional precomputed gene-by-sample count/TPM CSV (skips alignment)",
    )
    p.add_argument(
        "--quantifier",
        choices=["salmon", "star"],
        default="salmon",
        help="FASTQ quantification backend when --counts is omitted",
    )
    p.add_argument("--index", type=Path, default=None, help="Salmon or STAR genome index")
    p.add_argument("--gtf", type=Path, default=None, help="Gene annotation GTF (for STAR/featureCounts)")
    p.add_argument("--modules", type=Path, default=None, help="Optional BTM module,gene CSV for scoring")
    p.add_argument("--min-coverage", type=float, default=0.6)
    p.add_argument("--baseline-visit", default="D0")
    p.add_argument("--followup-visit", default="D7")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--dry-run", action="store_true", help="Write shell plan without executing FASTQ tools")


def build_fastq_commands(sheet: pd.DataFrame, out: Path, quantifier: str, index: Path | None, gtf: Path | None, threads: int):
    qc_dir = out / "qc"
    quant_dir = out / "quant"
    cmds = []
    for _, row in sheet.iterrows():
        sid = str(row["sample_id"])
        r1 = str(row["r1"])
        r2 = str(row["r2"]) if "r2" in sheet.columns and pd.notna(row.get("r2")) and str(row.get("r2")).strip() else ""
        t1 = qc_dir / f"{sid}_R1.trim.fq.gz"
        t2 = qc_dir / f"{sid}_R2.trim.fq.gz"
        report = qc_dir / f"{sid}_fastp.json"
        if r2:
            cmds.append(
                f"fastp -i {shlex.quote(r1)} -I {shlex.quote(r2)} "
                f"-o {shlex.quote(str(t1))} -O {shlex.quote(str(t2))} "
                f"-j {shlex.quote(str(report))} -h /dev/null -w {threads}"
            )
        else:
            cmds.append(
                f"fastp -i {shlex.quote(r1)} -o {shlex.quote(str(t1))} "
                f"-j {shlex.quote(str(report))} -h /dev/null -w {threads}"
            )
        idx = str(index) if index else "<INDEX_DIR>"
        if quantifier == "salmon":
            qout = quant_dir / sid
            if r2:
                cmds.append(
                    f"salmon quant -i {shlex.quote(idx)} -l A "
                    f"-1 {shlex.quote(str(t1))} -2 {shlex.quote(str(t2))} "
                    f"-p {threads} --validateMappings -o {shlex.quote(str(qout))}"
                )
            else:
                cmds.append(
                    f"salmon quant -i {shlex.quote(idx)} -l A "
                    f"-r {shlex.quote(str(t1))} -p {threads} --validateMappings -o {shlex.quote(str(qout))}"
                )
        else:
            prefix = quant_dir / f"{sid}_"
            reads = f"{shlex.quote(str(t1))} {shlex.quote(str(t2))}" if r2 else shlex.quote(str(t1))
            cmds.append(
                f"STAR --runThreadN {threads} --genomeDir {shlex.quote(idx)} "
                f"--readFilesIn {reads} --readFilesCommand zcat "
                f"--outSAMtype BAM SortedByCoordinate --outFileNamePrefix {shlex.quote(str(prefix))}"
            )
    if quantifier == "star":
        gtf_s = str(gtf) if gtf else "<ANNOTATION.gtf>"
        bams = " ".join(
            shlex.quote(str(quant_dir / f"{sid}_Aligned.sortedByCoord.out.bam"))
            for sid in sheet["sample_id"].astype(str)
        )
        cmds.append(
            f"featureCounts -T {threads} -a {shlex.quote(gtf_s)} "
            f"-o {shlex.quote(str(quant_dir / 'featureCounts.txt'))} {bams}"
        )
    return cmds


def counts_to_table(
    counts: pd.DataFrame,
    sheet: pd.DataFrame,
    modules_df: pd.DataFrame | None = None,
    baseline_visit: str = "D0",
    followup_visit: str = "D7",
    min_coverage: float = 0.6,
) -> tuple[pd.DataFrame, pd.DataFrame | None]:
    """Normalize gene-by-sample counts (CPM) and build participant modeling table."""
    req = {"id", "sample_id", "visit"}
    if not req <= set(sheet.columns):
        raise ValueError(f"Sample sheet requires columns {sorted(req)}")
    mat = counts.copy()
    if mat.columns[0].lower() in ("gene", "gene_id", "symbol", "unnamed: 0"):
        mat = mat.set_index(mat.columns[0])
    mat = mat.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    mat.index = mat.index.astype(str)
    mat = mat.groupby(level=0).sum()
    sample_ids = [s for s in sheet["sample_id"].astype(str) if s in mat.columns]
    if not sample_ids:
        raise ValueError("No sample_id from sample sheet found in count matrix columns")
    mat = mat[sample_ids]
    lib = mat.sum(axis=0).replace(0, np.nan)
    cpm = mat.div(lib, axis=1) * 1e6
    cpm = cpm.fillna(0.0)

    s = sheet[sheet["sample_id"].astype(str).isin(sample_ids)].copy()
    s["id"] = s["id"].astype(str)
    s["sample_id"] = s["sample_id"].astype(str)
    s["visit"] = s["visit"].astype(str)

    visits = sorted(s["visit"].unique())
    has_base = baseline_visit in visits
    has_fup = followup_visit in visits

    def visit_df(vname: str) -> pd.DataFrame:
        sub = s[s["visit"] == vname]
        rows = {
            pid: cpm[g["sample_id"].tolist()].mean(axis=1)
            for pid, g in sub.groupby("id", sort=False)
        }
        df = pd.DataFrame(rows).T
        df.index.name = "id"
        return df.reset_index()

    qc = None
    if has_base and has_fup:
        d0 = visit_df(baseline_visit)
        d7 = visit_df(followup_visit)
        shared = sorted(set(d0["id"]) & set(d7["id"]))
        d0 = d0[d0["id"].isin(shared)].sort_values("id").reset_index(drop=True)
        d7 = d7[d7["id"].isin(shared)].sort_values("id").reset_index(drop=True)
        if modules_df is not None:
            feat, qc = score_btm(d0, d7, modules_df, min_coverage=min_coverage)
        else:
            r0 = d0.set_index("id").rank(axis=1, pct=True)
            r7 = d7.set_index("id").rank(axis=1, pct=True)
            feat = (r7 - r0).add_prefix("gene__").reset_index()
    else:
        target_visit = followup_visit if has_fup else (baseline_visit if has_base else visits[0])
        dv = visit_df(target_visit)
        if modules_df is not None:
            feat, qc = score_btm(None, dv, modules_df, min_coverage=min_coverage)
        else:
            rv = dv.set_index("id").rank(axis=1, pct=True)
            feat = rv.add_prefix("gene__").reset_index()

    meta_cols = [c for c in s.columns if c not in ("sample_id", "visit", "r1", "r2")]
    meta = s[meta_cols].drop_duplicates("id")
    merged = meta.merge(feat, on="id", how="inner")
    return merged, qc


def run(args):
    sheet = pd.read_csv(args.samples, dtype={"id": str, "sample_id": str, "visit": str})
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    if args.counts is None:
        if "r1" not in sheet.columns:
            raise ValueError("Provide --counts or include r1 FASTQ paths in --samples")
        cmds = build_fastq_commands(
            sheet, out, args.quantifier, args.index, args.gtf, args.threads
        )
        script = out / "run_fastq_pipeline.sh"
        script.write_text("#!/usr/bin/env bash\nset -euo pipefail\n" + "\n".join(cmds) + "\n")
        (out / "prep_plan.json").write_text(
            json.dumps(
                {
                    "quantifier": args.quantifier,
                    "samples": int(len(sheet)),
                    "commands": len(cmds),
                    "dry_run": bool(args.dry_run),
                },
                indent=2,
            )
        )
        if args.dry_run:
            return {"script": str(script), "commands": len(cmds), "mode": "dry_run"}
        required_bins = ["fastp", "salmon"] if args.quantifier == "salmon" else ["fastp", "STAR", "featureCounts"]
        missing = [b for b in required_bins if shutil.which(b) is None]
        if missing:
            raise RuntimeError(
                f"Missing required FASTQ tools on PATH: {', '.join(missing)}. "
                f"Inspect {script} or re-run with --dry-run."
            )
        (out / "qc").mkdir(exist_ok=True)
        (out / "quant").mkdir(exist_ok=True)
        for cmd in cmds:
            subprocess.run(cmd, shell=True, check=True)
        return {"script": str(script), "commands": len(cmds), "mode": "executed"}

    counts = pd.read_csv(args.counts)
    modules_df = pd.read_csv(args.modules) if args.modules else None
    table, qc = counts_to_table(
        counts,
        sheet,
        modules_df=modules_df,
        baseline_visit=args.baseline_visit,
        followup_visit=args.followup_visit,
        min_coverage=args.min_coverage,
    )
    table.to_csv(out / "modeling_table.csv", index=False)
    if qc is not None:
        qc.to_csv(out / "coverage.csv", index=False)
    return {"rows": len(table), "columns": len(table.columns), "table": str(out / "modeling_table.csv")}
