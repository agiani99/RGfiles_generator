#!/usr/bin/env python
"""Resumable ChEMBL B-assay congeneric series -> MCS scaffold -> R-group decomposition -> RG files.

Same series definition as prep_updated.py (publication x target x assay type) but:
  * B assays only;
  * every series is written to disk the moment it is finished and logged in progress.csv,
    so an interrupted run resumes by simply running the same command again;
  * series larger than --max-series-size (default 300 compounds) are skipped, and
    --max-accepted N stops the run once N series have RG files;
  * series are processed in parallel (--workers); --mcs-timeout (default 20 s) caps the MCS time;
  * a supervisor tracks which series each worker is on: a worker that dies is recorded as 'crashed'
    (RDKit can crash natively) and one stuck longer than --series-timeout (default 600 s, e.g. a runaway
    R-group decomposition eating tens of GB) is killed and recorded as 'timeout'; neither is retried;
  * RG files go to <out>/rgfiles/<series_id>.rgf, one table per series to <out>/tables/.

The MCS / decomposition / RG-file code is the one verified in streamlit/pipeline.py.
Examples:
  python prep_resumable.py --out CHEMBL_B_RGFILES
  python prep_resumable.py --out CHEMBL_B_RGFILES --max-accepted 300      # small first batch
  python prep_resumable.py --activities-csv CHEMBL_LEAD_SCAFFOLDS/filtered_local_BF_activities.csv
"""
import argparse
import csv
import logging
import os
import sys
import time
import multiprocessing as mp
from multiprocessing.connection import wait as conn_wait
from pathlib import Path

import pandas as pd
from rdkit import Chem
from tqdm import tqdm

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE / "streamlit")]  # explicit so it also works under python -I
import prep_updated as pu  # noqa: E402
import pipeline as pl  # noqa: E402  (streamlit/pipeline.py: build_series, rgfile; no Streamlit needed)

COLS = ["molregno", "compound_chembl_id", "canonical_smiles", "doc_id", "doc_chembl_id",
        "target_chembl_id", "assay_type", "pchembl_value"]
KEYS = ["doc_id", "doc_chembl_id", "target_chembl_id", "assay_type"]
FIELDS = ["series_id", "status", "doc_chembl_id", "target_chembl_id", "assay_type", "n_compounds",
          "n_matched", "n_rgroups", "mcs_atoms", "scaffold_fraction", "mcs_coverage", "mcs_smarts",
          "seconds", "message"]


def load_activities(args, out):
    """B-assay activities: from a CSV (yours or our cache), else from the ChEMBL SQLite file."""
    cache = out / "activities_B.csv"
    src = Path(args.activities_csv) if args.activities_csv else (cache if cache.exists() else None)
    if src:
        logging.info("Reading activities from %s", src)
        df = pd.read_csv(src, usecols=lambda c: c in COLS, low_memory=False)
        return df[df.assay_type == "B"]
    db = pu.locate_database(args.db)
    pu.check_schema(db)
    docs = None
    if args.lead_doc_filter:
        docs = pu.extract_qualifying_documents(db).doc_id.tolist()
    # shortcut: extract_activities returns B and F; F is dropped here (a B-only SQL would need a copy of it)
    df = pu.extract_activities(db, docs)
    df = df[df.assay_type == "B"][COLS]
    df.to_csv(cache, index=False)  # next run (resume) skips the SQL
    return df


def _init_worker(sample, timeout):
    pl.MCS_SAMPLE = sample  # >= max series size, so the MCS always sees every compound
    pu.MCS_TIMEOUT = timeout  # find_mcs_scaffold reads this global at call time
    logging.getLogger().setLevel(logging.ERROR)  # silence per-series MCS warnings; they would garble the bar


def _worker(conn, sample, timeout):
    _init_worker(sample, timeout)
    while True:
        conn.send(run_series(conn.recv()))


class Slot:
    """One persistent worker process and the series it is on, so a crash or hang is attributable."""

    def __init__(self, args):
        self.args = args
        self.start()

    def start(self):
        self.conn, child = mp.Pipe()
        self.proc = mp.Process(target=_worker, daemon=True,
                               args=(child, self.args.max_series_size, self.args.mcs_timeout))
        self.proc.start()
        child.close()  # parent must not hold the child's end, or a dead worker would never show as EOF
        self.task = None

    def submit(self, task):
        self.task, self.t0 = task, time.time()
        self.conn.send(task)

    def restart(self):
        self.proc.kill()
        self.proc.join()
        self.conn.close()
        self.start()


def lost_row(task, status, message, seconds):
    row = dict.fromkeys(FIELDS, "")
    row.update(series_id=task[0], doc_chembl_id=task[1], target_chembl_id=task[2], assay_type=task[3],
               n_compounds=task[4].molregno.nunique(), status=status, message=message, seconds=round(seconds, 1))
    return row


def run_series(task):
    """One series: MCS -> RGD -> files. Never raises; returns a progress row."""
    sid, doc, target, atype, group, out, min_series = task
    if os.environ.get("_RG_TEST_CRASH") == sid:
        os._exit(1)  # test hook: simulates the native RDKit crash (Windows 0xc0000005)
    if os.environ.get("_RG_TEST_HANG") == sid:
        time.sleep(1e6)  # test hook: simulates a runaway computation
    t0 = time.time()
    row = dict.fromkeys(FIELDS, "")
    row.update(series_id=sid, doc_chembl_id=doc, target_chembl_id=target, assay_type=atype,
               n_compounds=group.molregno.nunique())
    try:
        res = pl.build_series(group, doc, atype)
        if len(res["compounds"]) < min_series:
            row.update(status="too_few_matched", n_matched=len(res["compounds"]))
        else:
            (out / "rgfiles" / f"{sid}.rgf").write_text(pl.rgfile(res, sid), encoding="utf8", newline="\n")
            rg = pd.DataFrame([{lab: Chem.MolToSmiles(r[lab]) if r.get(lab) is not None else ""
                                for lab in res["labels"]} for r in res["rows"]])
            pd.concat([res["compounds"].reset_index(drop=True), rg], axis=1).to_csv(
                out / "tables" / f"{sid}.csv", index=False)
            m = res["mcs"]
            row.update(status="ok", n_matched=len(res["compounds"]), n_rgroups=len(res["groups"]),
                       mcs_atoms=m["num_atoms"], scaffold_fraction=round(m["scaffold_fraction"], 3),
                       mcs_coverage=m["mcs_threshold"], mcs_smarts=m["smarts"])
    except ValueError as e:  # no acceptable scaffold / nothing matched: a normal rejection
        row.update(status="no_scaffold", message=str(e)[:150])
    except Exception as e:  # anything else is retried on the next run
        row.update(status="error", message=repr(e)[:200])
    row["seconds"] = round(time.time() - t0, 1)
    return row


def iter_tasks(df, done, out, args):
    for (doc_id, doc, target, atype), g in df.groupby(KEYS, dropna=False, sort=True):
        sid = f"{doc}_{target}_{atype}"
        if sid in done:
            continue
        if not args.min_series <= g.molregno.nunique() <= args.max_series_size:
            continue
        yield sid, doc, str(target), atype, g, out, args.min_series


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", default=pu.DEFAULT_DB, help="ChEMBL SQLite file (default: DEFAULT_DB of prep_updated.py)")
    ap.add_argument("--out", default="CHEMBL_B_RGFILES", help="Output folder (created; re-use it to resume)")
    ap.add_argument("--activities-csv", help="Existing activities CSV (e.g. filtered_local_BF_activities.csv); skips the SQL")
    ap.add_argument("--min-series", type=int, default=5, help="Minimum compounds per series")
    ap.add_argument("--max-series-size", type=int, default=300, help="Skip series with more compounds than this")
    ap.add_argument("--max-accepted", type=int, default=0, help="Stop once this many series have RG files (0 = no limit)")
    ap.add_argument("--mcs-timeout", type=int, default=20,
                    help="Seconds per MCS attempt (prep_updated.py uses 60). Non-congeneric series burn "
                         "up to 3x this before being rejected; lower = faster but may miss big series")
    ap.add_argument("--series-timeout", type=int, default=600,
                    help="Kill a worker stuck on one series longer than this many seconds; the series is "
                         "recorded as 'timeout' and not retried")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--lead-doc-filter", action="store_true",
                    help="Also require the strict lead-optimisation document filter (prep_updated default; slow)")
    args = ap.parse_args()

    out = Path(args.out)
    for sub in ("rgfiles", "tables"):
        (out / sub).mkdir(parents=True, exist_ok=True)
    progress = out / "progress.csv"

    done, accepted = {}, 0
    if progress.exists():
        prev = pd.read_csv(progress, dtype=str, keep_default_na=False)
        done = {s: st for s, st in zip(prev.series_id, prev.status) if st != "error"}  # errors are retried
        accepted = sum(st == "ok" for st in done.values())
        logging.info("Resuming: %d series already done (%d with RG files)", len(done), accepted)

    df = load_activities(args, out)
    logging.info("%d B-assay activity rows, %d compounds", len(df), df.molregno.nunique())

    tasks = iter_tasks(df, done, out, args)
    sizes = df.groupby(KEYS, dropna=False).molregno.nunique()
    in_range = sizes[sizes.between(args.min_series, args.max_series_size)]
    todo = sum(f"{d}_{t}_{a}" not in done for _, d, t, a in in_range.index)
    # with --max-accepted the bar counts accepted series toward the target; otherwise every finished series
    by_accepted = bool(args.max_accepted)
    bar = tqdm(total=args.max_accepted if by_accepted else todo, initial=accepted if by_accepted else 0,
               unit="series", dynamic_ncols=True, desc="accepted" if by_accepted else "series")
    logging.info("%d series left to process (%d outside %d-%d compounds are skipped)", todo,
                 len(sizes) - len(in_range), args.min_series, args.max_series_size)
    counts, started = {}, time.time()
    new_file = not progress.exists()
    with open(progress, "a", newline="", encoding="utf8") as fh:
        writer = csv.DictWriter(fh, FIELDS)
        if new_file:
            writer.writeheader()
        def record(row):
            nonlocal accepted
            writer.writerow(row)
            fh.flush()  # progress survives a crash/Ctrl-C
            counts[row["status"]] = counts.get(row["status"], 0) + 1
            accepted += row["status"] == "ok"
            if row["status"] in ("error", "crashed", "timeout"):
                bar.write(f"{row['status'].upper()} {row['series_id']}: {row['message']}")
            bar.update(row["status"] == "ok" if by_accepted else 1)
            bar.set_postfix(counts)

        slots = [Slot(args) for _ in range(args.workers)]
        exhausted = False
        try:
            while True:
                busy_n = sum(sl.task is not None for sl in slots)
                for sl in slots:
                    if sl.task is None and not exhausted:
                        if args.max_accepted and accepted + busy_n >= args.max_accepted:
                            break
                        t = next(tasks, None)
                        if t is None:
                            exhausted = True
                            break
                        sl.submit(t)
                        busy_n += 1
                busy = [sl for sl in slots if sl.task is not None]
                if not busy:
                    break
                ready = conn_wait([sl.conn for sl in busy], timeout=5)
                now = time.time()
                for sl in busy:
                    if sl.conn in ready:
                        try:
                            row = sl.conn.recv()
                        except (EOFError, OSError):  # worker died while on this series
                            row = lost_row(sl.task, "crashed", "worker process died (native RDKit crash)", now - sl.t0)
                            sl.restart()
                    elif now - sl.t0 > args.series_timeout:  # alive but stuck: kill it, its memory goes with it
                        row = lost_row(sl.task, "timeout", f"killed after {args.series_timeout}s", now - sl.t0)
                        sl.restart()
                    else:
                        continue
                    sl.task = None
                    record(row)
        except KeyboardInterrupt:
            bar.close()
            logging.warning("Interrupted. Finished series are saved; run the same command again to resume.")
            sys.exit(130)
        finally:
            for sl in slots:
                sl.proc.kill()
    bar.close()
    logging.info("Done in %.0f s: %s. %d series with RG files in %s", time.time() - started, counts, accepted,
                 out / "rgfiles")


if __name__ == "__main__":
    main()
