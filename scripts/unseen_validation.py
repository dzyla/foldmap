# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Dawid Zyla. Additional terms (AGPL-3.0 section 7(b)): see NOTICE.
"""Large-scale unseen PDB validation runner (docs/validation/unseen20k, the preprint's validation).

Draws N random PDB IDs from RCSB (excluding the PDB IDs named in tests/data/, docs/validation/ and the local
structure cache: the entries identified as used in development), downloads each .cif.gz politely into a temp
scratch folder, runs foldmap (layout + routing + render + science_checks + element_overlaps +
text_collisions + mkdssp agreement + RNApolis base-pair F1 + 3D-vs-2D Spearman rho for the figure, the
projection alone and a sequence-ordered line), deletes the downloaded .cif.gz immediately in finally:, and
streams results to JSONL + periodic summary reports. Cleans up temp files automatically.

mkdssp 3.1.2 (--mkdssp, or $MKDSSP) and a Python with the RNApolis annotator 0.16.17 (--rnapolis, or
$NA_RNAPOLIS_PYTHON) give the two reference comparisons; without them dssp_agree and na_f1 stay empty (a warning
says so). A comparison that fails or reaches the time limit is also left empty; the drawn entry is kept.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import pathlib
import random
import re
import shutil
import signal
import time
import urllib.error
import urllib.request
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait

import numpy as np
from scipy.stats import spearmanr

REPO = pathlib.Path(__file__).resolve().parent
# When run from /tmp on gpu-desktop, pass --repo ~/foldmap


def collect_excluded_ids(repo: pathlib.Path) -> set[str]:
    """Collect every 4-char PDB ID already used in tests/data/ or docs/validation/."""
    excluded: set[str] = set()
    pat = re.compile(r"\b([0-9][A-Z0-9]{3})\b")
    for sub in ("tests/data", "docs/validation"):
        root = repo / sub
        if not root.exists():
            continue
        for p in root.rglob("*"):
            if p.is_file():
                for m in pat.findall(p.name.upper()):
                    excluded.add(m)
                if p.name in ("sample.json", "report.md", "tuning.json", "heldout.json", "baseline.json"):
                    try:
                        txt = p.read_text(encoding="utf-8", errors="ignore")[:500_000]
                        for m in pat.findall(txt.upper()):
                            excluded.add(m)
                    except OSError:
                        pass
    # Also exclude anything already cached in ~/.cache/foldmap
    cache = pathlib.Path.home() / ".cache" / "foldmap"
    if cache.exists():
        for p in cache.iterdir():
            if len(p.stem) == 4:
                excluded.add(p.stem.upper())
    return excluded


def fetch_all_pdb_ids() -> list[str]:
    """Fetch the complete list of current RCSB PDB entry IDs."""
    url = "https://data.rcsb.org/rest/v1/holdings/current/entry_ids"
    req = urllib.request.Request(url, headers={"User-Agent": "foldmap-validation/1.0"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        ids = json.loads(resp.read().decode("utf-8"))
    return [str(x).upper() for x in ids if len(str(x)) == 4]


class _Timeout(Exception):
    pass


def _alarm_handler(_signum, _frame):
    raise _Timeout("per-entry timeout")


def _worker_eval(args: tuple[str, str, int, str, str]) -> dict:
    """Download, run foldmap + checks, and delete temp file for one PDB ID."""
    pid, dl_dir, timeout_s, mkdssp_bin, rnapolis_py = args
    t0 = time.perf_counter()
    cif_path = pathlib.Path(dl_dir) / f"{pid}.cif.gz"
    res: dict = {"pdb": pid, "status": "error"}

    # Suppress matplotlib GUI & set font cache
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from foldmap import figcheck
    from foldmap.spec import draw_spec, figure_spec

    try:
        # 1. Polite download with retry
        url = f"https://files.rcsb.org/download/{pid}.cif.gz"
        last_err = None
        for attempt in range(3):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "foldmap-validation/1.0"})
                with urllib.request.urlopen(req, timeout=30) as resp:
                    data = resp.read()
                cif_path.write_bytes(data)
                last_err = None
                break
            except Exception as exc:
                last_err = exc
                time.sleep(0.5 * (attempt + 1))
        if last_err is not None:
            res["status"] = "download_error"
            res["error"] = f"{type(last_err).__name__}: {last_err}"
            return res

        # Set per-entry CPU/wall timeout
        old_handler = signal.signal(signal.SIGALRM, _alarm_handler)
        signal.alarm(timeout_s)
        try:
            t_run0 = time.perf_counter()
            spec = figure_spec(cif_path)
            d = draw_spec(spec)
            t_run = time.perf_counter() - t_run0

            lay, sses, bb = d.layout, d.sses, d.bb
            eo = len(figcheck.element_overlaps(lay))
            tc_list = figcheck.text_collisions(d)
            tc = len(tc_list)
            sci = figcheck.science_checks(d)
            sci_fails = {k: v[:2] for k, v in sci.items() if v}

            # 3D-vs-2D SSE distance metrics
            placed = [s for s in sses if s.id in lay.placed]
            _corder = {c: i for i, c in enumerate(dict.fromkeys(s.chain for s in sses))}
            placed.sort(key=lambda s: (_corder[s.chain], s.start))  # sequence order, chains in file order
            n_sse = len(placed)
            n_stems = len(lay.stems)
            proj_r = None
            rho3 = None
            rho3_proj = None  # 3D vs the projection frame alone (before layout): what a pure projection keeps
            rho3_seq = None  # 3D vs a sequence-ordered line (|i - j|): the classic linear-topology baseline
            rho2_proj = None  # 2D layout vs projection, rank form of proj_r
            if n_sse >= 3:
                c3 = np.array([s.centroid for s in placed])
                c2 = np.array([[lay.placed[s.id].cx, lay.placed[s.id].cy] for s in placed])
                cp = np.asarray(lay.frame.project(c3), float)
                idx = np.triu_indices(n_sse, 1)
                d3 = np.linalg.norm(c3[idx[0]] - c3[idx[1]], axis=1)
                d2 = np.linalg.norm(c2[idx[0]] - c2[idx[1]], axis=1)
                dp = np.linalg.norm(cp[idx[0]] - cp[idx[1]], axis=1)
                ds = (idx[1] - idx[0]).astype(float)

                def _rho(a, b):
                    if np.std(a) > 0 and np.std(b) > 0:
                        v = float(spearmanr(a, b).statistic)
                        if math.isfinite(v):
                            return round(v, 4)
                    return None

                rho3 = _rho(d3, d2)
                rho3_proj = _rho(d3, dp)
                rho3_seq = _rho(d3, ds)
                rho2_proj = _rho(dp, d2)
                if np.std(dp) > 0 and np.std(d2) > 0:
                    p_val = float(np.corrcoef(dp, d2)[0, 1])
                    if math.isfinite(p_val):
                        proj_r = round(p_val, 4)

            # Optional mkdssp check (fast, runs only if protein residues present and mkdssp exists)
            dssp_agree = None
            if len(bb) > 0 and mkdssp_bin and os.path.exists(mkdssp_bin):
                try:
                    from foldmap.deep import dssp_check, mkdssp_rows

                    dc = dssp_check(cif_path, mkdssp_rows(cif_path, exe=mkdssp_bin), protein=True)
                    if dc.get("agree") is not None:
                        dssp_agree = round(float(dc["agree"]), 4)
                except Exception:
                    pass

            # Optional RNApolis check (only if NA stems present)
            na_f1 = None
            if n_stems > 0 and lay.nucleic is not None and rnapolis_py and os.path.exists(rnapolis_py):
                try:
                    from foldmap.deep import pairs_check, rnapolis_pairs

                    pc = pairs_check(cif_path, rnapolis_pairs(cif_path, python=rnapolis_py), nucleic=True)
                    if pc.get("f1") is not None:
                        na_f1 = round(float(pc["f1"]), 4)
                except Exception:
                    pass

            plt.close(d.figure)
            res = {
                "pdb": pid,
                "status": "ok",
                "t": round(t_run, 3),
                "n_sse": n_sse,
                "n_stems": n_stems,
                "n_chains": len({s.chain for s in placed}),
                "eo": eo,
                "tc": tc,
                "tc_sample": tc_list[:3],
                "sci_fails": sci_fails,
                "proj_r": proj_r,
                "rho3": rho3,
                "rho3_proj": rho3_proj,
                "rho3_seq": rho3_seq,
                "rho2_proj": rho2_proj,
                "dssp_agree": dssp_agree,
                "na_f1": na_f1,
                "fallbacks": dict(lay.fallbacks) if getattr(lay, "fallbacks", None) else {},
                "frame": type(lay.frame).__name__,
            }
        except _Timeout:
            res = {"pdb": pid, "status": "timeout", "t": round(time.perf_counter() - t0, 2)}
        except SystemExit as exc:
            # Expected clean rejection for CA-only / P-only / empty structures
            res = {"pdb": pid, "status": "skipped_expected", "error": str(exc), "t": round(time.perf_counter() - t0, 2)}
        except ValueError as exc:
            msg = str(exc)
            if any(
                k in msg.lower()
                for k in (
                    "ca-only",
                    "only c\u03b1 atoms",
                    "c\u03b1-only",
                    "no protein",
                    "no backbone",
                    "no model",
                    "empty",
                    "too few",
                    "p-only",
                )
            ):
                res = {"pdb": pid, "status": "skipped_expected", "error": msg, "t": round(time.perf_counter() - t0, 2)}
            else:
                res = {
                    "pdb": pid,
                    "status": "error",
                    "error": f"ValueError: {msg}",
                    "t": round(time.perf_counter() - t0, 2),
                }
        except Exception as exc:
            res = {
                "pdb": pid,
                "status": "error",
                "error": f"{type(exc).__name__}: {exc}",
                "t": round(time.perf_counter() - t0, 2),
            }
        finally:
            signal.alarm(0)
            signal.signal(signal.SIGALRM, old_handler)
            plt.close("all")
    finally:
        try:
            cif_path.unlink(missing_ok=True)
        except OSError:
            pass
    return res


def summarize(rows: list[dict], out_dir: pathlib.Path, n_target: int, seed: int, elapsed: float) -> dict:
    ok = [r for r in rows if r["status"] == "ok"]
    skipped = [r for r in rows if r["status"] == "skipped_expected"]
    dl_err = [r for r in rows if r["status"] == "download_error"]
    timeouts = [r for r in rows if r["status"] == "timeout"]
    errors = [r for r in rows if r["status"] == "error"]

    eo_zero = sum(1 for r in ok if r["eo"] == 0)
    tc_zero = sum(1 for r in ok if r["tc"] == 0)
    sci_zero = sum(1 for r in ok if not r["sci_fails"])
    fb_zero = sum(1 for r in ok if not r["fallbacks"])

    proj_rs = [r["proj_r"] for r in ok if r["proj_r"] is not None]
    rho3s = [r["rho3"] for r in ok if r["rho3"] is not None]
    trio = [
        r for r in ok if r.get("rho3") is not None and r.get("rho3_proj") is not None and r.get("rho3_seq") is not None
    ]
    times = [r["t"] for r in ok if r.get("t") is not None]
    dssps = [r["dssp_agree"] for r in ok if r.get("dssp_agree") is not None]
    f1s = [r["na_f1"] for r in ok if r.get("na_f1") is not None]

    def stats(xs):
        if not xs:
            return None
        arr = np.asarray(xs, float)
        return {
            "n": len(xs),
            "median": round(float(np.median(arr)), 4),
            "mean": round(float(np.mean(arr)), 4),
            "p10": round(float(np.percentile(arr, 10)), 4),
            "p90": round(float(np.percentile(arr, 90)), 4),
            "min": round(float(np.min(arr)), 4),
            "max": round(float(np.max(arr)), 4),
        }

    summary = {
        "n_target": n_target,
        "n_done": len(rows),
        "seed": seed,
        "elapsed_s": round(elapsed, 1),
        "rate_per_s": round(len(rows) / max(elapsed, 1e-6), 2),
        "counts": {
            "ok": len(ok),
            "skipped_expected": len(skipped),
            "download_error": len(dl_err),
            "timeout": len(timeouts),
            "error": len(errors),
        },
        "quality_on_ok": {
            "zero_overlaps": f"{eo_zero}/{len(ok)} ({100 * eo_zero / max(len(ok), 1):.2f}%)",
            "zero_text_collisions": f"{tc_zero}/{len(ok)} ({100 * tc_zero / max(len(ok), 1):.2f}%)",
            "zero_science_fails": f"{sci_zero}/{len(ok)} ({100 * sci_zero / max(len(ok), 1):.2f}%)",
            "zero_fallbacks": f"{fb_zero}/{len(ok)} ({100 * fb_zero / max(len(ok), 1):.2f}%)",
        },
        "proj_r": stats(proj_rs),
        "rho3": stats(rho3s),
        "paired_n": len(trio),
        "rho3_layout_paired": stats([r["rho3"] for r in trio]),
        "rho3_proj_paired": stats([r["rho3_proj"] for r in trio]),
        "rho3_seq_paired": stats([r["rho3_seq"] for r in trio]),
        "rho3_minus_proj": stats([r["rho3"] - r["rho3_proj"] for r in trio]),
        "layout_beats_seq": f"{sum(1 for r in trio if r['rho3'] > r['rho3_seq'])}/{len(trio)}",
        "rho2_proj": stats([r["rho2_proj"] for r in ok if r.get("rho2_proj") is not None]),
        "meta": RUN_META,
        "source_stamp": RUN_META.get("source_stamp"),
        "runtime_s": stats(times),
        "dssp_agree": stats(dssps),
        "na_f1": stats(f1s),
        "top_errors": errors[:25],
        "top_timeouts": timeouts[:25],
        "top_overlaps": [r for r in ok if r["eo"] > 0][:25],
        "top_sci_fails": [r for r in ok if r["sci_fails"]][:25],
        "worst_proj_r": sorted([r for r in ok if r["proj_r"] is not None], key=lambda r: r["proj_r"])[:20],
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    md = [
        f"# foldmap Large-Scale Unseen Validation (N={len(rows)}/{n_target}, seed={seed})",
        "",
        f"- **Elapsed**: {elapsed / 60:.1f} min ({summary['rate_per_s']} PDB/s)",
        f"- **Counts**: ok={len(ok)}, skipped_expected={len(skipped)}, timeout={len(timeouts)}, "
        f"error={len(errors)}, download_error={len(dl_err)}",
        f"- **Zero element overlaps**: {summary['quality_on_ok']['zero_overlaps']}",
        f"- **Zero text collisions**: {summary['quality_on_ok']['zero_text_collisions']}",
        f"- **Zero science failures**: {summary['quality_on_ok']['zero_science_fails']}",
        f"- **Zero route fallbacks**: {summary['quality_on_ok']['zero_fallbacks']}",
        f"- **Proj-vs-2D r**: {summary['proj_r']}",
        f"- **3D-vs-2D Spearman rho**: {summary['rho3']}",
        f"- **Paired baselines (n={summary['paired_n']})**: layout {summary['rho3_layout_paired']} | "
        f"projection only {summary['rho3_proj_paired']} | sequence line {summary['rho3_seq_paired']} | "
        f"layout beats sequence line: {summary['layout_beats_seq']}",
        f"- **Run**: {RUN_META}",
        f"- **Runtime (s)**: {summary['runtime_s']}",
        f"- **mkdssp agreement**: {summary['dssp_agree']}",
        f"- **RNApolis F1**: {summary['na_f1']}",
    ]
    (out_dir / "summary.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    return summary


RUN_META: dict = {}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=20261204)
    ap.add_argument("--workers", type=int, default=48)
    ap.add_argument("--timeout", type=int, default=90)
    ap.add_argument("--repo", type=pathlib.Path, default=pathlib.Path(__file__).resolve().parents[1])
    ap.add_argument("--out", type=pathlib.Path, default=pathlib.Path("/tmp/foldmap_val10k"))
    ap.add_argument("--mkdssp", type=str, default=os.environ.get("MKDSSP"), help="mkdssp 3.1.2 (default: $MKDSSP)")
    ap.add_argument(
        "--rnapolis",
        type=str,
        default=os.environ.get("NA_RNAPOLIS_PYTHON"),
        help="a Python with the RNApolis annotator (default: $NA_RNAPOLIS_PYTHON)",
    )
    ap.add_argument("--ids-file", type=pathlib.Path, help="rerun exactly the IDs of an earlier sample_ids.json")
    ap.add_argument("--commit", type=str, default="unknown", help="git commit of the foldmap checkout measured")
    ap.add_argument(
        "--exclude-file", action="append", default=[], help="JSON file(s) containing extra PDB IDs to exclude"
    )
    args = ap.parse_args()
    for flag, path, what in (("--mkdssp", args.mkdssp, "dssp_agree"), ("--rnapolis", args.rnapolis, "na_f1")):
        if not path or not os.path.exists(path):
            print(f"warning: {flag} not given or not found ({path}); {what} stays empty", flush=True)

    args.out.mkdir(parents=True, exist_ok=True)
    dl_dir = args.out / "dl_tmp"
    dl_dir.mkdir(exist_ok=True)

    import platform
    import socket

    import foldmap
    from foldmap.source_stamp import source_stamp

    RUN_META.update(
        source_stamp=source_stamp(__file__),
        foldmap_version=foldmap.__version__,
        foldmap_file=str(foldmap.__file__),
        commit=args.commit,
        host=socket.gethostname(),
        python=platform.python_version(),
        started_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        workers=args.workers,
        timeout_s=args.timeout,
        ids_file=str(args.ids_file) if args.ids_file else None,
    )
    if args.ids_file:
        prev = json.loads(args.ids_file.read_text(encoding="utf-8"))
        args.seed = prev["seed"]
        sample = [str(x).upper() for x in prev["ids"]]
        (args.out / "sample_ids.json").write_text(json.dumps(prev), encoding="utf-8")
        print(f"Rerunning {len(sample)} IDs from {args.ids_file} (seed {args.seed})", flush=True)
    else:
        sample = None
    (args.out / "meta.json").write_text(json.dumps(RUN_META, indent=2), encoding="utf-8")
    excluded = collect_excluded_ids(args.repo) if sample is None else set()
    for ef in args.exclude_file:
        data = json.loads(pathlib.Path(ef).read_text(encoding="utf-8"))
        ids = data["ids"] if isinstance(data, dict) and "ids" in data else data
        excluded.update(str(x).upper() for x in ids)
    print(f"Excluded {len(excluded)} previously seen PDB IDs", flush=True)
    if sample is None:
        all_ids = fetch_all_pdb_ids()
        pool = [pid for pid in all_ids if pid not in excluded]
        rng = random.Random(args.seed)
        sample = rng.sample(pool, min(args.n, len(pool)))
        (args.out / "sample_ids.json").write_text(
            json.dumps({"seed": args.seed, "n": len(sample), "excluded": len(excluded), "ids": sample}),
            encoding="utf-8",
        )
        print(
            f"Sampled {len(sample)} unseen PDBs from {len(pool)} eligible RCSB entries (total PDB={len(all_ids)})",
            flush=True,
        )

    results_path = args.out / "results.jsonl"
    done_ids: set[str] = set()
    rows: list[dict] = []
    if results_path.exists():
        for line in results_path.read_text(encoding="utf-8").splitlines():
            if line.strip():
                r = json.loads(line)
                rows.append(r)
                done_ids.add(r["pdb"])
        print(f"Resuming: {len(done_ids)} already done", flush=True)

    todo = [pid for pid in sample if pid not in done_ids]
    t_start = time.perf_counter()
    try:
        with open(results_path, "a", encoding="utf-8") as out_fh:
            with ProcessPoolExecutor(max_workers=args.workers) as ex:
                it = iter(todo)
                in_flight = set()
                for _ in range(min(args.workers * 2, len(todo))):
                    pid = next(it, None)
                    if pid is None:
                        break
                    in_flight.add(ex.submit(_worker_eval, (pid, str(dl_dir), args.timeout, args.mkdssp, args.rnapolis)))
                while in_flight:
                    done, in_flight = wait(in_flight, return_when=FIRST_COMPLETED)
                    for fut in done:
                        try:
                            r = fut.result()
                        except Exception as exc:
                            r = {"pdb": "?", "status": "error", "error": f"worker_crash: {exc}"}
                        rows.append(r)
                        out_fh.write(json.dumps(r) + "\n")
                        nxt = next(it, None)
                        if nxt is not None:
                            in_flight.add(
                                ex.submit(_worker_eval, (nxt, str(dl_dir), args.timeout, args.mkdssp, args.rnapolis))
                            )
                        if len(rows) % 250 == 0 or len(rows) == len(sample):
                            out_fh.flush()
                            s = summarize(rows, args.out, len(sample), args.seed, time.perf_counter() - t_start)
                            print(
                                f"[{len(rows):5d}/{len(sample)}] {s['rate_per_s']:5.1f}/s | "
                                f"ok={s['counts']['ok']} skip={s['counts']['skipped_expected']} "
                                f"err={s['counts']['error']} to={s['counts']['timeout']} | "
                                f"eo0={s['quality_on_ok']['zero_overlaps']} "
                                f"tc0={s['quality_on_ok']['zero_text_collisions']} "
                                f"sci0={s['quality_on_ok']['zero_science_fails']}",
                                flush=True,
                            )
    finally:
        shutil.rmtree(dl_dir, ignore_errors=True)
        summarize(rows, args.out, len(sample), args.seed, time.perf_counter() - t_start)
        print("Cleanup complete (dl_tmp removed).", flush=True)


if __name__ == "__main__":
    main()
