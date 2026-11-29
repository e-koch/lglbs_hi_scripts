"""Row / flag statistics per (observation, SPW) of an MS tar: is the data in each SPW flagged?

Companion to inspect_spws_from_tar.py (which lists the SPW table only). This one reads the main
table, so it extracts the whole tar into a per-job scratch dir (one tar at a time, removed afterwards).

Two kinds of tar are supported:
  * staged tars, m33_<config>_<line>[_nocontsub].ms.tar (one line per tar). Use the ORIGINAL tar in
    staged_measurement_sets: job 1's combine_spws has already dropped SPWs from the MS in its work dir,
    and job 2 would replace the tar with that modified MS.
  * per-track pipeline split tars, <SB/EB name>.speclines.ms.split.tar (the input to the phangs
    staging; HI and all OH SPWs in one MS). The line band is then chosen per SPW: the M33 line
    (HI or OH) whose centre falls inside the SPW.

Question it answers (M33 17B-162, OH1665/OH1667): the staged MSs have 17B-162 obsids 14-28 100%
FLAG_ROW with infinite weights, while the pipeline weblogs report ~25-45% flagged on the target after
applycal. Running this on the per-track split tars tells whether the full flagging is already in the
staging input (post-pipeline split) or introduced by the staging (regrid/uvcontsub/concat).

For every (OBSERVATION_ID, SPW) it reports: rows; the fraction of rows with FLAG_ROW set; the fraction
of rows in which every channel/correlation is flagged; the fraction of flagged data points over all
channels and in the line band only (line frequency +/- INSPECT_HALFWIDTH_KMS); the fraction of rows with
an infinite WEIGHT and with an all-zero WEIGHT. The summary printed at the end groups observations by
project and SPWs into the "reference" SPW (the one with the most rows, as in combine_spws) and "other"
SPWs, and also lists the totals per SPW. The MS HISTORY table is written to <tar>_history.txt (which
tasks ran on the MS after import).

Run with (casa does not pass script args reliably, so use env vars; see inspect_spw_rows.sh):
    INSPECT_TARS="m33_A+B+C+D_oh1665" INSPECT_WORKDIR=/path/to/scratch \
        casa --nologger --nogui --log2term -c inspect_spw_rows.py
    INSPECT_STAGED_DIR=/path/with/split/tars INSPECT_TARS="eb34603795,eb34512512" ...

Env vars:
    INSPECT_TARS            comma list of tars: full paths, names (with or without .ms.tar), or any
                            unique part of a name (e.g. an EB id) matched as *<part>*.tar in
                            INSPECT_STAGED_DIR (default: m33_A+B+C+D_oh1665)
    INSPECT_STAGED_DIR      default /home/ekoch/projects/rrg-eros-ab/ekoch/VLAXL/staged_measurement_sets
    INSPECT_WORKDIR         scratch dir for the extracted MS (default: current dir)
    INSPECT_OUTDIR          where <tar>_spw_rows.csv / <tar>_history.txt are written (default: current dir)
    INSPECT_LINE_MHZ        one line frequency for every SPW (default: the M33 line from a staged tar
                            name, otherwise per SPW from M33_LINE_MHZ)
    INSPECT_HALFWIDTH_KMS   half width of the line band, default 100
    INSPECT_KEEP_MS=1       keep the extracted MS (default: remove)

M33_LINE_MHZ are LSRK centres (M33 systemic -179 km/s). The pipeline split MSs are in TOPO; the
TOPO-LSRK offset for M33 is tens of km/s at most, small against the +/-100 km/s band, so the per-SPW
line band of a split tar is approximate (good enough to say "flagged" vs "not flagged").
"""

import collections
import csv
import glob
import os
import re
import shutil
import subprocess
import tarfile

import numpy as np
from casatools import table

C_KMS = 299792.458
M33_LINE_MHZ = {"hi": 1421.2539, "oh1612": 1613.1992, "oh1665": 1666.4034, "oh1667": 1668.3634,
                "oh1720": 1721.5637}
PROJECT_LABELS = {"uid://evla/pdb/29631320": "14B-088", "uid://evla/pdb/34051870": "17B-162",
                  "uid://evla/pdb/38078528": "20A-346"}     # M33 (as logged in listobs)
FREQ_FRAMES = {0: "REST", 1: "LSRK", 2: "LSRD", 3: "BARY", 4: "GEO", 5: "TOPO", 6: "GALACTO",
               7: "LGROUP", 8: "CMB"}  # MEAS_FREQ_REF codes
MS_SUFFIXES = (".ms", ".ms.split")          # MS directory names inside the tars
NSTAT = 9
flag_chunk_elems = 2e8     # max FLAG elements read at once

staged_dir = os.environ.get("INSPECT_STAGED_DIR",
                            "/home/ekoch/projects/rrg-eros-ab/ekoch/VLAXL/staged_measurement_sets")
workdir = os.environ.get("INSPECT_WORKDIR", ".")
outdir = os.environ.get("INSPECT_OUTDIR", ".")
halfwidth_kms = float(os.environ.get("INSPECT_HALFWIDTH_KMS", "100"))
line_override = os.environ.get("INSPECT_LINE_MHZ", "").strip()
keep_ms = os.environ.get("INSPECT_KEEP_MS", "0").strip().lower() in ("1", "true", "yes")
os.makedirs(workdir, exist_ok=True)
os.makedirs(outdir, exist_ok=True)
tars = [t.strip() for t in os.environ.get("INSPECT_TARS", "m33_A+B+C+D_oh1665").split(",") if t.strip()]


def tar_path(name):
    if os.path.isabs(name):
        return name
    for cand in (name, name + ".tar", name + ".ms.tar"):
        p = os.path.join(staged_dir, cand)
        if os.path.exists(p):
            return p
    hits = sorted(glob.glob(os.path.join(staged_dir, f"*{name}*.tar")))
    if len(hits) > 1:      # e.g. an EB id that has both a speclines and a continuum tar
        spec = [h for h in hits if h.endswith(".speclines.ms.split.tar")]
        hits = spec if len(spec) == 1 else hits
    if len(hits) == 1:
        return hits[0]
    raise FileNotFoundError(f"{name}: {len(hits) or 'no'} tar match(es) in {staged_dir}"
                            + (f": {[os.path.basename(h) for h in hits]}" if hits else ""))


def base_name(path):
    b = os.path.basename(path)
    for suf in (".ms.split.tar", ".ms.tar", ".tar"):
        if b.endswith(suf):
            return b[:-len(suf)]
    return b


def check_online(path):
    """On Lustre HSM (nearline) a 'released' file is on tape only; reading it blocks until recalled."""
    if shutil.which("lfs") is None:
        return
    try:
        out = subprocess.run(["lfs", "hsm_state", path], capture_output=True, text=True, timeout=120).stdout
    except Exception:
        return
    if "released" in out:
        raise RuntimeError(f"{path} is on tape ({out.strip()}). Run 'lfs hsm_restore {path}' on a login "
                           "node and wait until 'lfs hsm_state' no longer reports 'released'.")


def extract_tar(path, dest):
    """Extract the MS in a tar into dest, stripping any leading path before the MS dir.

    Like pipeline_common.extract_ms_tar, but also accepts a pipeline '<name>.ms.split' MS dir.
    Returns the path of the extracted MS directory.
    """
    names = set()
    with tarfile.open(path, "r") as tf:
        for member in tf:
            parts = member.name.strip("/").split("/")
            if ".." in parts or not (member.isfile() or member.isdir()):
                continue
            ms_idx = next((i for i, p in enumerate(parts) if p.endswith(MS_SUFFIXES)), None)
            if ms_idx is None:
                continue
            names.add(parts[ms_idx])
            if len(names) > 1:
                raise RuntimeError(f"{path}: more than one MS in the tar: {sorted(names)}")
            member.name = "/".join(parts[ms_idx:])
            tf.extract(member, path=dest)
    if not names:
        raise RuntimeError(f"No *.ms / *.ms.split directory found in {path}")
    return os.path.join(dest, names.pop())


def line_bands(path, spw_info):
    """{spw: (line name, MHz)}: the line whose band is used for the line-band columns."""
    if line_override:
        return {s: ("INSPECT_LINE_MHZ", float(line_override)) for s in spw_info}
    m = re.match(r"m33(?:oh)?_.*_(oh\d+)(_nocontsub)?\.ms\.tar$", os.path.basename(path))
    if m and m.group(1) in M33_LINE_MHZ:
        return {s: (m.group(1), M33_LINE_MHZ[m.group(1)]) for s in spw_info}
    out = {}
    for s, info in spw_info.items():
        lo, hi = sorted((info["first"], info["last"]))
        for name, f in M33_LINE_MHZ.items():
            if lo <= f <= hi:
                out[s] = (name, f)
                break
    return out


def accumulate(acc, obs, frow, flag, weight, ch_slice):
    """Add one chunk to acc = {obs: np.array([rows, frow, allflag, flagged_pts, pts, lb_flagged, lb_pts,
    inf_w, zero_w])}.

    obs (n,), frow (n,) bool, flag (ncorr, nchan, n) bool, weight (ncorr, n) or None,
    ch_slice = slice of the line-band channels (or None).
    """
    n = len(obs)
    ncorr, nchan, _ = flag.shape
    row_flagged = flag.sum(axis=(0, 1))                                   # flagged points per row
    all_flag = row_flagged == ncorr * nchan
    if ch_slice is not None:
        lb_flagged = flag[:, ch_slice, :].sum(axis=(0, 1))
        lb_pts = ncorr * (ch_slice.stop - ch_slice.start)
    else:
        lb_flagged, lb_pts = np.zeros(n, dtype=np.int64), 0
    if weight is not None:
        inf_w = np.isinf(weight).any(axis=0)
        zero_w = (weight == 0).all(axis=0)
    else:
        inf_w = zero_w = np.zeros(n, dtype=bool)
    uniq, inv = np.unique(obs, return_inverse=True)
    stats = np.vstack([np.ones(n), frow, all_flag, row_flagged, np.full(n, ncorr * nchan),
                       lb_flagged, np.full(n, lb_pts), inf_w, zero_w])
    for k in range(len(uniq)):
        acc.setdefault(int(uniq[k]), np.zeros(NSTAT))
        acc[int(uniq[k])] += stats[:, inv == k].sum(axis=1)


def scan_dd(tb, dd, nchan, ch_slice):
    acc = {}
    sub = tb.query(f"DATA_DESC_ID=={dd}")
    try:
        nrow = sub.nrows()
        if nrow == 0:
            return acc
        ncorr = np.shape(sub.getcell("FLAG", 0))[0]
        step = max(1000, int(flag_chunk_elems // (ncorr * nchan)))
        has_w = "WEIGHT" in sub.colnames()
        for start in range(0, nrow, step):
            n = min(step, nrow - start)
            obs = sub.getcol("OBSERVATION_ID", startrow=start, nrow=n)
            frow = sub.getcol("FLAG_ROW", startrow=start, nrow=n)
            flag = sub.getcol("FLAG", startrow=start, nrow=n)              # (ncorr, nchan, n)
            weight = sub.getcol("WEIGHT", startrow=start, nrow=n) if has_w else None
            accumulate(acc, obs, frow, flag, weight, ch_slice)
    finally:
        sub.close()
    return acc


def dump_history(tb, ms, out_path):
    """Write the HISTORY table to a text file; print how many entries each origin has."""
    try:
        tb.open(os.path.join(ms, "HISTORY"))
    except Exception as exc:
        print(f"HISTORY table not readable: {exc}")
        return
    try:
        n = tb.nrows()
        if n == 0:
            print("HISTORY table is empty")
            return
        t = tb.getcol("TIME") / 86400.0
        origin = [str(x) for x in tb.getcol("ORIGIN")]
        app = [str(x) for x in tb.getcol("APPLICATION")]
        msg = [str(x) for x in tb.getcol("MESSAGE")]
    finally:
        tb.close()
    with open(out_path, "w") as fh:
        fh.write("MJD\tAPPLICATION\tORIGIN\tMESSAGE\n")
        for i in np.argsort(t, kind="stable"):
            fh.write(f"{t[i]:.5f}\t{app[i]}\t{origin[i]}\t{msg[i]}\n")
    counts = collections.Counter(o.split("::")[0] for o in origin)
    print(f"HISTORY: {n} entries, MJD {t.min():.3f}-{t.max():.3f}; by origin: "
          + ", ".join(f"{k} {v}" for k, v in counts.most_common(15)))
    print(f"Wrote {out_path}")


def pct(a, b):
    return 100.0 * a / b if b else float("nan")


for name in tars:
    path = tar_path(name)
    base = base_name(path)
    print(f"\n=== {base} ===", flush=True)
    check_online(path)
    print(f"Extracting {path} -> {workdir}", flush=True)
    ms = extract_tar(path, workdir)
    try:
        tb = table()
        tb.open(os.path.join(ms, "OBSERVATION"))
        project = [str(p) for p in tb.getcol("PROJECT")]
        tb.close()
        tb.open(os.path.join(ms, "DATA_DESCRIPTION"))
        dd_spw = [int(s) for s in tb.getcol("SPECTRAL_WINDOW_ID")]
        tb.close()
        tb.open(os.path.join(ms, "SPECTRAL_WINDOW"))
        spw_info = {}
        for i in range(tb.nrows()):
            f = np.asarray(tb.getcell("CHAN_FREQ", i)) / 1e6
            spw_info[i] = dict(nchan=len(f), first=float(f[0]), last=float(f[-1]), freqs=f,
                               frame=int(tb.getcell("MEAS_FREQ_REF", i)))
        tb.close()
        lines = line_bands(path, spw_info)

        tb.open(ms)
        print(f"MAIN: {tb.nrows()} rows; columns: {', '.join(tb.colnames())}")
        results = {}                                   # (obs, spw) -> acc row
        for dd, spw in enumerate(dd_spw):
            info = spw_info[spw]
            ch_slice = None
            lname, lfreq = lines.get(spw, (None, None))
            if lfreq:
                halfwidth = lfreq * halfwidth_kms / C_KMS
                idx = np.where(np.abs(info["freqs"] - lfreq) <= halfwidth)[0]
                if idx.size:
                    ch_slice = slice(int(idx.min()), int(idx.max()) + 1)
            desc = (f"{lname} line band channels {ch_slice.start}-{ch_slice.stop - 1}" if ch_slice
                    else "line band not covered" if lfreq or line_override else "no M33 line in SPW")
            print(f"  DD {dd} (SPW {spw}, {info['nchan']} ch, {info['first']:.3f}-{info['last']:.3f} MHz, "
                  f"{FREQ_FRAMES.get(info['frame'], info['frame'])}): {desc}", flush=True)
            for o, a in scan_dd(tb, dd, info["nchan"], ch_slice).items():
                results.setdefault((o, spw), np.zeros(NSTAT))
                results[(o, spw)] += a
        tb.close()
        dump_history(tb, ms, os.path.join(outdir, f"{base}_history.txt"))
    finally:
        if not keep_ms and os.path.exists(ms):
            shutil.rmtree(ms)

    rows_per_spw = {}
    for (o, spw), a in results.items():
        rows_per_spw[spw] = rows_per_spw.get(spw, 0) + a[0]
    ref = max(rows_per_spw, key=rows_per_spw.get)
    label = lambda o: PROJECT_LABELS.get(project[o] if o < len(project) else "?", project[o] if o < len(project) else "?")

    csv_path = os.path.join(outdir, f"{base}_spw_rows.csv")
    with open(csv_path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["obs", "project", "spw", "spw_role", "line", "spw_first_MHz", "spw_last_MHz", "rows",
                    "pct_flag_row", "pct_rows_all_flagged", "pct_points_flagged",
                    "pct_lineband_flagged", "pct_inf_weight", "pct_zero_weight"])
        for (o, spw) in sorted(results):
            a = results[(o, spw)]
            w.writerow([o, label(o), spw, "ref" if spw == ref else "other", lines.get(spw, ("",))[0],
                        round(spw_info[spw]["first"], 4), round(spw_info[spw]["last"], 4), int(a[0]),
                        round(pct(a[1], a[0]), 2), round(pct(a[2], a[0]), 2), round(pct(a[3], a[4]), 2),
                        round(pct(a[5], a[6]), 2) if a[6] else "", round(pct(a[7], a[0]), 2),
                        round(pct(a[8], a[0]), 2)])
    print(f"Wrote {csv_path}")

    head = (f"{'rows':>11} {'%rowflag':>9} {'%allflag':>9} {'%pts':>7} {'%lineband':>9} {'%infW':>7} "
            f"{'%zeroW':>7}")

    def stat_cols(a):
        return (f"{int(a[0]):>11d} {pct(a[1], a[0]):>9.1f} {pct(a[2], a[0]):>9.1f} {pct(a[3], a[4]):>7.1f} "
                f"{(format(pct(a[5], a[6]), '9.1f') if a[6] else '        -'):>9} {pct(a[7], a[0]):>7.1f} "
                f"{pct(a[8], a[0]):>7.1f}")

    # ---- summary by project x (ref | other)
    grp = {}
    for (o, spw), a in results.items():
        g = grp.setdefault((label(o), "ref" if spw == ref else "other"), np.zeros(NSTAT))
        g += a
    print(f"\nReference SPW (most rows) = SPW {ref}. Totals by project and SPW role:")
    print(f"{'project':<10} {'role':<6} {head}")
    for (p, role), a in sorted(grp.items()):
        print(f"{p:<10} {role:<6} {stat_cols(a)}")

    # ---- summary per SPW (all observations)
    per_spw = {}
    for (o, spw), a in results.items():
        per_spw.setdefault(spw, np.zeros(NSTAT))
        per_spw[spw] += a
    print("\nTotals per SPW:")
    print(f"{'spw':>4} {'line':<7} {head}")
    for spw in sorted(per_spw):
        print(f"{spw:>4} {lines.get(spw, ('-',))[0]:<7} {stat_cols(per_spw[spw])}")
    print("(%allflag = rows with every channel flagged; %lineband = flagged points in the line band only; "
          "%zeroW = rows with every WEIGHT 0)")
