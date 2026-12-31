#!/usr/bin/env python3
"""Day-1 analysis: Storm Stadium afternoon session, 2026-08-15.

One script, one pass over the raw session (racebox.csv + imu_sd/WIT38-41),
producing everything the day-1 write-up reports:

  1. run detection + calibrated GPS virtual gates -> run times
  2. IMU clock model (per-file linear fit from run-envelope
     cross-correlation against the RaceBox) -> synchronized IMU windows
  3. per-run metrics: vmax, peak lateral g, roll-rate RMS, roll-rate
     per unit lateral-acceleration rate, roll gradient (accel-minus-v*yaw
     gravity-leak method), grip ceiling raw + roll-corrected
  4. processed tables (CSV/JSON) into data/<session>/processed/
  5. standalone SVG figures into figures/day1/
  6. optionally the assembled log post (--post PATH), with the same
     figures inlined using the site's CSS color tokens

Only numpy is required. Colors validated (dataviz six checks, dark
surface #14171c): Normal #4d7fc9, Sport+ #a9631c.

Usage:
  python3 tools/day1_analysis.py                 # tables + figures
  python3 tools/day1_analysis.py --post PATH     # ...and the post
"""
import argparse
import datetime as dt
import json
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from imu_characterize import (  # noqa: E402
    ACC_SCALE,
    GYR_SCALE,
    parse_flag61,
    parse_standard,
)

REPO = HERE.parent
SESSION = REPO / "data" / "20260815_afternoon"
PROCESSED = SESSION / "processed"
FIGURES = REPO / "figures" / "day1"
MPH2MPS = 0.44704
R_E = 6371000.0
G0 = 9.81
IMU_FILES = ["WIT38.TXT", "WIT39.TXT", "WIT40.TXT", "WIT41.TXT"]

# calibrated gate shifts (fit to owner-remembered official times, rms 0.11 s)
START_SHIFT_M = 2.0
FINISH_SHIFT_M = 23.0
GATE_HALF_WIDTH_M = 12.0

MODES = ["Normal", "Sport+", "Normal", "Sport+", "Normal", "Sport+"]
IDX_N = (0, 2, 4)
IDX_S = (1, 3, 5)
C_N = "#4d7fc9"          # Normal  (validated)
C_S = "#a9631c"          # Sport+  (validated; site ramp ember)

# Two palettes for the same figure code: the site's CSS tokens when the
# SVG is inlined in the post, concrete hex (the same token values, dark
# theme) when written as standalone files. Applied via use_palette().
PALETTES = {
    "site": dict(INK="var(--ink)", DIM="var(--ink-dim)", GRID="var(--grid)",
                 STRONG="var(--grid-strong)", SURF="var(--panel-deep)",
                 MONO="font-family:var(--font-data),monospace;", BG=None),
    "standalone": dict(INK="#e8ebee", DIM="#8b95a3", GRID="#2a313b",
                       STRONG="#3a434f", SURF="#171b21",
                       MONO="font-family:ui-monospace,SFMono-Regular,Menlo,"
                            "Consolas,monospace;", BG="#14171c"),
}
INK = DIM = GRID = STRONG = SURF = MONO = BG = None


def use_palette(name):
    globals().update(PALETTES[name])

# site speed ramp stops (app/lap-color.ts), eased t^1.25
RAMP = [(0.0, (0xA9, 0x63, 0x1C)), (0.5, (0xF2, 0xA3, 0x3C)),
        (0.85, (0xFC, 0xD9, 0xA0)), (1.0, (0xFF, 0xF6, 0xE8))]


def ramp_color(t):
    t = min(1.0, max(0.0, t)) ** 1.25
    for (t0, c0), (t1, c1) in zip(RAMP, RAMP[1:]):
        if t <= t1:
            f = (t - t0) / (t1 - t0)
            return "#%02x%02x%02x" % tuple(
                int(round(a + f * (b - a))) for a, b in zip(c0, c1))
    return "#fff6e8"


# ---------------------------------------------------------------- racebox
# The RaceBox app writes Speed in whichever unit the app is set to. Snap the
# median column/GPS-ground-speed ratio to a known unit; refuse anything else.
SPEED_UNITS = {"m/s": 1.0, "km/h": 1 / 3.6, "mph": MPH2MPS, "kn": 0.514444}
RB_COLS = ("Time", "Latitude", "Longitude", "Speed", "GForceX", "GForceY",
           "GyroZ")


def load_racebox(path=None):
    """RaceBox "Track Session" CSV -> dict of arrays (columns by header name).

    Preamble of Key,Value lines, then the header row starting "Record,".
    Speed is converted to m/s after validating its unit against GPS ground
    speed from position deltas.
    """
    path = SESSION / "racebox.csv" if path is None else Path(path)
    lines = path.read_text(errors="replace").splitlines()
    hdr = next(i for i, l in enumerate(lines) if l.startswith("Record,"))
    names = [c.strip() for c in lines[hdr].split(",")]
    missing = [c for c in RB_COLS if c not in names]
    assert not missing, f"racebox.csv: missing columns {missing}; found {names}"
    col = {c: names.index(c) for c in RB_COLS}
    rows = [l.split(",") for l in lines[hdr + 1:]
            if l.count(",") >= len(names) - 1]
    t = [dt.datetime.fromisoformat(p[col["Time"]]) for p in rows]

    def num(name):
        return np.array([float(p[col[name]]) for p in rows])

    d = {
        "t0": t[0],
        "ts": np.array([(x - t[0]).total_seconds() for x in t]),
        "lat": num("Latitude"),
        "lon": num("Longitude"),
        "gx": num("GForceX"),
        "gy": num("GForceY"),
        "yaw": num("GyroZ"),
    }
    la0 = np.radians(d["lat"].mean())
    lo0 = np.radians(d["lon"].mean())
    d["E"] = R_E * np.cos(la0) * (np.radians(d["lon"]) - lo0)
    d["N"] = R_E * (np.radians(d["lat"]) - la0)

    speed_col = num("Speed")
    dts = np.maximum(np.diff(d["ts"]), 1e-3)
    v_gps = np.hypot(np.diff(d["E"]), np.diff(d["N"])) / dts
    moving = v_gps > 3
    if moving.sum() > 100:
        ratio = float(np.median(speed_col[1:][moving] / v_gps[moving]))
        unit = min(SPEED_UNITS, key=lambda u: abs(1 / SPEED_UNITS[u] - ratio))
        assert abs(1 / SPEED_UNITS[unit] - ratio) < 0.25 / SPEED_UNITS[unit], (
            f"racebox.csv: Speed/GPS ratio {ratio:.3f} matches no known unit")
    else:                       # too little motion to tell; app default
        unit = "mph"
    d["speed_unit"] = unit
    d["v"] = speed_col * SPEED_UNITS[unit]
    return d


def find_runs(d):
    """Movement bouts, geometric anchors, calibrated gates, crossing times."""
    ts, v, gx, E, N = d["ts"], d["v"], d["gx"], d["E"], d["N"]
    mov = v > 4
    edges = np.flatnonzero(np.diff(mov.astype(int)))
    bouts, start = [], None
    for e in edges:
        if mov[e + 1]:
            start = e + 1
        elif start is not None:
            if ts[e] - ts[start] > 20 and v[start:e].max() > 20:
                bouts.append((start, e))
            start = None

    sa, sd_, fa, fd_ = [], [], [], []
    for a, b in bouts:
        a0 = a
        while a0 > 0 and v[a0 - 1] > 0.5:
            a0 -= 1
        iv = np.flatnonzero(v[a0:b] >= 5.0)[0] + a0
        f = (5.0 - v[iv - 1]) / max(v[iv] - v[iv - 1], 1e-6)
        sa.append([E[iv - 1] + f * (E[iv] - E[iv - 1]),
                   N[iv - 1] + f * (N[iv] - N[iv - 1])])
        u = np.array([E[iv + 5] - E[iv - 1], N[iv + 5] - N[iv - 1]])
        sd_.append(u / np.linalg.norm(u))
        k = None
        for i in range(b - 8, a + 8, -1):
            if (gx[i:i + 8] < -0.45).all():
                w2 = np.flatnonzero((ts >= ts[i]) & (ts <= ts[i] + 6))
                if len(w2) and v[w2].min() < 6:
                    k = i
                    break
        if k is None:
            fa.append(None)
            continue
        while k > a and gx[k - 1] < -0.30:
            k -= 1
        j, dist = k, 0.0
        while j > 0 and dist < 5.0:
            dist += float(np.hypot(E[j] - E[j - 1], N[j] - N[j - 1]))
            j -= 1
        fa.append([E[j], N[j]])
        u = np.array([E[k] - E[k - 8], N[k] - N[k - 8]])
        fd_.append(u / np.linalg.norm(u))

    P0 = np.median(np.array(sa), axis=0)
    u0 = np.median(np.array(sd_), axis=0)
    u0 /= np.linalg.norm(u0)
    P1 = np.median(np.array([x for x in fa if x is not None]), axis=0)
    u1 = np.median(np.array(fd_), axis=0)
    u1 /= np.linalg.norm(u1)
    P0 = P0 + START_SHIFT_M * u0
    P1 = P1 - FINISH_SHIFT_M * u1

    def crossing(P, u, lo, hi, vmin, width=GATE_HALF_WIDTH_M):
        dE = E[lo:hi] - P[0]
        dN = N[lo:hi] - P[1]
        s = dE * u[0] + dN * u[1]
        r = -dE * u[1] + dN * u[0]
        ok = np.flatnonzero((s[:-1] < 0) & (s[1:] >= 0)
                            & (np.abs(r[:-1]) < width) & (v[lo:hi][:-1] > vmin))
        if not len(ok):
            return None
        i = ok[0] + lo
        den = (s[ok[0] + 1] - s[ok[0]]) or 1e-9
        return ts[i] + (-s[ok[0]] / den) * (ts[i + 1] - ts[i])

    runs = []
    for a, b in bouts:
        a0 = max(0, a - 100)
        t_s = crossing(P0, u0, a0, min(b, a0 + 1000), 1.0)
        t_f = crossing(P1, u1, a, min(len(v) - 1, b + 50), 5.0)
        runs.append({"a": a, "b": b, "t_s": t_s, "t_f": t_f,
                     "time": t_f - t_s})
    return runs, (P0, u0), (P1, u1)


# ------------------------------------------------------------------ IMU
def load_imu_file(name, t0):
    """One WITn.TXT -> device time [s since RaceBox t0], acc [g], gyr [deg/s].

    Frames are 28-byte 0x55 0x61 records with the device RTC appended;
    every frame is kept here (the fusion loop repeats values in ~48% of
    frames — dedupe where a spectrum or a clean sample count matters).
    """
    buf = (SESSION / "imu_sd" / name).read_bytes()
    rows = parse_flag61(buf)
    if rows is None:
        rows, _ = parse_standard(buf)
    rows = [r for r in rows if r["t"] is not None]
    t = np.array([(r["t"] - t0).total_seconds() for r in rows])
    acc = np.array([r["acc"] for r in rows], float) * ACC_SCALE
    gyr = np.array([r["gyr"] for r in rows], float) * GYR_SCALE
    # The device RTC occasionally steps back ~170 ms (see imu_characterize's
    # "timestamps monotonic" WARN); the interpolations below need a
    # monotonic time base, so order by device time (stable sort).
    order = np.argsort(t, kind="stable")
    return t[order], acc[order], gyr[order]


def dedupe(acc, gyr):
    """Mask keeping only frames whose acc OR gyr changed vs the previous."""
    return np.concatenate(([True], (np.diff(acc, axis=0) != 0).any(axis=1)
                           | (np.diff(gyr, axis=0) != 0).any(axis=1)))


# ------------------------------------------------------------- svg utils
W = 760


def svg_open(h, label):
    """Inline form for the post; standalone files add xmlns + a background."""
    if BG is None:
        return (f'<svg viewBox="0 0 {W} {h}" role="img" aria-label="{label}" '
                f'style="display:block;width:100%;height:auto">')
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {h}" '
            f'width="{W}" height="{h}" role="img" aria-label="{label}">'
            f'<rect width="{W}" height="{h}" fill="{BG}"/>')


def txt(x, y, s, size=10, fill=None, anchor="start", extra="", halo=False):
    fill = DIM if fill is None else fill
    h = (f' stroke="{SURF}" stroke-width="3" paint-order="stroke"'
         if halo else "")
    return (f'<text x="{x:.1f}" y="{y:.1f}" style="{MONO}font-size:{size}px;'
            f'letter-spacing:0.06em" fill="{fill}" '
            f'text-anchor="{anchor}"{h}{extra}>{s}</text>')


def legend(x, y, entries):
    out, dx = [], 0
    for color, name in entries:
        out.append(f'<rect x="{x+dx}" y="{y-8}" width="10" height="10" '
                   f'rx="2" fill="{color}"/>')
        out.append(txt(x + dx + 15, y + 1, name, 10, INK))
        dx += 15 + 8 * len(name) + 26
    return "".join(out)


def path_of(X, Y, step=1):
    pts = [f"{X[i]:.1f},{Y[i]:.1f}" for i in range(0, len(X), step)]
    return "M" + "L".join(pts)


# ------------------------------------------------------------------ figs
def fig_map(d, runs, gates0, gates1):
    r6 = runs[5]
    a, b = r6["a"], r6["b"]
    seg = np.flatnonzero((d["ts"] >= r6["t_s"] - 1) & (d["ts"] <= r6["t_f"] + 3))
    E, N, v = d["E"][seg], d["N"][seg], d["v"][seg]
    h = 560
    pad = 46
    minE, maxE = E.min(), E.max()
    minN, maxN = N.min(), N.max()
    sc = min((W - 2 * pad) / (maxE - minE), (h - 2 * pad) / (maxN - minN))
    X = pad + (E - minE) * sc + ((W - 2 * pad) - (maxE - minE) * sc) / 2
    Y = h - pad - (N - minN) * sc - ((h - 2 * pad) - (maxN - minN) * sc) / 2
    vmin, vmax = v.min(), v.max()
    parts = [svg_open(h, "Course map of run 6, colored by speed")]
    # speed-colored chunks (24 levels merged)
    lev = np.clip(((v - vmin) / (vmax - vmin) * 23).astype(int), 0, 23)
    i = 0
    while i < len(X) - 1:
        j = i
        while j < len(X) - 1 and lev[j] == lev[i]:
            j += 1
        col = ramp_color((lev[i] + 0.5) / 24)
        parts.append(f'<path d="{path_of(X[i:j+1], Y[i:j+1])}" fill="none" '
                     f'stroke="{col}" stroke-width="3" stroke-linecap="round" '
                     f'stroke-linejoin="round"/>')
        i = j
    # gates
    for (P, u), name in [(gates0, "START"), (gates1, "FINISH")]:
        gx_ = pad + (P[0] - minE) * sc + ((W - 2 * pad) - (maxE - minE) * sc) / 2
        gy_ = h - pad - (P[1] - minN) * sc - ((h - 2 * pad) - (maxN - minN) * sc) / 2
        px, py = -u[1], u[0]
        L = 14 * sc if 14 * sc > 18 else 18
        parts.append(f'<line x1="{gx_-px*L:.1f}" y1="{gy_+py*L:.1f}" '
                     f'x2="{gx_+px*L:.1f}" y2="{gy_-py*L:.1f}" '
                     f'stroke="{INK}" stroke-width="2"/>')
        parts.append(txt(gx_, gy_ + (26 if name == "START" else -18), name,
                         10, INK, "middle"))
    # scale bar 50 m
    bx = W - pad - 50 * sc
    parts.append(f'<line x1="{bx:.1f}" y1="{h-18}" x2="{W-pad}" y2="{h-18}" '
                 f'stroke="{DIM}" stroke-width="2"/>')
    parts.append(txt(W - pad - 25 * sc, h - 26, "50 M", 9, DIM, "middle"))
    # speed legend ramp
    for i in range(24):
        parts.append(f'<rect x="{pad+i*5}" y="{h-24}" width="5" height="6" '
                     f'fill="{ramp_color((i+0.5)/24)}"/>')
    parts.append(txt(pad, h - 30, f"{vmin/MPH2MPS:.0f} MPH", 9, DIM))
    parts.append(txt(pad + 120, h - 30, f"{vmax/MPH2MPS:.0f} MPH", 9, DIM))
    parts.append("</svg>")
    return "".join(parts)


def fig_times(runs):
    times = [r["time"] for r in runs]
    h = 300
    padl, padr, padt, padb = 64, 24, 30, 44
    y0, y1 = 50.8, 53.6
    def ymap(t):
        return padt + (y1 - t) / (y1 - y0) * (h - padt - padb)
    def xmap(i):
        return padl + (i + 0.5) * (W - padl - padr) / 6
    parts = [svg_open(
        h,
        "GPS virtual-gate estimates for three unmatched competition runs per PASM mode",
    )]
    for g in [51, 52, 53]:
        parts.append(f'<line x1="{padl}" y1="{ymap(g):.1f}" x2="{W-padr}" '
                     f'y2="{ymap(g):.1f}" stroke="{GRID}" stroke-width="1"/>')
        parts.append(txt(padl - 10, ymap(g) + 3, f"{g}.0", 10, DIM, "end"))
    for i, t in enumerate(times):
        c = C_N if MODES[i] == "Normal" else C_S
        x, y = xmap(i), ymap(t)
        parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="7" fill="{c}" '
                     f'stroke="{SURF}" stroke-width="2">'
                     f'<title>Run {i+1} · {MODES[i]} · {t:.1f} s</title></circle>')
        parts.append(txt(x, y - 14, f"{t:.1f}", 10, INK, "middle"))
        parts.append(txt(x, h - padb + 18, f"RUN {i+1}", 9, DIM, "middle"))
        parts.append(txt(x, h - padb + 31, MODES[i].upper(), 9,
                         C_N if MODES[i] == "Normal" else C_S, "middle"))
    parts.append(txt(8, padt - 12, "RUN TIME · S", 9, DIM))
    parts.append(legend(padl + 96, padt - 20, [(C_N, "NORMAL"), (C_S, "SPORT+")]))
    parts.append("</svg>")
    return "".join(parts)


def fig_speed(d, runs):
    h = 320
    padl, padr, padt, padb = 64, 24, 34, 40
    parts = [svg_open(h, "Speed against course distance, best Normal vs best Sport+ run")]
    vmax_all = 0
    series = []
    for idx, color, name in [(4, C_N, "RUN 5 · NORMAL"), (5, C_S, "RUN 6 · SPORT+")]:
        r = runs[idx]
        seg = np.flatnonzero((d["ts"] >= r["t_s"]) & (d["ts"] <= r["t_f"]))
        E, N, v = d["E"][seg], d["N"][seg], d["v"][seg] / MPH2MPS
        s = np.concatenate(([0], np.cumsum(np.hypot(np.diff(E), np.diff(N)))))
        series.append((s, v, color, name))
        vmax_all = max(vmax_all, v.max())
    smax = max(s[-1] for s, *_ in series)
    def xmap(x):
        return padl + x / smax * (W - padl - padr)
    def ymap(y):
        return padt + (vmax_all * 1.06 - y) / (vmax_all * 1.06) * (h - padt - padb)
    for g in [0, 20, 40, 60]:
        parts.append(f'<line x1="{padl}" y1="{ymap(g):.1f}" x2="{W-padr}" '
                     f'y2="{ymap(g):.1f}" stroke="{GRID}" stroke-width="1"/>')
        parts.append(txt(padl - 10, ymap(g) + 3, str(g), 10, DIM, "end"))
    for m in range(0, int(smax) + 1, 200):
        parts.append(txt(xmap(m), h - padb + 18, f"{m} M", 9, DIM, "middle"))
    for s, v, color, name in series:
        X = xmap(s)
        Y = ymap(v)
        parts.append(f'<path d="{path_of(X, Y, 2)}" fill="none" stroke="{color}" '
                     f'stroke-width="2" stroke-linecap="round" '
                     f'stroke-linejoin="round"/>')
    parts.append(txt(8, padt - 12, "SPEED · MPH", 9, DIM))
    parts.append(legend(padl + 96, padt - 20, [(C_N, "RUN 5 · NORMAL"), (C_S, "RUN 6 · SPORT+")]))
    parts.append("</svg>")
    return "".join(parts)


def fig_gg(d, runs):
    h = 430
    cx, cy = W / 2, (h - 26) / 2 + 4
    sc = 150
    parts = [svg_open(h, "Lateral versus longitudinal acceleration by PASM mode")]
    for g in [0.5, 1.0]:
        parts.append(f'<circle cx="{cx}" cy="{cy}" r="{g*sc:.1f}" fill="none" '
                     f'stroke="{GRID}" stroke-width="1"/>')
    parts.append(f'<line x1="{cx-1.25*sc}" y1="{cy}" x2="{cx+1.25*sc}" y2="{cy}" '
                 f'stroke="{GRID}" stroke-width="1"/>')
    parts.append(f'<line x1="{cx}" y1="{cy-1.3*sc}" x2="{cx}" y2="{cy+1.3*sc}" '
                 f'stroke="{GRID}" stroke-width="1"/>')
    # registered-prediction band 0.75-0.85 g
    parts.append(f'<circle cx="{cx}" cy="{cy}" r="{0.75*sc:.1f}" fill="none" '
                 f'stroke="{STRONG}" stroke-width="1"/>')
    parts.append(f'<circle cx="{cx}" cy="{cy}" r="{0.85*sc:.1f}" fill="none" '
                 f'stroke="{STRONG}" stroke-width="1"/>')
    parts.append(txt(cx, cy - 0.80 * sc - 6, "REGISTERED PREDICTION · 0.75–0.85 G",
                     9, DIM, "middle", halo=True))
    for want, color in [("Normal", C_N), ("Sport+", C_S)]:
        for i, r in enumerate(runs):
            if MODES[i] != want:
                continue
            seg = np.flatnonzero((d["ts"] >= r["t_s"]) & (d["ts"] <= r["t_f"]))
            X = cx + d["gy"][seg] * sc
            Y = cy + d["gx"][seg] * sc * -1
            parts.append(f'<path d="{path_of(X, Y, 2)}" fill="none" '
                         f'stroke="{color}" stroke-width="1.2" '
                         f'stroke-opacity="0.75" stroke-linejoin="round"/>')
    for g in [0.5, 1.0]:            # ring labels on the sparse diagonal, haloed
        parts.append(txt(cx + g * sc * 0.707 + 3, cy + g * sc * 0.707 + 10,
                         f"{g:.1f} G", 9, DIM, "start", halo=True))
    parts.append(txt(cx + 1.25 * sc + 8, cy + 3, "LAT G →", 9, DIM,
                     halo=True))
    parts.append(txt(cx + 8, cy - 1.3 * sc + 8, "ACCEL ↑", 9, DIM, halo=True))
    parts.append(txt(cx + 8, cy + 1.3 * sc - 2, "BRAKE ↓", 9, DIM, halo=True))
    parts.append(legend(24, 22, [(C_N, "NORMAL RUNS 1·3·5"), (C_S, "SPORT+ RUNS 2·4·6")]))
    parts.append("</svg>")
    return "".join(parts)


# Which SD file holds which runs. A new WITn.TXT opens at every IMU
# power-on; WIT39 (29.6 min) spans runs 1-4 and WIT40 spans runs 5-6 once
# their clocks are corrected. WIT38/WIT41 are short pre/post-session
# fragments (kept raw for completeness, no run inside them).
IMU_RUN_FILES = [("WIT39.TXT", [0, 1, 2, 3]), ("WIT40.TXT", [4, 5])]
OFF_SEARCH = np.arange(100, 220, 0.2)   # s; the device clock trailed GPS
EXPORT_PRE_S, EXPORT_POST_S = 3.0, 6.0  # per-run export window margins


def analyze_imu(d, runs):
    """Per-file clock fit (envelope xcorr vs RaceBox) + per-run metrics.

    The IMU's tick is a clean 5 ms RELATIVE, but absolute rate runs ~2%
    slow and the offset re-arms each power-on: fit OFF(t)=a+b*t per file
    from per-run cross-correlation, then window with the corrected clock
    (wall = device + OFF).
    """
    out = {"roll": [None] * 6, "corr_ay": [None] * 6, "xc": [None] * 6,
           "off": [None] * 6, "file": [None] * 6, "fits": [], "anchors": [],
           "windows": [None] * 6, "norm": [None] * 6}
    rb_env_t = d["ts"]
    rb_env = np.hypot(d["gx"], d["gy"])
    for name, runidx in IMU_RUN_FILES:
        pt, acc, gyr = load_imu_file(name, d["t0"])
        paxy = np.hypot(acc[:, 0], acc[:, 1])
        anchors = []
        for ri in runidx:
            s, f = runs[ri]["t_s"], runs[ri]["t_f"]
            grid = np.arange(s - 15, f + 15, 0.2)
            rbv = np.interp(grid, rb_env_t, rb_env)
            best, boff = -9, None
            for OFF in OFF_SEARCH:
                pv = np.interp(grid - OFF, pt, paxy, left=0, right=0)
                c = np.corrcoef(rbv, pv)[0, 1]
                if c > best:
                    best, boff = c, OFF
            anchors.append((0.5 * (s + f), boff))
            out["xc"][ri] = float(best)
            out["anchors"].append({"imu_file": name, "run": ri + 1,
                                   "t_mid_s": 0.5 * (s + f),
                                   "offset_s": float(boff),
                                   "xcorr": float(best)})
        x = np.array([a[0] for a in anchors])
        y = np.array([a[1] for a in anchors])
        b, a = np.polyfit(x, y, 1) if len(x) > 1 else (0.0, y[0])
        out["fits"].append({"imu_file": name, "runs": [r + 1 for r in runidx],
                            "intercept_s": float(a), "slope": float(b),
                            "n_anchors": len(x)})
        keep = dedupe(acc, gyr)
        for ri in runidx:
            s, f = runs[ri]["t_s"], runs[ri]["t_f"]
            OFF = a + b * 0.5 * (s + f)
            m = (pt >= s - OFF) & (pt <= f - OFF)
            out["roll"][ri] = float(np.sqrt(np.mean(gyr[m, 0] ** 2)))
            grid = np.arange(s + 1, f - 1, 0.2)
            pay = np.interp(grid, pt[m] + OFF, acc[m, 1])
            rgy = np.interp(grid, rb_env_t, d["gy"])
            out["corr_ay"][ri] = float(np.corrcoef(pay, rgy)[0, 1])
            out["off"][ri] = float(OFF)
            out["file"][ri] = name
            w = keep & (pt + OFF >= s - EXPORT_PRE_S) & (pt + OFF <= f + EXPORT_POST_S)
            out["windows"][ri] = (pt[w] + OFF, acc[w], gyr[w])
    # roll rate normalized by lateral-accel rate (RaceBox), per run
    for i, r in enumerate(runs):
        m = (d["ts"] >= r["t_s"]) & (d["ts"] <= r["t_f"])
        aydot = np.sqrt(np.mean(np.gradient(d["gy"][m], d["ts"][m]) ** 2))
        out["norm"][i] = out["roll"][i] / aydot
    out["off_first"], out["off_last"] = out["off"][0], out["off"][-1]
    out["norm_n"] = float(np.mean([out["norm"][i] for i in IDX_N]))
    out["norm_s"] = float(np.mean([out["norm"][i] for i in IDX_S]))
    return out


def fig_roll(roll_rms):
    h = 300
    padl, padr, padt, padb = 64, 24, 34, 44
    ymax = max(roll_rms) * 1.25
    def ymap(v):
        return padt + (ymax - v) / ymax * (h - padt - padb)
    def xmap(i):
        return padl + (i + 0.5) * (W - padl - padr) / 6
    parts = [svg_open(h, "Roll-rate RMS per run by PASM mode, from the console-mounted IMU")]
    for g in range(0, int(ymax) + 1, 2):
        parts.append(f'<line x1="{padl}" y1="{ymap(g):.1f}" x2="{W-padr}" '
                     f'y2="{ymap(g):.1f}" stroke="{GRID}" stroke-width="1"/>')
        parts.append(txt(padl - 10, ymap(g) + 3, f"{g}", 10, DIM, "end"))
    bw = 24
    for i, v in enumerate(roll_rms):
        c = C_N if MODES[i] == "Normal" else C_S
        x = xmap(i) - bw / 2
        y = ymap(v)
        parts.append(f'<path d="M{x:.1f},{ymap(0):.1f} L{x:.1f},{y+4:.1f} '
                     f'Q{x:.1f},{y:.1f} {x+4:.1f},{y:.1f} L{x+bw-4:.1f},{y:.1f} '
                     f'Q{x+bw:.1f},{y:.1f} {x+bw:.1f},{y+4:.1f} '
                     f'L{x+bw:.1f},{ymap(0):.1f} Z" fill="{c}">'
                     f'<title>Run {i+1} · {MODES[i]} · {v:.2f} deg/s RMS</title></path>')
        parts.append(txt(xmap(i), y - 8, f"{v:.2f}", 10, INK, "middle"))
        parts.append(txt(xmap(i), h - padb + 18, f"RUN {i+1}", 9, DIM, "middle"))
        parts.append(txt(xmap(i), h - padb + 31, MODES[i].upper(), 9,
                         C_N if MODES[i] == "Normal" else C_S, "middle"))
    parts.append(f'<line x1="{padl}" y1="{ymap(0):.1f}" x2="{W-padr}" '
                 f'y2="{ymap(0):.1f}" stroke="{STRONG}" stroke-width="1"/>')
    parts.append(txt(8, padt - 12, "ROLL-RATE RMS · °/S", 9, DIM))
    parts.append(legend(padl + 96, padt - 20, [(C_N, "NORMAL"), (C_S, "SPORT+")]))
    parts.append("</svg>")
    return "".join(parts)


def roll_gradient(d, runs):
    """Roll angle from the accelerometer/kinematic disagreement:
    phi ~ (ay_accel - v*yaw_rate)/g at quasi-steady cornering samples.
    Same-device (RaceBox) only — cross-device versions are biased by the
    +-130 ms clock residual. Returns per-run slopes + pooled points."""
    ay_kin = d["v"] * np.radians(d["yaw"]) / G0
    slopes, pts, samples = [], {"Normal": [], "Sport+": []}, []
    for ri, r in enumerate(runs):
        g = np.arange(r["t_s"] + 1, r["t_f"] - 1, 0.04)
        ayk = np.interp(g, d["ts"], ay_kin)
        aym = np.interp(g, d["ts"], d["gy"])
        v = np.interp(g, d["ts"], d["v"])
        gx = np.interp(g, d["ts"], d["gx"])
        day = np.gradient(ayk, g)
        qs = QS_MASK(ayk, day, v, gx)
        phi = np.degrees(aym[qs] - ayk[qs])
        slopes.append(float(np.polyfit(ayk[qs], phi, 1)[0]))
        pts[MODES[ri]] += list(zip(ayk[qs], phi))
        samples += [(ri + 1, MODES[ri], t, a, p)
                    for t, a, p in zip(g[qs], ayk[qs], phi)]
    return slopes, pts, samples


# quasi-steady cornering mask for the roll-gradient regression:
# cornering hard enough to matter, lateral acceleration not ramping,
# rolling, and not under significant braking/throttle.
QS_MASK_DEF = {"abs_ay_kin_g_min": 0.30, "abs_day_gps_max": 0.30,
               "speed_mps_min": 8.0, "abs_along_g_max": 0.25}


def QS_MASK(ayk, day, v, gx):
    m = QS_MASK_DEF
    return ((np.abs(ayk) > m["abs_ay_kin_g_min"])
            & (np.abs(day) < m["abs_day_gps_max"])
            & (v > m["speed_mps_min"]) & (np.abs(gx) < m["abs_along_g_max"]))


def fig_rollgrad(slopes, pts):
    h = 380
    padl, padr, padt, padb = 64, 24, 34, 44
    x0, x1, y0, y1 = -1.15, 1.15, -4.4, 4.4
    def xm(x):
        return padl + (x - x0) / (x1 - x0) * (W - padl - padr)
    def ym(y):
        return padt + (y1 - y) / (y1 - y0) * (h - padt - padb)
    parts = [svg_open(h, "Roll angle versus lateral acceleration by PASM mode")]
    parts.append(f'<line x1="{xm(x0)}" y1="{ym(0):.1f}" x2="{xm(x1)}" '
                 f'y2="{ym(0):.1f}" stroke="{GRID}" stroke-width="1"/>')
    parts.append(f'<line x1="{xm(0):.1f}" y1="{padt}" x2="{xm(0):.1f}" '
                 f'y2="{h-padb}" stroke="{GRID}" stroke-width="1"/>')
    for gv in [-1.0, -0.5, 0.5, 1.0]:
        parts.append(txt(xm(gv), h - padb + 16, f"{gv:+.1f} G", 9, DIM, "middle"))
    for dv in [-4, -2, 2, 4]:
        parts.append(txt(padl - 8, ym(dv) + 3, f"{dv:+d}°", 9, DIM, "end"))
    for mode, color in [("Normal", C_N), ("Sport+", C_S)]:
        p = pts[mode][:: max(1, len(pts[mode]) // 300)]
        for x, y in p:
            if x0 < x < x1 and y0 < y < y1:
                parts.append(f'<circle cx="{xm(x):.1f}" cy="{ym(y):.1f}" r="2" '
                             f'fill="{color}" fill-opacity="0.5"/>')
    for mode, color, idxs in [("Normal", C_N, (0, 2, 4)),
                              ("Sport+", C_S, (1, 3, 5))]:
        # binned means: the trend the fit follows, visible over the cloud
        arr = np.array(pts[mode])
        for b0 in np.arange(-1.1, 1.1, 0.2):
            mb = (arr[:, 0] >= b0) & (arr[:, 0] < b0 + 0.2)
            if mb.sum() >= 12 and y0 < arr[mb, 1].mean() < y1:
                parts.append(f'<circle cx="{xm(b0+0.1):.1f}" '
                             f'cy="{ym(arr[mb,1].mean()):.1f}" r="5" '
                             f'fill="{color}" stroke="{SURF}" stroke-width="2"/>')
        s = np.mean([slopes[i] for i in idxs])
        parts.append(f'<line x1="{xm(-1.1):.1f}" y1="{ym(-1.1*s):.1f}" '
                     f'x2="{xm(1.1):.1f}" y2="{ym(1.1*s):.1f}" stroke="{color}" '
                     f'stroke-width="2"/>')
        parts.append(txt(xm(1.1) - 4, ym(1.1 * s) + (14 if mode == "Sport+" else -8),
                         f"{s:+.1f}°/G {mode.upper()}", 9, INK, "end", halo=True))
    parts.append(txt(8, padt - 12, "ROLL ANGLE FROM ACCEL/KINEMATIC SPLIT · °", 9, DIM))
    parts.append(legend(padl + 250, padt - 20, [(C_N, "NORMAL"), (C_S, "SPORT+")]))
    parts.append("</svg>")
    return "".join(parts)


def figure(svg, num, title, note):
    return (f'<figure class="log-figure">{svg}<figcaption>'
            f'<span>FIG {num:02d}</span><span>{title}</span>'
            f'<span>{note}</span></figcaption></figure>\n')


FIGURE_SPECS = [
    # key, file stem, number, title, note
    ("MAP", "fig01_course_map", 1,
     "RUN 6 · GPS PATH, SPEED-COLORED · VIRTUAL GATES", "RACEBOX MINI S · 25 HZ"),
    ("TIMES", "fig02_run_times", 2,
     "GPS VIRTUAL-GATE ESTIMATES · THREE UNMATCHED RUNS PER MODE",
     "SHOWN TO 0.1 S · CALIBRATION RMS 0.11 S · STORM STADIUM · 2026-08-15"),
    ("SPEED", "fig03_speed_distance", 3,
     "SPEED VS COURSE DISTANCE · BEST RUN PER MODE", "RACEBOX MINI S · 25 HZ"),
    ("GG", "fig04_gg_diagram", 4,
     "G-G DIAGRAM BY PASM MODE · ALL SIX RUNS",
     "ROOF-MOUNTED · UNCORRECTED FOR BODY ROLL"),
    ("ROLL", "fig05_roll_rate_rms", 5,
     "ROLL-RATE RMS PER RUN · CONSOLE-MOUNTED IMU",
     "WT901SDCL-BT50 · CLOCK SYNCED TO GPS"),
    ("RGRAD", "fig06_roll_gradient", 6,
     "ROLL ANGLE VS LATERAL G · QUASI-STEADY SAMPLES",
     "RACEBOX ACCEL MINUS V×YAW · SELF-CONSISTENT"),
]


def render_figures(R):
    """All six SVGs under the currently selected palette -> {key: svg}."""
    d, runs = R["d"], R["runs"]
    return {
        "MAP": fig_map(d, runs, R["gate_start"], R["gate_finish"]),
        "TIMES": fig_times(runs),
        "SPEED": fig_speed(d, runs),
        "GG": fig_gg(d, runs),
        "ROLL": fig_roll(R["imu"]["roll"]),
        "RGRAD": fig_rollgrad(R["rg_slopes"], R["rg_pts"]),
    }


# --------------------------------------------------------------- analysis
def analyze():
    """Everything the post reports, as one dict of arrays and scalars."""
    d = load_racebox()
    runs, gate_start, gate_finish = find_runs(d)
    imu = analyze_imu(d, runs)

    lat = [float(np.abs(d["gy"][r["a"]:r["b"]]).max()) for r in runs]
    brake = [float(-d["gx"][r["a"]:r["b"]].min()) for r in runs]
    vmax = [float(d["v"][r["a"]:r["b"]].max()) for r in runs]
    corner = (d["v"] > 8) & (np.abs(d["gy"]) > 0.3)
    in_runs = np.zeros(len(d["ts"]), bool)
    for r in runs:
        in_runs |= (d["ts"] >= r["t_s"]) & (d["ts"] <= r["t_f"])
    lat_p95 = float(np.percentile(np.abs(d["gy"][corner & in_runs]), 95))
    lat_max = float(np.abs(d["gy"][corner & in_runs]).max())

    rg_slopes, rg_pts, rg_samples = roll_gradient(d, runs)
    rgn = float(np.mean([rg_slopes[i] for i in IDX_N]))
    rgs = float(np.mean([rg_slopes[i] for i in IDX_S]))
    grad_rad = float(np.radians(0.5 * (rgn + rgs)))
    rn = float(np.mean([imu["roll"][i] for i in IDX_N]))
    rs = float(np.mean([imu["roll"][i] for i in IDX_S]))

    return {
        "d": d, "runs": runs, "gate_start": gate_start,
        "gate_finish": gate_finish, "imu": imu, "lat": lat, "brake": brake,
        "vmax": vmax, "lat_p95": lat_p95, "lat_max": lat_max,
        "rg_slopes": rg_slopes, "rg_pts": rg_pts, "rg_samples": rg_samples,
        "rgn": rgn, "rgs": rgs, "grad_rad": grad_rad, "roll_n": rn,
        "roll_s": rs, "lat_p95_corr": lat_p95 / (1 + grad_rad),
        "lat_max_corr": lat_max / (1 + grad_rad),
    }


def print_summary(R):
    runs, imu = R["runs"], R["imu"]
    run_times = [f"{r['time']:.1f}s" for r in runs]
    print(f"runs: {run_times}; GPS virtual-gate calibration residual ~0.11 s")
    print("roll RMS deg/s:", [f"{x:.2f}" for x in imu["roll"]])
    print(f"clock offsets {imu['off_first']:.0f} -> {imu['off_last']:.0f} s; "
          f"xcorr {min(imu['xc']):.2f}-{max(imu['xc']):.2f}; "
          f"ay corr {min(imu['corr_ay']):+.2f}..{max(imu['corr_ay']):+.2f}; "
          f"norm N {imu['norm_n']:.2f} vs S+ {imu['norm_s']:.2f}")
    print(f"lat p95 {R['lat_p95']:.2f}, max {R['lat_max']:.2f}")
    print(f"roll gradient per run: {[f'{s:+.2f}' for s in R['rg_slopes']]}; "
          f"N {R['rgn']:+.2f} S+ {R['rgs']:+.2f}; exploratory "
          f"roll-corrected grip p95 "
          f"{R['lat_p95_corr']:.2f} max {R['lat_max_corr']:.2f}")


# -------------------------------------------------------- processed data
def _csv(path, header, rows, fmt=None):
    with open(path, "w") as fh:
        fh.write(",".join(header) + "\n")
        for row in rows:
            fh.write(",".join(fmt(v) if fmt else str(v) for v in row) + "\n")


def _num(v):
    if isinstance(v, (float, np.floating)):
        return f"{v:.6g}" if abs(v) >= 1e-3 or v == 0 else f"{v:.6e}"
    return str(v)


def enu_to_latlon(d, E, N):
    la0 = np.radians(d["lat"].mean())
    lo0 = np.radians(d["lon"].mean())
    return (np.degrees(la0 + N / R_E),
            np.degrees(lo0 + E / (R_E * np.cos(la0))))


def _rel(p):
    try:
        return p.relative_to(REPO)
    except ValueError:
        return p


def write_processed(R, out):
    out.mkdir(parents=True, exist_ok=True)
    d, runs, imu = R["d"], R["runs"], R["imu"]

    # runs.csv — one row per run, every per-run number the post uses
    rows = []
    for i, r in enumerate(runs):
        t_start_local = (d["t0"] + dt.timedelta(seconds=r["t_s"])).isoformat(
            timespec="milliseconds")
        rows.append([i + 1, MODES[i], t_start_local, r["t_s"], r["t_f"],
                     r["time"], R["vmax"][i] / MPH2MPS, R["lat"][i],
                     R["brake"][i], imu["roll"][i], imu["norm"][i],
                     R["rg_slopes"][i], imu["file"][i], imu["off"][i],
                     imu["xc"][i], imu["corr_ay"][i]])
    _csv(out / "runs.csv",
         ["run", "pasm_mode", "start_time_local", "t_start_s", "t_finish_s",
          "run_time_s", "vmax_mph", "peak_lat_g", "peak_brake_g",
          "roll_rate_rms_dps", "roll_rate_per_ay_rate_s",
          "roll_gradient_deg_per_g", "imu_file", "imu_clock_offset_s",
          "imu_envelope_xcorr", "imu_ay_vs_racebox_r"], rows, _num)

    # gates.csv — the calibrated virtual timing gates
    grows = []
    for name, (P, u), shift in [("start", R["gate_start"], START_SHIFT_M),
                                ("finish", R["gate_finish"], -FINISH_SHIFT_M)]:
        la, lo = enu_to_latlon(d, P[0], P[1])
        grows.append([name, f"{la:.7f}", f"{lo:.7f}", P[0], P[1], u[0], u[1],
                      shift, GATE_HALF_WIDTH_M])
    _csv(out / "gates.csv",
         ["gate", "lat_deg", "lon_deg", "east_m", "north_m",
          "course_dir_east", "course_dir_north", "calibration_shift_m",
          "half_width_m"], grows, _num)

    # imu_clock.csv — anchors + the per-file linear fit they produced
    fits = {f["imu_file"]: f for f in imu["fits"]}
    _csv(out / "imu_clock.csv",
         ["imu_file", "run", "t_mid_s", "offset_s", "envelope_xcorr",
          "fit_intercept_s", "fit_slope"],
         [[a["imu_file"], a["run"], a["t_mid_s"], a["offset_s"], a["xcorr"],
           fits[a["imu_file"]]["intercept_s"], fits[a["imu_file"]]["slope"]]
          for a in imu["anchors"]], _num)

    # per-run synchronized time series
    ay_kin = d["v"] * np.radians(d["yaw"]) / G0
    for i, r in enumerate(runs):
        lo, hi = r["t_s"] - EXPORT_PRE_S, r["t_f"] + EXPORT_POST_S
        m = (d["ts"] >= lo) & (d["ts"] <= hi)
        idx = np.flatnonzero(m)
        _csv(out / f"run{i+1}_racebox.csv",
             ["t_s", "time_local", "lat_deg", "lon_deg", "east_m", "north_m",
              "speed_mps", "a_long_g", "a_lat_g", "yaw_rate_dps",
              "a_lat_kin_g", "in_gates"],
             [[d["ts"][k],
               (d["t0"] + dt.timedelta(seconds=float(d["ts"][k]))).isoformat(
                   timespec="milliseconds"),
               f"{d['lat'][k]:.7f}", f"{d['lon'][k]:.7f}", d["E"][k],
               d["N"][k], d["v"][k], d["gx"][k], d["gy"][k], d["yaw"][k],
               ay_kin[k], int(r["t_s"] <= d["ts"][k] <= r["t_f"])]
              for k in idx], _num)
        t, acc, gyr = imu["windows"][i]
        _csv(out / f"run{i+1}_imu.csv",
             ["t_s", "ax_g", "ay_g", "az_g", "roll_rate_dps",
              "pitch_rate_dps", "yaw_rate_dps", "in_gates"],
             [[t[k], acc[k, 0], acc[k, 1], acc[k, 2], gyr[k, 0], gyr[k, 1],
               gyr[k, 2], int(r["t_s"] <= t[k] <= r["t_f"])]
              for k in range(len(t))], _num)

    # roll-gradient regression samples
    _csv(out / "roll_gradient_samples.csv",
         ["run", "pasm_mode", "t_s", "a_lat_kin_g", "roll_angle_deg"],
         R["rg_samples"], _num)

    # summary.json — every headline number, with definitions
    def mode_stats(vals):
        return {"normal_runs": [vals[i] for i in IDX_N],
                "sportplus_runs": [vals[i] for i in IDX_S],
                "normal_mean": float(np.mean([vals[i] for i in IDX_N])),
                "sportplus_mean": float(np.mean([vals[i] for i in IDX_S]))}
    summary = {
        "session": {
            "date": "2026-08-15", "venue": "Storm Stadium, Lake Elsinore, CA",
            "event": "SCCA Cal Club autocross (afternoon session)",
            "vehicle": "Porsche Macan S (95B), PASM adaptive dampers on steel springs, "
                       "Pirelli Scorpion Verde All Season",
            "racebox_t0_local": d["t0"].isoformat(timespec="milliseconds"),
            "pasm_by_run": MODES,
            "powertrain_mode": "Sport+ (constant)", "psm": "Sport",
            "enu_origin_lat_deg": float(d["lat"].mean()),
            "enu_origin_lon_deg": float(d["lon"].mean()),
        },
        "gates": {
            "start_shift_m": START_SHIFT_M, "finish_shift_m": -FINISH_SHIFT_M,
            "half_width_m": GATE_HALF_WIDTH_M,
            "calibration": "shifts fit to two owner-remembered official times "
                           "(run 5 ~52.0 s, run 6 ~51.1 s), rms 0.11 s",
        },
        "run_times_s": mode_stats([r["time"] for r in runs]),
        "grip_ceiling_g": {
            "definition": "|a_lat| from the roof RaceBox while cornering "
                          "(v > 8 m/s, |a_lat| > 0.3 g) inside the gates, all runs",
            "p95_raw": R["lat_p95"], "max_raw": R["lat_max"],
            "roll_leak_correction_deg_per_g": float(np.degrees(R["grad_rad"])),
            "p95_roll_corrected": R["lat_p95_corr"],
            "max_roll_corrected": R["lat_max_corr"],
            "registered_prediction_g": [0.75, 0.85],
        },
        "imu_clock": {
            "model": "wall_s = device_s + intercept + slope * t_mid_s, per SD file",
            "fits": imu["fits"], "offset_run1_s": imu["off_first"],
            "offset_run6_s": imu["off_last"],
            "envelope_xcorr_range": [min(imu["xc"]), max(imu["xc"])],
            "imu_ay_vs_racebox_r_range": [min(imu["corr_ay"]), max(imu["corr_ay"])],
        },
        "roll_rate_rms_dps": mode_stats(imu["roll"]),
        "roll_rate_per_ay_rate_s": mode_stats(imu["norm"]),
        "roll_gradient_deg_per_g": {
            **mode_stats(R["rg_slopes"]),
            "method": "roll = (a_lat_accel - v*yaw_rate/g) at quasi-steady samples, "
                      "RaceBox only; slope of a per-run linear fit vs v*yaw_rate/g",
            "quasi_steady_mask": QS_MASK_DEF,
            "n_samples": len(R["rg_samples"]),
        },
        "generator": "tools/day1_analysis.py",
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("processed ->", _rel(out))


def write_figures(R, out):
    out.mkdir(parents=True, exist_ok=True)
    use_palette("standalone")
    svgs = render_figures(R)
    for key, stem, num, title, note in FIGURE_SPECS:
        (out / f"{stem}.svg").write_text(
            f"<!-- FIG {num:02d} · {title} · {note} -->\n{svgs[key]}\n")
    print("figures ->", _rel(out))


# The post must link the public repository, and the link must be visible
# near the top (owner, 2026-08-17). The template carries it in the intro,
# before the first section; if a template rewrite drops it, write_post()
# puts it back (before the first section, and as the closing sentence) and
# says so on stderr — a link-less post is never written silently.
REPO_URL = "https://github.com/adamlin1009/vd-macan"
REPO_INTRO = (
    "Everything below is reproducible. The raw session files, the\n"
    "processed per-run tables, and the analysis code are public at\n"
    f"[github.com/adamlin1009/vd-macan]({REPO_URL});\n"
    "one script regenerates every number and figure in this post from the\n"
    "raw logs.\n")
REPO_CLOSING = (
    "The raw session folder, the processed tables, and the code that\n"
    "produced this post are already public in the\n"
    f"[vd-macan repository]({REPO_URL}). Controlled-input data would be\n"
    "a future study only after a suitable venue exists.")
# Closing sentences seen in past template versions that should carry the
# link; the first that matches is replaced, otherwise REPO_CLOSING is
# appended as its own paragraph.
STALE_CLOSINGS = [
    re.compile(r"The raw session\s+folder\s+and the MATLAB\s+pipeline\s+publish"
               r"\s+with the\s+field report\."),
    re.compile(r"The raw session\s+folder\s+and the analysis code are public"
               r"\s+in the meantime\."),
]


def ensure_repo_link(post):
    if REPO_URL in post:
        return post
    print("WARNING: post template lost the repo link — injecting it",
          file=sys.stderr)
    i = post.index("\n## ")
    post = post[:i].rstrip("\n") + "\n\n" + REPO_INTRO + post[i:]
    for pat in STALE_CLOSINGS:
        if pat.search(post):
            return pat.sub(REPO_CLOSING, post)
    return post.rstrip("\n") + "\n\n" + REPO_CLOSING + "\n"


def write_post(R, path):
    d, runs, imu = R["d"], R["runs"], R["imu"]
    use_palette("site")
    svgs = render_figures(R)
    figs = {key: figure(svgs[key], num, title, note)
            for key, _, num, title, note in FIGURE_SPECS}
    rows = "\n".join(
        f"| {i+1} | {MODES[i]} | {runs[i]['time']:.1f} | "
        f"{R['vmax'][i]/MPH2MPS:.1f} | {R['lat'][i]:.2f} |"
        for i in range(6))
    rg = R["rg_slopes"]
    post = POST_TEMPLATE
    for key, val in {
        "@@TABLE@@": rows,
        "@@P95@@": f"{R['lat_p95']:.2f}",
        "@@MAX@@": f"{R['lat_max']:.2f}",
        "@@RN@@": f"{R['roll_n']:.2f}",
        "@@RS@@": f"{R['roll_s']:.2f}",
        "@@RGAIN@@": f"{100*(R['roll_s']/R['roll_n']-1):.0f}",
        "@@NRM_N@@": f"{imu['norm_n']:.2f}",
        "@@NRM_S@@": f"{imu['norm_s']:.2f}",
        "@@OFF1@@": f"{imu['off_first']:.0f}",
        "@@OFF6@@": f"{imu['off_last']:.0f}",
        "@@XCLO@@": f"{min(imu['xc']):.2f}",
        "@@XCHI@@": f"{max(imu['xc']):.2f}",
        "@@AYHI@@": f"{max(imu['corr_ay']):.2f}",
        "@@RGN@@": f"{R['rgn']:.2f}",
        "@@RGS@@": f"{R['rgs']:.2f}",
        "@@RGNLO@@": f"{min(rg[i] for i in IDX_N):.2f}",
        "@@RGNHI@@": f"{max(rg[i] for i in IDX_N):.2f}",
        "@@RGSLO@@": f"{min(rg[i] for i in IDX_S):.2f}",
        "@@RGSHI@@": f"{max(rg[i] for i in IDX_S):.2f}",
        "@@P95C@@": f"{R['lat_p95_corr']:.2f}",
        "@@MAXC@@": f"{R['lat_max_corr']:.2f}",
        **{f"@@FIG_{k}@@": v for k, v in figs.items()},
    }.items():
        post = post.replace(key, val)
    assert "@@" not in post, "unfilled template token"
    post = ensure_repo_link(post)
    Path(path).write_text(post)
    print("wrote", path, f"({len(post)/1024:.0f} KB)")


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--processed", default=str(PROCESSED),
                    help="output dir for processed tables (default: %(default)s)")
    ap.add_argument("--figures", default=str(FIGURES),
                    help="output dir for standalone SVG figures (default: %(default)s)")
    ap.add_argument("--post", default=None,
                    help="also write the assembled log post to this path")
    ap.add_argument("--no-write", action="store_true",
                    help="compute and print only")
    args = ap.parse_args()

    R = analyze()
    print_summary(R)
    if args.no_write:
        return
    write_processed(R, Path(args.processed))
    write_figures(R, Path(args.figures))
    if args.post:
        write_post(R, args.post)


POST_TEMPLATE = r"""---
title: "Six runs, two damper maps"
date: "2026-08-16"
summary: "My Macan felt a lot more planted in Sport+. I got a higher RMS roll rate on every Sport+ run than on any of my runs in Normal."
---

Saturday night I found myself trying to recall whether or not I’d left one of my data loggers in the paddock. I was fairly certain I’d taped it to the center console of my Macan. On the other hand, going by the data I was looking at, it had sat perfectly still through all six of my autocross runs.

I’d spent about $300 on the two loggers to see if I could quantify the difference I felt between the suspension settings on my car.

The [raw files, processed data and analysis code are on GitHub](https://github.com/adamlin1009/vd-macan). One Python script goes through the afternoon session and generates the tables, figures and this writeup.

<figure class="log-figure">
  <iframe src="https://www.youtube-nocookie.com/embed/2FMRxf8Jg98" title="One autocross run at Storm Stadium, Lake Elsinore" width="760" height="428" loading="lazy" allow="accelerometer; encrypted-media; gyroscope; picture-in-picture; web-share" referrerpolicy="strict-origin-when-cross-origin" allowfullscreen></iframe>
  <figcaption><span>VIDEO 01</span><span>One run at Storm Stadium · Cal Club autocross</span><a href="https://youtu.be/2FMRxf8Jg98">Watch on YouTube ↗</a></figcaption>
</figure>

## What I did at Storm Stadium

On August 15, 2026 I took my Macan S to the SCCA Cal Club autocross at Storm Stadium in Lake Elsinore. For the six runs in the afternoon I alternated between PASM Normal and Sport+, starting in Normal. I left the powertrain in Sport+ and PSM in Sport. The only setting I changed between runs was the one for the dampers.

I set the tires to 37 psi in front and 40 in the rear cold with my dial gauge. The car read 36/39, conveniently 1 psi low at both ends. By the end of the session it read 40/42. I started with about 5/8 of a tank of gas and finished with about 1/2.

The RaceBox Mini S was on the roof where it had a good view of the sky. It recorded GPS and motion data at 25 Hz.

<figure class="log-figure">
  <img src="/log/2026-08-16/racebox-roof-800.jpg" srcset="/log/2026-08-16/racebox-roof-800.jpg 800w, /log/2026-08-16/racebox-roof-1600.jpg 1600w" sizes="(max-width: 620px) calc(100vw - 32px), (max-width: 808px) calc(100vw - 48px), 760px" width="1600" height="900" alt="RaceBox mounted on the Macan's roof between the roof rails" loading="lazy" decoding="async">
  <figcaption><span>PHOTO 01</span><span>RaceBox on the Macan's roof · GPS and motion data at 25 Hz</span></figcaption>
</figure>

The other logger, a WitMotion WT901SDCL-BT50 AHRS IMU, was indeed in the car, right next to the cupholders.

<figure class="log-figure">
  <img src="/log/2026-08-16/ahrs-imu-console-800.jpg" srcset="/log/2026-08-16/ahrs-imu-console-800.jpg 800w, /log/2026-08-16/ahrs-imu-console-1600.jpg 1600w" sizes="(max-width: 620px) calc(100vw - 32px), (max-width: 808px) calc(100vw - 48px), 760px" width="1600" height="900" alt="WIT Motion AHRS IMU mounted beside the Macan's center-console cupholders, with its axis markings visible" loading="lazy" decoding="async">
  <figcaption><span>PHOTO 02</span><span>AHRS IMU on the center console · 200 stored frames/s, about 104 distinct accelerometer samples/s</span></figcaption>
</figure>

## How I managed to miss six runs

Looking through the IMU files I could pick out six distinct periods of activity lasting about 56 seconds each. Even the time I spent waiting between runs looked about right. It was only when I went looking for any particular run using the times from the RaceBox that I couldn’t find it.

By my first run the IMU clock was already @@OFF1@@ seconds behind GPS. By my last it was @@OFF6@@ seconds behind. I’d been looking at the car sitting in the paddock after each run.

I could’ve lined up the first run by hand. By the last one I’d have been off by 51 seconds, which is pretty much the amount of time it took me to drive the course.

The one thing I knew both loggers had picked up was my driving. I cross-correlated their horizontal acceleration envelopes, essentially sliding the recordings past one another to see where the launches, turns and braking lined up best. This gave me an offset for each run.

$$t_\mathrm{GPS} = t_\mathrm{IMU} + \mathrm{OFF}(t), \qquad
\mathrm{OFF}(t) = a + b\,t.$$

I fit a separate line to each file since the starting error \(a\) changed when I cycled the power. The slope came out to \(b \approx 20\) ms per second. The clock was running about 2% slow.

The correlations ranged from @@XCLO@@ to @@XCHI@@ per run with residuals within about ±130 ms of the fitted lines. After alignment the correlation between the two lateral acceleration channels got as high as \(r = @@AYHI@@\). The longitudinal acceleration and yaw rate lined up as well.

## How many readings did I get?

There was a reason I’d bothered getting a second logger in the first place. I wanted to look at secondary ride, the higher frequency vibrations you feel driving over rough pavement, roughly 4 to 25 Hz. At 25 Hz the RaceBox can only resolve frequencies below 12.5 Hz, since the limit is

$$f_\mathrm{visible} = \tfrac{1}{2} f_\mathrm{sample}.$$

I’d set the IMU to record at 200 Hz. Going by its own clock I had a frame every 5 ms, very consistently. Then I started counting how often the numbers in those frames actually changed.

| What I counted | Per second |
| --- | ---: |
| Frames saved | 200 |
| Distinct accelerometer readings | About 104 |
| Distinct gyro readings | About 50 |

In other words, almost half the time I got the same acceleration I’d gotten 5 ms earlier. The accelerometer still updated often enough for the range I was interested in. I dropped the duplicate frames before doing any spectral analysis.

## Timing myself

I had GPS coordinates for the entire afternoon and no indication in the file of when I’d gone through the timing lights. Of my six official times I could remember two, for runs 5 and 6.

I took the location where I first reached 5 m/s after launching as a reference for the start. All six of those points fell within 0.7 m of one another, which I thought was pretty good. For the finish I started with a point about 5 m before I got on the brakes for the last time each run.

Fitting the gates to the two times I remembered moved the start 2 m down the course and the finish another 23 m earlier. Twenty-three meters seems like quite a bit until I consider that I’m still flat out when I go through the lights. At 22 m/s, if I wait all of a second to get on the brakes I’m already 22 m past them.

@@FIG_MAP@@

These are GPS virtual-gate estimates. The RMS residual against the two times I used to set the gates was about 0.11 s, so I’m only showing tenths. I don’t have an independent check of the timing accuracy.

| run | PASM | GPS virtual-gate estimate [s] | vmax [mph] | peak lat [g] |
|---|---|---|---|---|
@@TABLE@@

My quickest run was in Sport+. I also managed to go slower on run 4 in Sport+ than I did on either of the Normal runs immediately before and after it. I can take credit for that one. I made a driving mistake.

@@FIG_TIMES@@

The averages were about half a second apart. Run 6 in Sport+ was seven tenths quicker than run 5 in Normal. I certainly wouldn’t mind being able to pick up seven tenths by pressing a button.

I had three unmatched competition runs per mode. I took different lines and drove harder in Sport+, so neither the time gap nor the response differences can be attributed to PASM.

@@FIG_SPEED@@

## How far off I was about the tires

Before the event I’d figured a 2.2-ton-class SUV on touring all-seasons would manage somewhere around 0.75–0.85 g laterally. I’d also had the foresight to put that in writing.

I took all the samples between the gates where I was going over 8 m/s and exceeding 0.3 g laterally in either direction. Across the six runs the 95th percentile of the absolute lateral acceleration was **@@P95@@ g**. The peak was **@@MAX@@ g**.

@@FIG_GG@@

I wouldn’t go around telling people my Macan could pull that on a skidpad. For one thing, at an autocross I didn’t have to sustain it. Also, when the car leans over so does the accelerometer on the roof. Some of what I’m picking up along its lateral axis is gravity.

The raw roof-mounted values remain the primary grip result. I did try one roll-gradient correction as an exploratory sensitivity check. To do that I first needed some idea of how far the car was leaning over.

## What I meant by body roll

I’d intended to fill out a rating sheet after each run before looking at any of the data. I didn’t. I wrote down my impressions the following day, from memory and knowing which setting I’d used.

In Normal I felt a lot more body roll, pitch and yaw, although I thought the car still drove quite nicely. In Sport+ it felt a lot more planted and reactive. Going by this description I’d have expected to see higher numbers for the Normal runs in the plot below.

@@FIG_ROLL@@

My lowest RMS roll rate in Sport+ was 4.59 °/s. My highest in Normal was 4.55 °/s. I got @@RN@@ °/s on average in Normal and @@RS@@ °/s in Sport+, about @@RGAIN@@% higher.

I also wanted to account for how quickly I was changing direction. For each run I divided the RMS roll rate by the RMS rate of change of lateral acceleration. The averages of those ratios, \(\mathrm{RMS}(p)\,/\,\mathrm{RMS}(\dot a_y)\), were nearly identical, @@NRM_N@@ in Normal and @@NRM_S@@ in Sport+.

Had somebody asked me how much body roll my car had, I’d probably have described how far it leaned over. I’d gone and measured how fast it was leaning over.

Ignoring roll inertia for a moment, I can write the balance of moments as

$$K_\varphi\,\varphi + C_\varphi\,\dot\varphi = m\,h_s\,a_y$$

where the right-hand side is the moment trying to roll the car as I corner. The springs and anti-roll bars contribute roll stiffness \(K_\varphi\) and the dampers contribute roll damping \(C_\varphi\). The first term depends on the angle \(\varphi\) and the second on how quickly that angle is changing.

Say I drive around in a circle at a constant speed and give the car time to settle. At that point \(\dot\varphi = 0\), leaving me with

$$\varphi_\mathrm{ss} = \frac{m\,h_s}{K_\varphi}\,a_y$$

The one coefficient I can change from the driver’s seat has conveniently disappeared. With the same springs and anti-roll bars I’d expect the same final angle at a given lateral acceleration in this model. How the car gets there is another matter. In a slalom, by the time the car might have settled in one direction I’m already turning the other way.

I can see how a car that responds more quickly could feel more planted and still give me a higher roll rate. I also know I drove it harder in Sport+. I can’t separate the two with these runs.

## Getting an angle out of the RaceBox

The bit of gravity I was picking up earlier actually comes in quite handy here. If I can estimate lateral acceleration some other way, the discrepancy between the two measurements should give me an idea of how far the car has rolled.

For small roll angles the accelerometer reads approximately \(a_y + g\,\varphi\). In a steady turn I can also estimate the lateral acceleration by multiplying GPS speed by yaw rate.

$$a_\mathrm{meas} \approx a_y + g\sin\varphi \approx a_y + g\,\varphi,
\qquad a_\mathrm{kin} = v\,\dot\psi.$$

Subtracting the two gives me the part I’m interested in.

$$\varphi \approx \frac{a_\mathrm{meas} - a_\mathrm{kin}}{g}.$$

After all the trouble I went through to get the clocks to agree, every measurement I need for this calculation comes from the RaceBox.

I picked out the portions of each run that came closest to steady cornering and fit a line to roll angle versus lateral acceleration. The slope \(G = d\varphi/da_y\) gives me an estimate of the roll gradient in degrees per g.

@@FIG_RGRAD@@

In Normal I got **@@RGN@@ °/g**, ranging from @@RGNLO@@ to @@RGNHI@@ over the three runs. In Sport+ I got **@@RGS@@ °/g**, ranging from @@RGSLO@@ to @@RGSHI@@. This time every Normal run gave me a higher estimate than every Sport+ run.

I’ve just spent several paragraphs explaining why I wouldn’t expect the steady-state gradients to differ. Then again, “the closest I came to steady cornering at an autocross” is a rather generous definition of steady cornering. If the body is still rolling, \(\dot\varphi\) is still in the equation. Relaxing the criteria I used to pick out those sections brought the estimates closer together. Grouping the points by lateral acceleration also showed that the slope got steeper at higher g’s. Fitting one straight line to each run obscures some of that.

Damping could’ve contributed to the roughly 0.8 °/g difference. So could the way I drove. I’d want to try this at a constant radius with comparable inputs before attributing the difference to the damper setting.

As for my original grip estimate, a gradient of about 2.5 °/g gives me \(G_\mathrm{rad} \approx 0.044\) radians per g. Applying that estimate across all six runs,

$$a_\mathrm{roll\ adjusted} \approx
\frac{a_\mathrm{meas}}{1 + G_\mathrm{rad}}$$

brings the 95th percentile down from @@P95@@ to @@P95C@@ g and the peak from @@MAX@@ to @@MAXC@@ g, a correction of about 4%. The gradient itself is approximate. In any case I was still quite wrong about the tires.

## A few other things I tried

- **Roll transfer function.** Both the road and my steering excited the car in roll. Coherence between lateral acceleration and roll rate never reached 0.6 at any frequency. I couldn’t get a useful transfer function for either mode.
- **Pitch on launch and under braking.** I was too inconsistent with the pedals. Having the accelerometer all the way up on the roof also meant that as the car pitched, the sensor moved through a larger arc than it would’ve closer to the pitch axis.
- **Dive and squat gradients.** I’d spend about two seconds building up to hard braking and virtually no time holding it steady. I got correlations close to zero.
- **How quickly the car settled after a bump.** For once I would’ve appreciated a few more bumps in the pavement. I found three distinct vertical events in the entire session and couldn’t find one I’d gone over repeatedly.

## Future studies, only after a suitable venue exists

> **Archive note.** The current campaign was one autocross day. It is complete. I didn’t run the tire pressure experiment, the controlled ride tests, the step-steers or the constant-radius tests. None is scheduled.

I’d have needed a closed venue where I could repeat a steering input at a fixed speed, drive constant-radius turns or constant-steer spirals and make several passes over the same bump. Without the controlled ride measurements I never got to the quarter-car model or the semi-active damping strategies in the [original plan](/log/2026-08-05-macan-instrumentation-plan).

I could’ve filled out the rating sheets at Storm Stadium though. Looking at the plots now, I’d particularly like to know what I thought of the car immediately after run 4.
"""


if __name__ == "__main__":
    main()
