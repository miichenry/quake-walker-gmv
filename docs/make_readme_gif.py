"""Animated explainer of the Quake Walker GMV method for the README.

Walks through the processing chain of ``gmv.py`` on a synthetic teleseism
recorded by a small dense array: earthquake and ray path, raw recording,
instrument-response removal, band-pass filtering, normalization, mapping
amplitude to colour, and finally the moving ground-motion map.

Frames are rendered with matplotlib and assembled with ffmpeg (palettegen
keeps the GIF small).

    python docs/make_readme_gif.py   # writes docs/gmv_explainer.gif
"""

import json
import os
import shutil
import subprocess
import tempfile

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle, FancyBboxPatch  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
COASTLINES = os.path.join(HERE, "..", "data", "ne_110m_countries.geojson")
FPS = 12
W, H = 9.6, 5.4

# ---------------------------------------------------------------------------
# Synthetic event and array
# ---------------------------------------------------------------------------
EQ_LON, EQ_LAT = 106.87, -5.03  # M6.5, 372 km deep
ARR_LON, ARR_LAT = 19.85, 49.35  # dense array
T_P = 747.0  # TauP P arrival at ~95 deg (s after origin)
T_S = 768.0  # later, larger arrival (illustrative)
DT = 0.05
t = np.arange(725.0, 800.0, DT)
rng = np.random.default_rng(7)

# 7 x 5 grid of stations, ~1.3 km spacing; waves come from the east
NX, NY = 7, 5
gx, gy = np.meshgrid(np.arange(NX), np.arange(NY))
sta_x = (gx.ravel() - (NX - 1) / 2) * 1.3 + rng.normal(0, 0.15, NX * NY)
sta_y = (gy.ravel() - (NY - 1) / 2) * 1.3 + rng.normal(0, 0.15, NX * NY)
V_P, V_S = 14.0, 3.2  # apparent speeds across the array (km/s)
F_P, F_S = 1.4, 0.8  # dominant frequencies (Hz)


def wavelet(tt, t0, f0, width):
    """Gaussian-windowed sine burst centred on ``t0``."""
    return np.exp(-(((tt - t0) / width) ** 2)) * np.sin(
        2 * np.pi * f0 * (tt - t0)
    )


def ground_velocity(x_km):
    """True ground velocity at a station ``x_km`` east of the centre."""
    delay_p = -x_km / V_P
    delay_s = -x_km / V_S
    return 0.35 * wavelet(t, T_P + delay_p, F_P, 1.2) + wavelet(
        t, T_S + delay_s, F_S, 4.0
    )


def bandpass(x, fmin=0.5, fmax=2.0):
    """Zero-phase band-pass via a smooth spectral taper."""
    f = np.fft.rfftfreq(x.size, DT)
    taper = 1 / (1 + (fmin / np.maximum(f, 1e-6)) ** 8)
    taper /= 1 + (f / fmax) ** 8
    return np.fft.irfft(np.fft.rfft(x) * taper, n=x.size)


truth = np.array([ground_velocity(x) for x in sta_x])
# Long-period drift + microseism noise, then a geophone-like distortion
drift = np.array(
    [0.8 * np.sin(2 * np.pi * (t / 37.0 + rng.random())) for _ in sta_x]
)
noise = 0.06 * rng.standard_normal(truth.shape)
velocity = truth + 0.25 * drift + noise  # after response removal
filtered = np.array([bandpass(v) for v in velocity])
normalized = filtered / np.abs(filtered).max(axis=1, keepdims=True)
REF = int(np.argmin(sta_x**2 + sta_y**2))  # station closest to centre

# Raw counts: the sensor emphasises high frequencies and adds a gain
raw_counts = 4.1e4 * np.gradient(velocity[REF], DT) + 9e3

# ---------------------------------------------------------------------------
# Style
# ---------------------------------------------------------------------------
C = dict(
    BG="#ffffff",
    FG="#1f2328",
    SUB="#59636e",
    EDGE="#c8d1da",
    RAW="#afb8c1",
    ACC="#bc4c00",
    LAND="#dde3ea",
    SEA="#f3f6f9",
    PATH="#bc4c00",
)
CMAP = plt.get_cmap("bwr")


def set_style():
    """Apply the colour scheme to every following figure."""
    plt.rcParams.update(
        {
            "figure.facecolor": C["BG"],
            "axes.facecolor": C["BG"],
            "savefig.facecolor": C["BG"],
            "text.color": C["FG"],
            "axes.labelcolor": C["FG"],
            "xtick.color": C["SUB"],
            "ytick.color": C["SUB"],
            "axes.edgecolor": C["EDGE"],
            "font.size": 11,
            "font.family": "DejaVu Sans",
        }
    )


def new_fig(step, title, caption):
    """Figure with a step badge, a title and a two-line caption."""
    fig = plt.figure(figsize=(W, H), dpi=100)
    x0 = 0.04
    if step:
        fig.text(x0, 0.925, f"STEP {step}", color=C["ACC"], weight="bold")
        x0 += 0.085
    fig.text(x0, 0.92, title, fontsize=16, weight="bold")
    fig.text(0.04, 0.04, caption, fontsize=11.5, va="bottom")
    return fig


def trace_axes(fig, rect, ylabel=""):
    """Time-series axes sharing the event time base."""
    ax = fig.add_axes(rect)
    ax.set_xlim(t[0], t[-1])
    ax.set_yticks([])
    ax.set_ylabel(ylabel)
    ax.set_xlabel("Time after origin (s)")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    return ax


def mark_phases(ax, y):
    """Label the two arrivals on a trace axis."""
    for t0, name in ((T_P, "P"), (T_S, "later waves")):
        ax.axvline(t0, color=C["EDGE"], lw=1, ls=":")
        ax.text(t0 + 0.5, y, name, fontsize=9, color=C["SUB"])


# ---------------------------------------------------------------------------
# Globe (orthographic projection, no cartopy needed)
# ---------------------------------------------------------------------------
LON0, LAT0 = 60.0, 25.0


def ortho(lon, lat):
    """Project lon/lat (deg) onto the unit disc; return x, y, visible."""
    lon, lat = np.radians(lon), np.radians(lat)
    lon0, lat0 = np.radians(LON0), np.radians(LAT0)
    cos_c = np.sin(lat0) * np.sin(lat) + np.cos(lat0) * np.cos(lat) * np.cos(
        lon - lon0
    )
    x = np.cos(lat) * np.sin(lon - lon0)
    y = np.cos(lat0) * np.sin(lat) - np.sin(lat0) * np.cos(lat) * np.cos(
        lon - lon0
    )
    return x, y, cos_c > 0


def load_polygons():
    """Country outlines from the bundled Natural Earth GeoJSON."""
    with open(COASTLINES) as f:
        features = json.load(f)["features"]
    rings = []
    for feat in features:
        geom = feat["geometry"]
        polys = (
            [geom["coordinates"]]
            if geom["type"] == "Polygon"
            else geom["coordinates"]
        )
        rings.extend(np.array(poly[0]) for poly in polys)
    return rings


def great_circle(n=200):
    """Points along the great circle from epicentre to array."""
    p1 = np.radians([EQ_LAT, EQ_LON])
    p2 = np.radians([ARR_LAT, ARR_LON])
    v1 = np.array(
        [
            np.cos(p1[0]) * np.cos(p1[1]),
            np.cos(p1[0]) * np.sin(p1[1]),
            np.sin(p1[0]),
        ]
    )
    v2 = np.array(
        [
            np.cos(p2[0]) * np.cos(p2[1]),
            np.cos(p2[0]) * np.sin(p2[1]),
            np.sin(p2[0]),
        ]
    )
    d = np.arccos(np.clip(v1 @ v2, -1, 1))
    f = np.linspace(0, 1, n)[:, None]
    v = (np.sin((1 - f) * d) * v1 + np.sin(f * d) * v2) / np.sin(d)
    lat = np.degrees(np.arcsin(v[:, 2]))
    lon = np.degrees(np.arctan2(v[:, 1], v[:, 0]))
    return lon, lat, np.degrees(d)


def draw_globe(ax, rings, progress):
    """Globe with countries and the ray path drawn up to ``progress``."""
    ax.add_patch(Circle((0, 0), 1, fc=C["SEA"], ec=C["EDGE"], lw=1.2))
    for ring in rings:
        x, y, vis = ortho(ring[:, 0], ring[:, 1])
        if vis.mean() > 0.5:
            ax.fill(
                np.where(vis, x, np.nan),
                np.where(vis, y, np.nan),
                fc=C["LAND"],
                ec=C["EDGE"],
                lw=0.3,
            )
    lon, lat, _ = great_circle()
    k = max(2, int(progress * lon.size))
    x, y, _ = ortho(lon[:k], lat[:k])
    ax.plot(x, y, color=C["PATH"], lw=2.2)
    ex, ey, _ = ortho(EQ_LON, EQ_LAT)
    ax.plot(ex, ey, "*", ms=18, color="#ffcc4d", mec="black", mew=0.8)
    for r in (0.06, 0.12, 0.18):
        ring = r * (1 + 2 * progress)
        ax.add_patch(
            Circle(
                (ex, ey),
                ring,
                fill=False,
                ec=C["PATH"],
                lw=1,
                alpha=max(0, 0.7 - progress),
            )
        )
    sx, sy, _ = ortho(ARR_LON, ARR_LAT)
    ax.plot(sx, sy, "v", ms=12, color="#2ea043", mec="black", mew=0.8)
    ax.set_xlim(-1.05, 1.05)
    ax.set_ylim(-1.05, 1.05)
    ax.set_aspect("equal")
    ax.axis("off")


# ---------------------------------------------------------------------------
# Frame bookkeeping and encoding
# ---------------------------------------------------------------------------
_state = {"dir": None, "n": 0}


def push(fig, n=1):
    """Save ``fig`` as ``n`` consecutive frames."""
    cur = os.path.join(_state["dir"], "cur.png")
    fig.savefig(cur)
    for _ in range(n):
        dst = os.path.join(_state["dir"], f"f{_state['n']:05d}.png")
        shutil.copy(cur, dst)
        _state["n"] += 1
    plt.close(fig)


def encode(out):
    """Assemble the frames into a looping GIF with an optimised palette."""
    pal = os.path.join(_state["dir"], "pal.png")
    src = [
        "-framerate",
        str(FPS),
        "-i",
        os.path.join(_state["dir"], "f%05d.png"),
    ]
    base = ["ffmpeg", "-y", "-loglevel", "error", *src]
    subprocess.run(
        [*base, "-vf", "palettegen=max_colors=128", pal], check=True
    )
    subprocess.run(
        [
            *base,
            "-i",
            pal,
            "-lavfi",
            "paletteuse=dither=bayer:bayer_scale=4",
            "-loop",
            "0",
            out,
        ],
        check=True,
    )


# ---------------------------------------------------------------------------
# Scenes
# ---------------------------------------------------------------------------
def scene_event(rings):
    """Step 1: a distant earthquake and the path to the array."""
    _, _, dist = great_circle()
    cap = (
        f"A magnitude 6.5 earthquake {dist:.0f}° away. TauP (iasp91) "
        f"predicts the first P wave after {T_P:.0f} s;\n"
        "the time window runs from just before P until the surface "
        "waves have passed."
    )
    n = 36
    for i in range(n + 1):
        fig = new_fig("1", "An earthquake, far away", cap)
        draw_globe(fig.add_axes((0.08, 0.2, 0.42, 0.66)), rings, i / n)
        ax = fig.add_axes((0.56, 0.42, 0.38, 0.3))
        ax.axis("off")
        lines = [
            ("Epicentre", f"{EQ_LAT:.1f}°, {EQ_LON:.1f}°"),
            ("Depth", "372 km"),
            ("Distance", f"{dist:.0f}°"),
            ("P arrival", f"OT + {T_P:.0f} s"),
        ]
        for k, (key, val) in enumerate(lines):
            ax.text(0, 1 - 0.3 * k, key, color=C["SUB"], fontsize=12)
            ax.text(0.45, 1 - 0.3 * k, val, fontsize=12, weight="bold")
        push(fig, 1 if i < n else 30)


def scene_response():
    """Step 2: raw counts to ground velocity."""
    cap = (
        "Each geophone stores digital counts. Its instrument response "
        "(poles and zeros)\nis removed to recover true ground velocity, "
        "and the data are decimated (250 → 5 Hz)."
    )
    vel_scale = 1 / np.abs(velocity[REF]).max()
    n = 30
    for i in range(n + 1):
        fig = new_fig("2", "Remove the instrument response", cap)
        k = max(2, int(t.size * min(1, 2 * i / n)))
        ax1 = trace_axes(fig, (0.07, 0.56, 0.88, 0.26), "counts")
        ax1.plot(t[:k], raw_counts[:k], color=C["RAW"], lw=0.7)
        ax1.set_xlabel("")
        ax1.set_xticklabels([])
        ax1.set_ylim(raw_counts.min() * 1.1, raw_counts.max() * 1.1)
        ax2 = trace_axes(fig, (0.07, 0.22, 0.88, 0.26), "velocity")
        ax2.set_ylim(-1.2, 1.2)
        if i > n // 2:
            m = int(t.size * (i - n // 2) / (n - n // 2))
            ax2.plot(
                t[: max(2, m)],
                velocity[REF][: max(2, m)] * vel_scale,
                color=C["FG"],
                lw=0.8,
            )
        push(fig, 1 if i < n else 24)


def scene_filter():
    """Step 3: band-pass filter and normalize."""
    cap = (
        "A 0.5–2 Hz band-pass removes slow drift and noise. Each trace "
        "is then divided by\nits own maximum, so every station is "
        "plotted on the same −1 … +1 scale."
    )
    v = velocity[REF] / np.abs(velocity[REF]).max()
    n = 24
    for i in range(n + 1):
        fig = new_fig("3", "Filter and normalize", cap)
        ax = trace_axes(fig, (0.07, 0.22, 0.88, 0.6), "normalized")
        ax.set_ylim(-1.25, 1.35)
        ax.plot(t, v, color=C["RAW"], lw=0.8, label="velocity")
        a = i / n
        ax.plot(
            t,
            normalized[REF],
            color=C["FG"],
            lw=1.1,
            alpha=a,
            label="0.5–2 Hz, normalized",
        )
        mark_phases(ax, 1.2)
        ax.legend(loc="lower left", frameon=False, fontsize=9)
        push(fig, 1 if i < n else 24)


def scene_colour():
    """Step 4: amplitude becomes colour."""
    cap = (
        "At every animation frame, each station's normalized amplitude "
        "picks a colour:\nred = ground moving up, blue = moving down, "
        "white = at rest."
    )
    i0 = np.searchsorted(t, T_P - 4)
    i1 = np.searchsorted(t, T_S + 8)
    idx = np.linspace(i0, i1, 72).astype(int)
    for k, j in enumerate(idx):
        fig = new_fig("4", "Turn amplitude into colour", cap)
        ax = trace_axes(fig, (0.07, 0.22, 0.6, 0.6), "normalized")
        ax.set_ylim(-1.25, 1.25)
        ax.plot(t, normalized[REF], color=C["RAW"], lw=0.8)
        ax.plot(t[: j + 1], normalized[REF][: j + 1], color=C["FG"], lw=1)
        ax.axvline(t[j], color="red", lw=1.5)
        val = normalized[REF][j]
        ax.plot(t[j], val, "o", ms=9, color=CMAP((val + 1) / 2), mec="k")
        dot = fig.add_axes((0.72, 0.32, 0.18, 0.4))
        dot.add_patch(
            Circle((0, 0), 1, fc=CMAP((val + 1) / 2), ec=C["FG"], lw=1.5)
        )
        dot.set_xlim(-1.2, 1.2)
        dot.set_ylim(-1.2, 1.2)
        dot.set_aspect("equal")
        dot.axis("off")
        dot.text(0, -1.5, f"{val:+.2f}", ha="center", fontsize=14)
        cb = fig.add_axes((0.93, 0.3, 0.015, 0.45))
        cb.imshow(
            np.linspace(1, -1, 100)[:, None],
            cmap=CMAP,
            aspect="auto",
            extent=(0, 1, -1, 1),
        )
        cb.set_xticks([])
        cb.yaxis.tick_right()
        push(fig, 1 if k < idx.size - 1 else 18)


def scene_array():
    """Step 5: all stations together -> the ground-motion map."""
    cap = (
        "Doing this for every station at once shows the wavefield "
        "walking across the array.\nThe reference trace below "
        "tracks the current time (red line)."
    )
    i0 = np.searchsorted(t, T_P - 3)
    i1 = np.searchsorted(t, T_S + 14)
    idx = np.linspace(i0, i1, 120).astype(int)
    for k, j in enumerate(idx):
        fig = new_fig("5", "Every station becomes a moving dot", cap)
        ax = fig.add_axes((0.3, 0.42, 0.4, 0.44))
        ax.scatter(
            sta_x,
            sta_y,
            s=120,
            c=normalized[:, j],
            cmap=CMAP,
            vmin=-1,
            vmax=1,
            edgecolors=C["FG"],
            linewidths=0.5,
        )
        ax.set_xlim(sta_x.min() - 1, sta_x.max() + 1)
        ax.set_ylim(sta_y.min() - 0.8, sta_y.max() + 1.6)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.annotate(
            "",
            xy=(sta_x.max() - 0.6, sta_y.max() + 0.5),
            xytext=(sta_x.max() + 0.9, sta_y.max() + 0.5),
            arrowprops=dict(arrowstyle="->", color=C["SUB"]),
        )
        ax.text(
            sta_x.max() + 0.9,
            sta_y.max() + 0.6,
            "from the\nepicentre",
            fontsize=8,
            color=C["SUB"],
            ha="right",
            va="bottom",
        )
        tr = trace_axes(fig, (0.07, 0.2, 0.88, 0.17))
        tr.set_xlabel("")
        tr.set_ylim(-1.2, 1.2)
        tr.plot(t, normalized[REF], color=C["FG"], lw=0.8)
        tr.axvline(t[j], color="red", lw=1.5)
        tr.text(
            t[j] + 0.5,
            0.95,
            f"OT + {t[j]:.0f} s",
            color="red",
            fontsize=9,
        )
        push(fig, 1 if k < idx.size - 1 else 24)


def scene_summary():
    """Closing card: the whole pipeline in one line."""
    steps = [
        "miniSEED",
        "remove\nresponse",
        "decimate",
        "band-pass",
        "normalize",
        "colour by\namplitude",
        "animate",
    ]
    fig = new_fig(
        None,
        "Quake Walker GMV",
        "Everything is driven by one YAML file:\n"
        "    python gmv.py config/example_config.yaml",
    )
    ax = fig.add_axes((0.03, 0.35, 0.94, 0.35))
    ax.set_xlim(0, len(steps))
    ax.set_ylim(0, 1)
    ax.axis("off")
    for k, name in enumerate(steps):
        ax.add_patch(
            FancyBboxPatch(
                (k + 0.08, 0.25),
                0.84,
                0.5,
                boxstyle="round,pad=0.02",
                fc=C["LAND"],
                ec=C["ACC"],
                lw=1.2,
            )
        )
        ax.text(k + 0.5, 0.5, name, ha="center", va="center", fontsize=10)
        if k < len(steps) - 1:
            ax.annotate(
                "",
                xy=(k + 1.08, 0.5),
                xytext=(k + 0.92, 0.5),
                arrowprops=dict(arrowstyle="->", color=C["ACC"]),
            )
    push(fig, 48)


def build():
    """Render every scene and write the GIF."""
    set_style()
    rings = load_polygons()
    scene_event(rings)
    scene_response()
    scene_filter()
    scene_colour()
    scene_array()
    scene_summary()
    out = os.path.join(HERE, "gmv_explainer.gif")
    encode(out)
    size_mb = os.path.getsize(out) / 1e6
    print(f"{_state['n']} frames -> {out} ({size_mb:.1f} MB)")


if __name__ == "__main__":
    _state["dir"] = tempfile.mkdtemp()
    try:
        build()
    finally:
        shutil.rmtree(_state["dir"])
