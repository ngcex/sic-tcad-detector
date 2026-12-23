"""Digitise the SiC points of Petringa 2025 (Physica Medica 140, 105675) Fig. 9, and check
the paper's own y scale on Figs. 7 and 8.

    uv run --with pillow python lab/geant4_yd/fig9/digitise.py "<path>/ Microdosimetry.pdf"

Writes data/validation/micro_fig9_yd_yf.csv. Works on the 300 dpi images embedded in the
PDF (pdfimages). Markers: a disc is fitted to the red pixels near a start point read by
eye. The insets have unlabelled ticks: the labels below were inferred, then checked on the
points that the main panel and the inset share.
"""

import csv
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from PIL import Image

OUT = Path(__file__).resolve().parents[3] / "data/validation/micro_fig9_yd_yf.csv"


def figures(pdf):
    """RGB arrays of Figs. 7, 8 and 9."""
    with tempfile.TemporaryDirectory() as d:
        for page in (7, 8, 9):
            cmd = ["pdfimages", "-j", "-f", str(page), "-l", str(page), pdf]
            subprocess.run([*cmd, f"{d}/{page}"], check=True)
        files = [next(Path(d).glob(f"{page}-*.jpg")) for page in (7, 8, 9)]
        return [np.array(Image.open(f).convert("RGB")).astype(float) for f in files]


def line(p0, v0, p1, v1):
    return lambda p: v0 + (v1 - v0) / (p1 - p0) * (p - p0)


# Fig. 9: (pixel -> depth, pixel -> y) from tick centres, and start points of the markers.
Y_MAIN = [line(top + 451.5, 0, top + 0.5, 30) for top in (34.5, 576.5, 1118.5)]
MAIN = {
    ("30", "y_D"): (line(70.5, 0, 611.5, 12), Y_MAIN[0]),
    ("30", "y_F"): (line(773, 0, 1314, 12), Y_MAIN[0]),
    ("70", "y_D"): (line(70.5, 0, 591, 40), Y_MAIN[1]),
    ("70", "y_F"): (line(773, 0, 1294, 40), Y_MAIN[1]),
    ("150", "y_D"): (line(70.5, 0, 587, 150), Y_MAIN[2]),
    ("150", "y_F"): (line(773, 0, 1290, 150), Y_MAIN[2]),
}
INSET = {
    ("30", "y_D"): (line(363, 10, 465.5, 12), line(275, 10, 182, 20)),
    ("30", "y_F"): (line(1066.5, 10, 1169, 12), line(247.5, 10, 313.5, 5)),
    ("70", "y_D"): (line(295, 35, 465.5, 40), line(763.5, 10, 862, 5)),
    ("70", "y_F"): (line(997.5, 35, 1169, 40), line(755.5, 10, 834.5, 5)),
    ("150", "y_D"): (line(312, 140, 414.5, 160), line(1288.5, 15, 1401, 5)),
    ("150", "y_F"): (line(1015, 140, 1117.5, 160), line(1266, 10, 1353.5, 5)),
}
START_MAIN = {
    ("30", "y_D"): [(342, 428), (486, 425), (518, 378), (534, 360), (550, 305), (566, 254)],
    ("30", "y_F"): [(1045, 431), (1189, 430), (1220, 391), (1237, 372), (1253, 332), (1269, 291)],
    ("70", "y_D"): [(532, 951), (555, 933), None, (564, 911), (569, 896), (578, 846)],
    ("70", "y_F"): [(1235, 972), (1258, 940), None, None, None, (1281, 883)],
    ("150", "y_D"): [(560, 1500), (576, 1499), None, (601, 1465), (609, 1431), (616, 1399)],
    ("150", "y_F"): [(1262, 1526), (1279, 1526), (1299, 1521), (1307, 1508), (1312, 1480), (1320, 1462)],
}  # fmt: skip
START_INSET = {
    ("30", "y_D"): [None, (323, 330), (360, 301), (378, 289), (396, 255), (414, 224)],
    ("30", "y_F"): [None, (1026, 330), (1062, 294), (1081, 279), (1099, 244), (1117, 209)],
    ("70", "y_D"): [(311, 858), (371, 835), None, (396, 807), (408, 786), None],
    ("70", "y_F"): [(1014, 854), (1074, 820), (1086, 814), (1099, 806), (1111, 794), (1135, 760)],
    ("150", "y_D"): [None, (346, 1403), (376, 1396), (383, 1377), (395, 1353), (407, 1329)],
    ("150", "y_F"): [(1025, 1375), (1048, 1372), (1078, 1365), (1085, 1349), (1098, 1326), (1109, 1299)],
}  # fmt: skip
# Discs mostly hidden by a reference-detector triangle, read by eye on an 8x enlargement:
# (70, y_D) from the upper arc and cap; (150, y_D) from the arc, level with its neighbour.
BY_EYE = {("70", "y_D", 2): (37.6, 6.95), ("150", "y_D", 0): (142.1, 4.8)}
# Read-off errors: (depth mm, y keV/um), from main panel against inset (< 1 px in either).
ERR = {"30": (0.05, 0.1), "70": (0.1, 0.1), "150": (0.3, 0.15)}


def disc(red, start, radius):
    """Centre of the red disc nearest to ``start`` (px)."""
    yy, xx = np.mgrid[-14:15, -14:15]
    x0, y0 = start
    patch = red[y0 - 14 : y0 + 15, x0 - 14 : x0 + 15]

    def score(dx, dy):
        r = np.hypot(xx - dx, yy - dy)
        inside = np.clip(radius + 0.5 - r, 0, 1)
        ring = np.clip(np.clip(radius + 2.5 - r, 0, 1) - inside, 0, 1)
        ring *= np.abs(xx - dx) > 2.5  # the error bar is red too
        return (inside * patch).sum() / inside.sum() - (
            ring * patch
        ).sum() / ring.sum() / 2

    grid = np.arange(-4, 4.01, 0.2)
    s = np.array([[score(dx, dy) for dx in grid] for dy in grid])
    j, i = np.where(s > s.max() - 0.01)
    return x0 + grid[i].mean(), y0 + grid[j].mean()


def markers(im):
    red = ((im[..., 0] > 140) & (im[..., 1] < 95) & (im[..., 2] < 95)).astype(float)
    table = {}
    for key in MAIN:
        rows = []
        for n in range(6):
            got = []
            for start, (fx, fy), radius in (
                (START_MAIN[key][n], MAIN[key], 6.0),
                (START_INSET[key][n], INSET[key], 3.7),
            ):
                if start is None:
                    got.append((np.nan, np.nan))
                else:
                    x, y = disc(red, start, radius)
                    got.append((fx(x), fy(y)))
            rows.append((*got, BY_EYE.get((*key, n))))
        table[key] = rows
    return table


def crosses(im7):
    """Depths of the SiC crosses of Fig. 7 (px read by eye, +-1 px; top axes)."""
    axes = {"30": line(80.5, 0, 574.5, 14), "70": line(80.5, 0, 609.5, 50)}
    axes["150"] = line(80.5, 0, 609.5, 200)
    px = {
        "30": (293, 405.5, 431.5, 443.5, 456.5, 468.5),
        "70": (463, 482, 486, 489, 493, 501),
        "150": (456.5, 469, 484, 487.5, 494, 499.5),
    }
    for (e, xs), (y0, y1) in zip(px.items(), ((95, 450), (650, 850), (1190, 1420))):
        pure = (im7[..., 0] > 225) & (im7[..., 1] < 60) & (im7[..., 2] < 60)
        for x in xs:  # every cross must be where the eye put it
            assert pure[y0:y1, int(x) - 2 : int(x) + 3].any()
        print(f"Fig. 7 crosses, {e} MeV: " + " ".join(f"{axes[e](x):.2f}" for x in xs))


def ranges(im7):
    """Distal 80, 50, 10 % depths of the depth-dose curve (the paper's Geant4) of Fig. 7,
    +-1 px (0.03, 0.09, 0.38 mm). Added after the runs. The row of the maximum is read by
    eye (markers cover it); reference-detector panels, where fewer lines cross."""
    panels = {  # x of depth 0 and of the last tick, its depth, rows of maximum and zero
        "30": (740.5, 1234.5, 14, 141, 466),
        "70": (740.5, 1269.5, 50, 701, 1008.5),
        "150": (740.5, 1269.5, 200, 1236, 1551.5),
    }
    dark = (im7.sum(2) < 420) & (np.ptp(im7, axis=2) < 60)
    for energy, (x0, x1, last, top, zero) in panels.items():
        depth = line(x0, 0, x1, last)
        found = []
        for level in (0.8, 0.5, 0.1):
            row = round(zero - level * (zero - top))
            xs = np.where(dark[row, : int(x1) - 50])[0]
            run = xs[xs > xs[-1] - 6]  # the last dark run: the falling edge
            found.append(f"{depth(run.mean()):.2f}")
        print(f"Fig. 7 dose curve, {energy} MeV: distal 80, 50, 10 % at", *found, "mm")


def spectra(im8):
    """Moments and proton edge of the SiC spectra of Fig. 8 (dark blue lines)."""
    r, g, b = (im8[..., i] for i in range(3))
    navy = (b - r > 50) & (r < 70) & (g < 90) & (b < 170) & (b > 70)
    panels = {  # x of y = 1 and 100, rows, rows of 1.0 and 0, columns free of the legend
        "30 distal": (72.5, 598.5, 30, 452, 70.5, 450.5, 400),
        "70 proximal": (756.5, 1282.5, 30, 452, 59, 431.5, 400),
        "150 distal": (72.5, 598.5, 575, 996, 614.5, 994, 330),
        "150 proximal": (756.5, 1282.5, 575, 996, 614.5, 994, 330),
    }
    for name, (x0, x1, top, bottom, one, zero, legend) in panels.items():
        xs = np.arange(int(x0) + 2, int(x1) - 1)
        found, value = [], []
        for x in xs:
            rows = np.where(navy[top:bottom, x])[0] + top
            if x > x0 + legend:
                rows = rows[rows > top + 90]
            if rows.size:
                found.append(x)
                value.append((zero - rows.mean()) / (zero - one))
        yd = np.interp(xs, found, value)
        yd[yd < 0.006] = 0  # line on the axis
        y = 100 ** ((xs - x0) / (x1 - x0))
        y_f, y_d = yd.sum() / (yd / y).sum(), (yd * y).sum() / yd.sum()
        start = y[np.argmax(yd > 0.05)]
        plateau = yd[(y > 24) & (y < 30)].mean()
        edge = y[(y > 28) & (yd < plateau / 2)][0]
        print(
            f"Fig. 8 {name}: y_F {y_f:.2f}, y_D {y_d:.2f}, reaches 5 % at y = {start:.2f}, "
            f"half-height edge {edge:.1f} keV/um"
        )


def main():
    im7, im8, im9 = figures(sys.argv[1])
    crosses(im7)
    ranges(im7)
    spectra(im8)
    rows = []
    for (energy, quantity), points in markers(im9).items():
        for n, (big, small, eye) in enumerate(points):
            print(
                f"{energy:>3} {quantity} main ({big[0]:6.2f}, {big[1]:5.2f}) "
                f"inset ({small[0]:6.2f}, {small[1]:5.2f}) {'by eye' if eye else ''}"
            )
            # The inset has the finer scale, but for (150, y_F) it is not the same data.
            odd = (energy, quantity) == ("150", "y_F")
            best = eye or (small if np.isfinite(small[0]) and not odd else big)
            alt = small[1] if odd else np.nan
            depth = small[0] if odd else best[0]
            dz, dy = ERR[energy]
            rows.append(
                [energy, quantity, n + 1, f"{depth:.2f}", dz, f"{best[1]:.2f}", dy]
                + [f"{0.1 * best[1]:.2f}", "" if np.isnan(alt) else f"{alt:.2f}"]
            )
    with OUT.open("w", newline="") as f:
        f.write(HEADER)
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            "nominal_MeV,quantity,point,depth_mm,depth_err_mm,y_keV_um,y_read_err,"
            "y_paper_bar,y_inset".split(",")
        )
        w.writerows(rows)


HEADER = """\
# Petringa et al. 2025, Physica Medica 140, 105675 ("Microdosimetry" paper), Fig. 9: y_D and
# y_F of the SiC microdosimeter (red circles, MEASURED) against depth in water. Digitised in
# this repository from the embedded raster (lab/geant4_yd/fig9/digitise.py; notes in
# lab/geant4_yd/notes/FIG9_PROTOCOL.md). READ-OFF ESTIMATES: depth_err_mm and y_read_err are
# the read-off errors, y_paper_bar the error bar printed in the figure (10 % of the value at
# every readable point). y is lineal energy in water, from the paper's mean chord.
# y_inset: for y_F at 150 MeV the inset shows values about 1 keV/um above the main panel.
"""


if __name__ == "__main__":
    main()
