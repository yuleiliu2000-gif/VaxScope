from pathlib import Path
import re, math, subprocess, tempfile, csv
from xml.sax.saxutils import escape
import os

os.chdir(Path(__file__).resolve().parent)
ink = "#18232c"
dark = "#425565"
rule = "#b6c4ce"
lite = "#e5eaee"
blue = "#32699c"
teal = "#007f79"
mint = "#d6efeb"
amber = "#b25922"
peach = "#fbe8d6"
violet = "#7967a8"
rose = "#b95761"


def start(h, name):
    global a, H
    H = h
    a = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="183mm" height="{183*h/1038:.4f}mm" viewBox="0 0 1038 {h}"><title>{name}</title><rect width="1038" height="{h}" fill="white"/>'
    ]


def rect(x, y, w, h, c, s="none", r=0, t=1):
    a.append(
        f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{c}" stroke="{s}" stroke-width="{t}"/>'
    )


def path(d, c=dark, w=1.4, f="none", dash=""):
    a.append(
        f'<path d="{d}" stroke="{c}" stroke-width="{w}" stroke-linecap="round" stroke-linejoin="round" fill="{f}" stroke-dasharray="{dash or "none"}"/>'
    )


def line(x, y, u, v, c=rule, w=1, dash=""):
    path(f"M{x} {y}L{u} {v}", c, w, "none", dash)


def arr(x, y, u, v, c=dark, w=1.45):
    ang = math.atan2(v - y, u - x)
    co = math.cos(ang)
    si = math.sin(ang)
    line(x, y, u - 5 * co, v - 5 * si, c, w)
    path(f"M{u} {v}l{-8*co+3.7*si} {-8*si-3.7*co}l{-7.4*si} {7.4*co}Z", "none", 0, c)


def circ(x, y, r, f, s="none", t=1):
    a.append(
        f'<circle cx="{x}" cy="{y}" r="{r}" fill="{f}" stroke="{s}" stroke-width="{t}"/>'
    )


def txt(x, y, s, n=12.5, b=0, align="start", c=ink):
    a.append(
        f'<text x="{x}" y="{y}" font-family="Arial, Helvetica, sans-serif" font-size="{n}" font-weight="{700 if b else 400}" fill="{c}" text-anchor="{align}">{escape(str(s))}</text>'
    )


def mid(x, y, s, n=12.5, b=0, c=ink):
    txt(x, y, s, n, b, "middle", c)


def title(x, y, l, s):
    txt(x, y, l, 18, 1)
    txt(x + 23, y, s, 14, 1)


def group(x, y, ang=0):
    a.append(f'<g transform="translate({x} {y}) rotate({ang})">')


def end():
    a.append("</g>")


def save(n):
    s = "".join(a) + "</svg>"
    Path(n + ".svg").write_text(s)
    return s


def tube(x, y):
    group(x, y, 12)
    path("M-9 -22 V17 a9 9 0 0 0 18 0 V-22 Z", dark, 1.4, "#eff7fa")
    path("M-7 -6 H7 V17 a7 7 0 0 1 -14 0Z", "none", 0, rose)
    rect(-7, -10, 14, 4, "#f2cc85")
    rect(-11, -26, 22, 9, blue, ink, 2)
    for i in [-6, -2, 2, 6]:
        line(i, -24, i, -19, "#9bc6d9")
    line(-5, -14, -5, 16, "white", 1.5)
    end()


def cell(x, y, r, i=0):
    cs = [("#dcd9ee", violet), ("#cdeae6", teal), ("#dce8f3", blue), ("#f7d6bf", amber)]
    bg, col = cs[i]
    circ(x, y, r, bg, col, 1.1)
    circ(x - r * 0.17, y + 0.1 * r, 0.63 * r, col)
    if i in [1, 3]:
        circ(x + 0.24 * r, y - 0.12 * r, r * 0.33, bg)
    for k in range(3):
        circ(x + 0.48 * r, y + (k - 1) * r * 0.29, 0.85, col)


def plate(x, y):
    rect(x - 39, y - 23, 78, 46, "#f8f9fa", dark, 4, 1.2)
    for i in range(6):
        for j in range(3):
            px = x - 30 + i * 12
            py = y - 12 + j * 12
            circ(px, py, 4.55, "#f7e4de", "#ca958e", 0.9)
            circ(px, py, 1.7 if i < 4 - j else 3.9, rose if i < 4 - j else "#d99691")


def antibody(x, y, ang, c):
    group(x, y, ang)
    for u in [-1, 1]:
        path(f"M{1.6*u} 13 V1 L{9*u} -11", c, 2)
        path(f"M{5.8*u} 0 L{12*u} -9", c, 1.9)
        line(9 * u, -11, 11 * u, -14, amber, 2)
        line(12 * u, -9, 14 * u, -12, amber, 2)
    end()


start(
    960, "VaxScope | Classification and biological interpretation of vaccine responses"
)
title(10, 22, "a", "Antibody response across three time horizons")
txt(
    1018,
    22,
    "Baseline and short-term data define the prediction window",
    12,
    0,
    "end",
    dark,
)
for i, (x, s, t, col, bg) in enumerate(
    [
        (130, "Baseline (D0)", "RNA and baseline titre", dark, "#f1f4f6"),
        (387, "Short term (D7)", "Early immune response", teal, "#e7f5f1"),
        (648, "Mid term (D28)", "Antibody response class", blue, "#ecf3fa"),
        (906, "Long term (D180)", "Durability class, if measured", amber, "#fdf2e6"),
    ]
):
    rect(x - 118, 37, 236, 109, bg, "none", 5)
    mid(x, 119, s, 14, 1)
    mid(x, 137, t, 12)
    if i == 0:
        tube(x - 10, 68)
        cell(x + 14, 71, 11, 2)
    if i == 1:
        cell(x - 20, 67, 13)
        cell(x + 7, 71, 15, 1)
        cell(x + 27, 56, 10, 2)
    if i == 2:
        plate(x, 67)
    if i == 3:
        for dx, dy, rot in [(-28, -3, -32), (0, 4, 22), (28, -5, 28)]:
            antibody(x + dx, 67 + dy, rot, blue)
arr(50, 97, 989, 97)
for x, c in [(130, dark), (387, teal), (648, blue), (906, amber)]:
    circ(x, 97, 5, c, "white", 1)
line(517, 35, 517, 148, teal, 1.6, "4 3")
line(10, 161, 1028, 161)
title(10, 184, "b", "RNA feature discovery")
title(454, 184, "c", "Binary classification and model selection")
for i, (s, t) in enumerate(
    [
        ("Gene expression", "Paired changes in within-sample rank"),
        ("Immune and functional modules", "BTM (including M156.1) and other gene sets"),
        ("Data-driven representation", "Principal components fitted in training folds"),
        ("Cell composition", "Estimated cell fractions supplied by the user"),
    ]
):
    y = 218 + 47 * i
    txt(105, y - 2, s, 13, 1)
    txt(105, y + 15, t, 12.4)
    if i == 0:
        for r in range(4):
            for j in range(7):
                rect(
                    29 + j * 8,
                    y - 14 + r * 8,
                    7,
                    7,
                    [mint, teal, "#89b9ca", blue, "#d9e5f2"][(r * j + j + r) % 5],
                )
    if i == 1:
        for j, c in enumerate([blue, teal, violet]):
            for k in range(3):
                circ(39 + j * 17, y - 10 + k * 11, 4.5, c)
    if i == 2:
        arr(34, y + 15, 83, y + 15)
        arr(34, y + 15, 34, y - 17)
        for dx, dy in [
            (7, 7),
            (11, 3),
            (15, 6),
            (20, -4),
            (27, -9),
            (33, -6),
            (39, -12),
        ]:
            circ(34 + dx, y + dy, 2.8, blue)
        line(40, y + 10, 78, y - 14, teal, 1.7)
    if i == 3:
        cell(43, y, 12, 1)
        cell(69, y - 5, 13)
        cell(62, y + 11, 8, 2)
line(435, 178, 435, 390)
rect(469, 199, 548, 32, "#e7f5f1")
mid(
    743,
    219,
    "Measured antibody outcome   →   prespecified responder / non-responder label",
    13,
    1,
)
for x, lab in [(537, "Statistical"), (710, "Tree ensembles"), (904, "Deep learning")]:
    mid(x, 255, lab, 13.4, 1)
for i, t in enumerate(["Logistic regression", "Shrinkage LDA", "Gaussian naive Bayes"]):
    mid(537, 285 + 25 * i, t, 12.7)
for i, t in enumerate(["Random forest", "Extra trees", "Histogram gradient boosting"]):
    mid(710, 285 + 25 * i, t, 12.7)
for x in [615, 803]:
    line(x, 247, x, 345)
for i, (count, nextcount) in enumerate([(3, 5), (5, 4), (4, 1)]):
    for j in range(count):
        for k in range(nextcount):
            line(
                835 + i * 46,
                296 + 13 * (j - (count - 1) / 2),
                881 + i * 46,
                296 + 13 * (k - (nextcount - 1) / 2),
                "#97acb8",
                0.8,
            )
for i, count in enumerate([3, 5, 4, 1]):
    for j in range(count):
        circ(
            835 + i * 46,
            296 + 13 * (j - (count - 1) / 2),
            4.8,
            [dark, blue, teal, amber][i],
            "white",
            0.7,
        )
mid(905, 341, "MLP with two hidden layers", 12.5)
rect(469, 357, 548, 29, "#edf3f8")
mid(
    743,
    376,
    "Inner loop: select feature family and classifier by study-averaged Brier score",
    12.7,
    1,
)
line(10, 404, 1028, 404)
title(10, 427, "d", "Benchmark design")
txt(1020, 427, "Outer loop: test on a held-out group", 12.5, 1, "end")
for x, l in [
    (31, "Feature sets × seven classifiers"),
    (448, "Four separate holdout tests"),
    (753, "Evaluation on unseen groups"),
]:
    txt(x, 456, l, 13.5, 1)
for i, name in enumerate(["LR", "LDA", "NB", "RF", "ET", "GB", "MLP"]):
    mid(207 + i * 31, 482, name, 11.6, 1)
for i, label in enumerate(
    [
        "Clinical baseline",
        "Baseline + M156.1",
        "Baseline + 12 modules",
        "Baseline + genes",
        "Baseline + modules",
        "Baseline + PCA",
        "Baseline + cells",
        "Baseline + all families",
    ]
):
    y = 499 + i * 18.1
    txt(32, y + 4, label, 12)
    for j in range(7):
        col = [dark, violet, violet, teal, teal, teal, teal, blue][i]
        circ(207 + 31 * j, y, 4.5, "white", col, 1.45)
        if i > 2:
            circ(207 + 31 * j, y, 1.9, col)
txt(
    32,
    657,
    "Symbols indicate planned comparisons, not performance.",
    11.6,
    0,
    "start",
    dark,
)
for x in [426, 730]:
    line(x, 446, x, 663)
for i, (name, ex) in enumerate(
    [
        ("Study", "Independent cohorts"),
        ("Assay platform", "Microarray and RNA-seq"),
        ("Vaccine platform", "Inactivated, mRNA, viral vector"),
        ("Target virus", "Influenza, SARS-CoV-2 and others"),
    ]
):
    y = 485 + i * 43
    for j in range(4):
        rect(449 + j * 13, y - 7, 10, 18, amber if i == j else "#8cc6bc", "none", 1)
    txt(512, y, name, 12.9, 1)
    txt(512, y + 16, ex, 11.8)
for x, col, t in [(449, "#8cc6bc", "Train"), (533, amber, "Test")]:
    rect(x, 647, 11, 11, col)
    txt(x + 17, 657, t, 11.6)
for i, (s, t) in enumerate(
    [
        ("Discrimination", "AUROC and average precision"),
        ("Classification at 0.5", "Balanced accuracy and F1"),
        ("Probability error", "Brier score and gain over baseline"),
        ("Module stability", "Selection frequency across folds"),
    ]
):
    y = 485 + i * 43
    txt(753, y, s, 12.9, 1)
    txt(753, y + 16, t, 12.3)
txt(753, 657, "Secondary: titre regression (MAE, RMSE)", 12.1, 1)
line(10, 676, 1028, 676)
title(10, 700, "e", "Biological interpretation with optional independent evidence")
txt(1019, 700, "Processed inputs only", 12, 0, "end", dark)
for j, (s, t) in enumerate(
    [
        ("Bulk RNA", "Expression changes"),
        ("ATAC-seq", "Peak–gene links"),
        ("ChIP-seq", "Binding targets"),
        ("Immunofluorescence", "Quantified markers"),
        ("Single-cell RNA", "Donor-level contrasts"),
    ]
):
    x = 109 + 205 * j
    mid(x, 770, s, 13, 1)
    mid(x, 787, t, 12)
    y = 734
    if j == 0:
        for k, w in enumerate([13, 21, 30, 10, 25, 17, 8]):
            rect(x - 32 + k * 9, y + 14 - w, 6, w, blue if k < 3 else teal)
    if j in [1, 2]:
        line(x - 41, y + 12, x + 41, y + 12)
        for k in range(39):
            h = (
                2
                + abs(math.sin(k * 2)) * 2
                + 24 * math.exp(-(((k - 10) / (2.6 + j)) ** 2))
                + 18 * math.exp(-(((k - 28) / (j * 1.9)) ** 2))
            )
            rect(x - 39 + k * 2, y + 11 - h, 1.9, h, teal if j == 1 else violet)
    if j == 3:
        rect(x - 35, y - 18, 70, 36, ink, "none", 3)
        for k in range(11):
            xx = x - 27 + k * 5.5
            yy = y + 10 * math.sin(k * 3.5 + 0.4)
            circ(xx, yy, 4.7, "none", "#77e3ca" if k % 3 else "#ffb57d", 1.6)
            circ(xx, yy, 2, "#8ca5f7")
    if j == 4:
        for k in range(66):
            g = k % 3
            circ(
                x + [-22, 1, 25][g] + math.sin(k * 5) * ((k % 13) + 2),
                y + [3, -6, 6][g] + math.cos(k * 3.7) * (k % 10 + 2),
                2.2,
                [blue, teal, violet][g],
            )
    line(x, 796, x, 809)
line(109, 809, 929, 809)
arr(519, 809, 519, 822)
rect(78, 823, 882, 33, "#eef3f8", "none", 4)
mid(
    519,
    844,
    "Measured gene background    →    Module overlap and enrichment    →    FDR correction    →    Biological hypotheses",
    13,
    1,
)
line(10, 871, 1028, 871)
title(10, 895, "f", "Reproducible software distribution")
for i, (x, s, t) in enumerate(
    [
        (32, "GitHub-ready source", "Tests and build workflow"),
        (285, "Install locally", "Python wheel or source ZIP"),
        (549, "Run VaxScope", "Score, benchmark, interpret"),
        (813, "Audit results", "CSV tables and JSON settings"),
    ]
):
    txt(x, 923, s, 13, 1)
    txt(x, 942, t, 12.2)
    if i < 3:
        arr(x + 194, 925, x + 230, 925)
save("VaxScope")
