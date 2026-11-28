"""Search for the viewer gene palette (OKLab, CVD-aware). Usage: python tools/gene_palette.py 1.2 0"""

import sys

import numpy as np

W = float(sys.argv[1])
rng = np.random.default_rng(1)


def oklab_to_lin(L):
    l_ = L[:, 0] + 0.3963377774 * L[:, 1] + 0.2158037573 * L[:, 2]
    m_ = L[:, 0] - 0.1055613458 * L[:, 1] - 0.0638541728 * L[:, 2]
    s_ = L[:, 0] - 0.0894841775 * L[:, 1] - 1.2914855480 * L[:, 2]
    l, m, s = l_**3, m_**3, s_**3
    return np.stack(
        [
            4.0767416621 * l - 3.3077115913 * m + 0.2309699292 * s,
            -1.2684380046 * l + 2.6097574011 * m - 0.3413193965 * s,
            -0.0041960863 * l - 0.7034186147 * m + 1.7076147010 * s,
        ],
        1,
    )


def lin_to_oklab(c):
    l = 0.4122214708 * c[:, 0] + 0.5363325363 * c[:, 1] + 0.0514459929 * c[:, 2]
    m = 0.2119034982 * c[:, 0] + 0.6806995451 * c[:, 1] + 0.1073969566 * c[:, 2]
    s = 0.0883024619 * c[:, 0] + 0.2817188376 * c[:, 1] + 0.6299787005 * c[:, 2]
    l_, m_, s_ = np.cbrt(l), np.cbrt(m), np.cbrt(s)
    return np.stack(
        [
            0.2104542553 * l_ + 0.7936177850 * m_ - 0.0040720468 * s_,
            1.9779984951 * l_ - 2.4285922050 * m_ + 0.4505937099 * s_,
            0.0259040371 * l_ + 0.7827717662 * m_ - 0.8086757660 * s_,
        ],
        1,
    )


# Machado et al. 2009, severity 1.0, linear RGB
DEU = np.array(
    [
        [0.367322, 0.860646, -0.227968],
        [0.280085, 0.672501, 0.047413],
        [-0.011820, 0.042940, 0.968881],
    ]
)
PRO = np.array(
    [
        [0.152286, 1.052583, -0.204868],
        [0.114503, 0.786281, 0.099216],
        [-0.003882, -0.048116, 1.051998],
    ]
)


def to_srgb(lin):
    lin = np.clip(lin, 0, 1)
    return np.where(lin <= 0.0031308, 12.92 * lin, 1.055 * lin ** (1 / 2.4) - 0.055)


# candidates: L 0.72-0.90 (black text readable, not white), chroma >= 0.08 (not grey)
cand = []
for L in np.linspace(0.70, 0.90, 9):
    for C in np.linspace(0.08, 0.26, 10):
        for h in np.radians(np.arange(0, 360, 4)):
            cand.append([L, C * np.cos(h), C * np.sin(h)])
cand = np.array(cand)
lin = oklab_to_lin(cand)
ok = np.all((lin >= 0) & (lin <= 1), 1)
cand, lin = cand[ok], lin[ok]
deu, pro = lin_to_oklab(np.clip(lin @ DEU.T, 0, 1)), lin_to_oklab(np.clip(lin @ PRO.T, 0, 1))


def dist(A, B):
    return np.sqrt(((A[:, None] - B[None]) ** 2).sum(-1))


def score_idx(idx):
    i = np.array(idx)
    D = np.minimum.reduce(
        [dist(cand[i], cand[i]), W * dist(deu[i], deu[i]), W * dist(pro[i], pro[i])]
    )
    np.fill_diagonal(D, 9)
    return D.min()


hue = np.degrees(np.arctan2(cand[:, 2], cand[:, 1])) % 360
OFF = float(sys.argv[2]) if len(sys.argv) > 2 else 0
sector = ((hue - OFF) % 360 // 24).astype(int)
groups = [np.where(sector == k)[0] for k in range(15)]
best = None
for trial in range(30):
    idx = [int(rng.choice(g)) for g in groups]
    cur = score_idx(idx)
    for it in range(4000):
        k = int(rng.integers(15))
        t = idx.copy()
        t[k] = int(rng.choice(groups[k]))
        s_ = score_idx(t)
        if s_ >= cur:
            idx, cur = t, s_
    if best is None or cur > best[0]:
        best = (cur, idx)
cur, idx = best
P = cand[idx]
# order: maximize the minimum adjacent distance (neighbors in the row), then sum
D = dist(P, P)


def objective(o):
    return min(
        D[o[i], o[j]] * (1.0 if j - i == 1 else 1.35 if j - i == 2 else 1.7)
        for i in range(15)
        for j in range(i + 1, min(15, i + 4))
    )


best_o = (-1, None)
for t in range(4000):
    o = list(rng.permutation(15))
    cur = objective(o)
    for _ in range(300):
        a, b = rng.integers(15, size=2)
        o2 = o.copy()
        o2[a], o2[b] = o2[b], o2[a]
        c2 = objective(o2)
        if c2 >= cur:
            o, cur = o2, c2
    if cur > best_o[0]:
        best_o = (cur, o)
o = best_o[1]
hexes = [
    "#%02x%02x%02x" % tuple((to_srgb(oklab_to_lin(P[[i]]))[0] * 255).round().astype(int)) for i in o
]
print(
    "W",
    W,
    "min pairwise (normal/CVD-weighted):",
    round(cur, 3),
    " min adjacent:",
    round(best_o[0], 3),
)
print(hexes)


def from_hex(hs):
    rgb = np.array([[int(h[i : i + 2], 16) / 255 for i in (1, 3, 5)] for h in hs])
    return np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)


def evaluate(name, hs):
    lin = from_hex(hs)
    A = lin_to_oklab(lin)
    Dd = lin_to_oklab(np.clip(lin @ DEU.T, 0, 1))
    Dp = lin_to_oklab(np.clip(lin @ PRO.T, 0, 1))
    D = np.minimum.reduce([dist(A, A), W * dist(Dd, Dd), W * dist(Dp, Dp)])
    np.fill_diagonal(D, 9)
    k = np.unravel_index(D.argmin(), D.shape)
    black = dist(A, lin_to_oklab(np.zeros((1, 3)))).min()
    white = dist(A, lin_to_oklab(np.ones((1, 3)))).min()
    print(
        f"{name:9s} min pair {D.min():.3f} ({hs[k[0]]} vs {hs[k[1]]}); min vs black {black:.2f}, vs white {white:.2f}"
    )


evaluate(
    "original",
    [
        "#00dfff",
        "#00ff00",
        "#0088ff",
        "#cdffaa",
        "#ff23ff",
        "#ffffe1",
        "#ff6f72",
        "#c6ffff",
        "#ffa700",
        "#d8d8ff",
        "#fffc00",
        "#00e438",
        "#ffb7e4",
        "#00d3da",
        "#ffffff",
    ],
)
evaluate(
    "interim",
    [
        "#00dfff",
        "#00ff00",
        "#0088ff",
        "#c8e65a",
        "#ff23ff",
        "#e6c27a",
        "#ff6f72",
        "#7fd6c2",
        "#ffa700",
        "#d8d8ff",
        "#fffc00",
        "#a0522d",
        "#ffb7e4",
        "#b38cff",
        "#9be0a0",
    ],
)
evaluate("new", hexes)
# extension for wider views (up to 31 genes): greedy farthest points after the first 15
ext = list(np.array(idx)[o])
for _ in range(16):
    d = np.minimum.reduce(
        [
            dist(cand, cand[ext]).min(1),
            W * dist(deu, deu[ext]).min(1),
            W * dist(pro, pro[ext]).min(1),
        ]
    )
    ext.append(int(d.argmax()))
allhex = [
    "#%02x%02x%02x" % tuple((to_srgb(oklab_to_lin(cand[[i]]))[0] * 255).round().astype(int))
    for i in ext
]
print("ALL", ",".join('"%s"' % h for h in allhex))
