"""
Borehole / resistivity correlation and material classification for the web viewer.

Reads
  data/<zone>/boreholes/survey_collars.csv  drilling survey of the mire (2006-08), Gauss-Krüger zone 5 (EPSG:31469)
  data/<zone>/boreholes/survey_layers.csv   their layer descriptions (KA5 codes, base depth in dm)
  data/<zone>/boreholes/dp_layers.csv      hand-auger drillings (DP) from the NRI field work, placed along a profile
  docs/data/<zone>.json + docs/vol/<zone>.bin   the resistivity volume written by tools/build_web.py

Writes
  docs/data/<zone>_litho.json   boreholes (UTM 33N), ERT curve at each one, correlation stats, validation
  docs/vol/<zone>_litho.bin     look-up table  depth x log10(rho) -> (material class, confidence, support)

How the classification works
  Every borehole is sampled every 10 cm. Where the ERT volume has data, each sample gives a pair
  (depth, log10 rho) labelled with the material seen in the borehole. A Gaussian kernel density per material
  over that 2-D space, weighted by the number of samples, gives the probability of each material for any
  (depth, rho) pair. That table is what the viewer uses to paint the volume. Where too few borehole samples
  are near a (depth, rho) pair (mostly below the deepest borehole) the voxel is marked "unconstrained",
  except clearly resistive voxels (>= RHO_SAND_EXTRAP), which can only be sand / gravel here.
  The density is fitted on three materials (peat, lake mud, sand). Sand is then split by resistivity:
  >= RHO_SAND_DRY is dry (unsaturated) sand, below it saturated sand, which is electrically like the mud
  and so only inferred, mostly from depth. In the boreholes, a sand layer lying under peat or mud counts as
  saturated (it is below the bog water table), any other sand as dry.
  Lake mud is one class in the volume (organic and mineral muds have the same resistivity); the boreholes
  keep the two sub-types (organic gyttja Fh…, mineral silt/clay mud Fm…) for display only.
  Accuracy is estimated leaving one borehole out at a time.

Run from the repo root after tools/build_web.py:
    .venv/Scripts/python tools/build_boreholes.py
"""

import json
import os

import numpy as np
import pandas as pd
from pyproj import Transformer

OUT = "docs"
DATA = "data"

ZONES = {"weisseslauch": {"folder": "Weisses Lauch"}}

# material classes (index = code in the look-up table); one colour set, CVD-checked for all pairs on the
# white panel and on the dark 3D scene (#0d1620)
CLASSES = [
    {"key": "peat", "name": "Peat", "color": "#B4452C",
     "desc": "Reed, sedge and Sphagnum peat"},
    {"key": "mud", "name": "Lake mud (gyttja)", "color": "#3478D6",
     "desc": "Lake-bottom mud, mostly organic"},
    {"key": "sand_dry", "name": "Sand, dry", "color": "#B88A12",
     "desc": "Above the water table, at the rim"},
    {"key": "sand_sat", "name": "Sand, saturated (inferred)", "color": "#2FA58A",
     "desc": "Basin floor under the mud; placed by depth, uncertain"},
]
UNCONSTRAINED = {"key": "none", "name": "Unconstrained", "color": "#7D8794",
                 "desc": "Too far from any borehole sample"}
CI = {c["key"]: i for i, c in enumerate(CLASSES)}
# sub-types shown only in the borehole columns
SUBTYPES = {"mud_mineral": {"key": "mud_mineral", "parent": "mud", "name": "Silt/clay mud", "color": "#93B9EE",
                            "desc": "Mineral mud, thin, at the base of the fill"}}
TRAIN = ["peat", "mud", "sand"]          # what the density is fitted on
TRAIN_OF = {"peat": 0, "mud": 1, "sand_dry": 2, "sand_sat": 2}

BW_LOGR, BW_Z = 0.15, 0.75      # kernel widths: log10(ohm.m), metres
SUPPORT_MIN = 1.5               # summed kernel weight below which a cell is "unconstrained"
RHO_SAND_EXTRAP = 500.0         # unconstrained but this resistive -> dry sand
RHO_SAND_DRY = 300.0            # sand at least this resistive is dry, below it saturated
LUT_DZ, LUT_NR = 0.25, 128      # table resolution
EDGE_MIN = 3.0                  # boreholes closer than this to the end of a profile model are not used

CODE_NAMES = {
    "Hhs": "Sphagnum (bog-moss) peat", "Hnr": "reed / sedge peat", "Hnb": "brown-moss peat",
    "Hhe": "cotton-grass peat", "Hnr,s": "sandy reed peat", "Hhe,s": "sandy cotton-grass peat",
    "Fhg": "detritus gyttja", "Fhh": "peat mud", "Fhl": "liver mud (fine gyttja)",
    "Fhg,u": "silty detritus gyttja", "Fhl,u": "silty liver mud", "Fhh,u": "silty peat mud",
    "Fmu": "silt mud (clayey)", "Fmu,s": "sandy silt mud", "Fms": "sand mud", "Fms,u": "silty sand mud",
    "Ss": "sand", "Ss,u": "slightly silty sand", "Su3": "medium silty sand",
    "Sl3": "medium loamy sand", "Sl4": "strongly loamy sand",
}


def code_group(code):
    c = code.strip()
    if c.startswith("H"):
        return "peat"
    if c.startswith("F"):
        return "mud"
    return "sand"


# ───────────── resistivity volume ─────────────
class Volume:
    def __init__(self, key):
        self.meta = json.load(open(os.path.join(OUT, "data", f"{key}.json"), encoding="utf-8"))
        v = self.v = self.meta["volume"]
        raw = np.fromfile(os.path.join(OUT, v["file"]), dtype=np.uint8).reshape(v["nz"], v["ny"], v["nx"], 2)
        self.logr = np.where(raw[..., 1] > 127, v["vlo"] + (v["vhi"] - v["vlo"]) * raw[..., 0] / 255.0, np.nan)

    def column(self, E, N, depths):
        """log10(rho) at (E, N) for each depth (nearest voxel column, linear in depth); NaN where empty."""
        v = self.v
        dE, dN = E - v["E0"], N - v["N0"]
        s = dE * v["cos"] + dN * v["sin"]
        t = -dE * v["sin"] + dN * v["cos"]
        i = int(round((s - v["s0"]) / v["ds"]))
        j = int(round((t - v["t0"]) / v["dt"]))
        if not (0 <= i < v["nx"] and 0 <= j < v["ny"]):
            return np.full(len(depths), np.nan)
        col = self.logr[:, j, i]
        k = np.asarray(depths) / v["dz"]
        return np.interp(k, np.arange(v["nz"]), col, left=np.nan, right=np.nan)


def point_at(path, d):
    a = np.asarray(path)
    i = 0
    while i < len(a) - 2 and d > a[i + 1, 2]:
        i += 1
    t = (d - a[i, 2]) / (a[i + 1, 2] - a[i, 2])
    return a[i, 0] + (a[i + 1, 0] - a[i, 0]) * t, a[i, 1] + (a[i + 1, 1] - a[i, 1]) * t


def nearest_profile(profiles, E, N):
    best = (np.inf, None, None)
    for p in profiles:
        a = np.asarray(p["path"])
        for k in range(len(a) - 1):
            A, B = a[k, :2], a[k + 1, :2]
            u = B - A
            L = np.hypot(*u)
            u = u / L
            t = float(np.clip(np.dot([E - A[0], N - A[1]], u), 0, L))
            q = A + u * t
            dist = float(np.hypot(E - q[0], N - q[1]))
            if dist < best[0]:
                best = (dist, p["id"], float(a[k, 2] + (a[k + 1, 2] - a[k, 2]) * t / L))
    return best


# ───────────── boreholes ─────────────
def split_sand(layers):
    """Sand under peat or mud in the same hole is below the bog water table: saturated. Other sand: dry."""
    covered = False
    for l in layers:
        if l["group"] in ("peat", "mud"):
            covered = True
        elif l["group"] == "sand":
            l["group"] = "sand_sat" if covered else "sand_dry"
    return layers


def load_boreholes(base, profiles):
    holes = []
    tr = Transformer.from_crs("EPSG:31469", "EPSG:25833", always_xy=True)   # DHDN / GK5 -> ETRS89 / UTM 33N
    col = pd.read_csv(os.path.join(base, "survey_collars.csv"))
    lay = pd.read_csv(os.path.join(base, "survey_layers.csv"), comment="#")
    for _, c in col.iterrows():
        g = lay[lay.id == c.id]
        E, N = tr.transform(c.rw, c.hw)
        bots = g.bottom_dm.values / 10.0
        tops = np.r_[0.0, bots[:-1]]
        layers = split_sand([{"top": round(float(a), 2), "bottom": round(float(b), 2), "code": k.strip(),
                              "group": code_group(k), "desc": CODE_NAMES.get(k.strip(), k.strip()),
                              "sub": "mud_mineral" if k.strip().startswith("Fm") else None}
                             for a, b, k in zip(tops, bots, g.code.values)])
        holes.append({"id": c.id, "source": "survey", "date": c.date, "E": float(E), "N": float(N),
                      "elev": float(c.elev_m), "layers": layers})

    dp = pd.read_csv(os.path.join(base, "dp_layers.csv"), comment="#")
    prof = {p["id"]: p for p in profiles}
    for bid, g in dp.groupby("id", sort=False):
        p = prof.get(int(g.profile.iloc[0]))
        if p is None:
            print(f"[skip] {bid}: profile {g.profile.iloc[0]} not in the viewer")
            continue
        E, N = point_at(p["path"], float(g.dist_m.iloc[0]))
        g = g.sort_values("top_m")
        groups = list(g.group)
        # a thin root mat / humus layer takes the material of the layer below it
        for k in range(len(groups) - 1, -1, -1):
            if groups[k] == "topsoil":
                groups[k] = groups[k + 1] if k + 1 < len(groups) else "sand"
        layers = split_sand([{"top": float(r.top_m), "bottom": float(r.bottom_m), "code": "", "group": gg,
                              "desc": r.description + (" (topsoil)" if r.group == "topsoil" else ""), "sub": None}
                             for r, gg in zip(g.itertuples(), groups)])
        holes.append({"id": bid, "source": "NRI", "date": None, "E": float(E), "N": float(N), "elev": None,
                      "profile": int(g.profile.iloc[0]), "along": float(g.dist_m.iloc[0]), "layers": layers})
    return holes


def samples_for(hole, vol, step=0.1):
    bots = np.array([l["bottom"] for l in hole["layers"]])
    z = np.arange(step / 2, bots[-1], step)
    k = np.clip(np.searchsorted(bots, z, side="right"), 0, len(bots) - 1)
    grp = [hole["layers"][i]["group"] for i in k]
    lr = vol.column(hole["E"], hole["N"], z)
    return pd.DataFrame({"id": hole["id"], "z": z, "c": [CI[g] for g in grp],
                         "t": [TRAIN_OF[g] for g in grp], "lr": lr})


# ───────────── classifier ─────────────
def density(train, x, z):
    """Summed Gaussian kernels per training material at the query points -> array (len(TRAIN), n)."""
    out = np.zeros((len(TRAIN), len(x)))
    for ci in range(len(TRAIN)):
        t = train[train.t == ci]
        if len(t) == 0:
            continue
        dx = (x[:, None] - t.lr.values[None]) / BW_LOGR
        dz = (z[:, None] - t.z.values[None]) / BW_Z
        out[ci] = np.exp(-0.5 * (dx * dx + dz * dz)).sum(1)
    return out


def classify(train, x, z):
    d = density(train, x, z)
    tot = d.sum(0)
    p = d / np.maximum(tot, 1e-12)
    tri = p.argmax(0)
    conf = p.max(0)
    sand_cls = np.where(x >= np.log10(RHO_SAND_DRY), CI["sand_dry"], CI["sand_sat"])
    cls = np.choose(tri, [np.full(len(x), CI["peat"]), np.full(len(x), CI["mud"]), sand_cls])
    low = tot < SUPPORT_MIN
    sand_x = low & (x >= np.log10(RHO_SAND_EXTRAP))
    cls = np.where(low, len(CLASSES), cls)
    cls = np.where(sand_x, CI["sand_dry"], cls)
    conf = np.where(low, np.where(sand_x, 0.6, 0.0), conf)
    return cls, conf, tot


def validate(S):
    pred = np.empty(len(S), dtype=int)
    for bid in S.id.unique():
        m = (S.id == bid).values
        pred[m], _, _ = classify(S[~m], S.lr.values[m], S.z.values[m])
    n = len(CLASSES) + 1
    cm = np.zeros((len(CLASSES), n), dtype=int)
    for t, p in zip(S.c.values, pred):
        cm[t, p] += 1
    acc = float((pred == S.c.values).mean())
    base = float(S.c.value_counts(normalize=True).max())
    recall = [float(cm[i, i] / max(cm[i].sum(), 1)) for i in range(len(CLASSES))]
    return {"accuracy": round(acc, 3), "baseline": round(base, 3), "recall": [round(r, 3) for r in recall],
            "confusion": cm.tolist(), "n": int(len(S)), "boreholes": int(S.id.nunique()),
            "labels": [c["key"] for c in CLASSES] + [UNCONSTRAINED["key"]]}


def main():
    for key, cfg in ZONES.items():
        base = os.path.join(DATA, cfg["folder"], "boreholes")
        if not os.path.isdir(base):
            print(f"[skip] {key}: no {base}")
            continue
        vol = Volume(key)
        v = vol.v
        holes = load_boreholes(base, vol.meta["profiles"])

        # ERT curve and nearest profile for every borehole (for the info panel)
        zc = np.arange(0, v["depth"] + 1e-6, 0.25)
        pmap = {p["id"]: p for p in vol.meta["profiles"]}
        for h in holes:
            lr = vol.column(h["E"], h["N"], zc)
            ok = ~np.isnan(lr)
            h["ert"] = [[round(float(a), 2), round(float(b), 3)] for a, b in zip(zc[ok], lr[ok])]
            dist, pid, along = nearest_profile(vol.meta["profiles"], h["E"], h["N"])
            h["nearest"] = {"profile": pid, "offset": round(dist, 1), "along": round(along, 1)}
            h["depth"] = h["layers"][-1]["bottom"]
            p = pmap[pid]
            edge = min(along - p["xmin"], p["xmax"] - along)
            h["used"] = bool(ok.any()) and edge >= EDGE_MIN
            if ok.any() and not h["used"]:
                h["note"] = f"Not used: {edge:.1f} m from the end of Profile {pid}, poorly resolved there"

        S = pd.concat([samples_for(h, vol) for h in holes if h["used"]], ignore_index=True)
        S = S.dropna().reset_index(drop=True)
        skipped = [h["id"] for h in holes if h.get("note")]
        print(f"{key}: {len(holes)} boreholes, {len(S)} samples with ERT from {S.id.nunique()} boreholes"
              + (f" (edge, not used: {', '.join(skipped)})" if skipped else ""))

        # stats per class (resistivity distribution) + a thinned set of points for the strip plot
        stats = []
        rng = np.random.default_rng(0)
        for ci, c in enumerate(CLASSES):
            r = 10 ** S.lr[S.c == ci].values
            q = np.percentile(r, [10, 25, 50, 75, 90]) if len(r) else [None] * 5
            pts = r if len(r) <= 160 else rng.choice(r, 160, replace=False)
            stats.append({"key": c["key"], "n": int(len(r)),
                          "holes": int(S[S.c == ci].id.nunique()),
                          "p10": float(q[0]), "p25": float(q[1]), "p50": float(q[2]),
                          "p75": float(q[3]), "p90": float(q[4]),
                          "points": [round(float(x), 1) for x in np.sort(pts)]})
            print(f"  {c['name']:9s} n={len(r):4d}  median {q[2]:7.0f}  IQR {q[1]:.0f}-{q[3]:.0f} ohm.m")

        val = validate(S)
        print(f"  leave-one-borehole-out accuracy {val['accuracy']:.0%} (always 'peat': {val['baseline']:.0%}), "
              f"recall " + ", ".join(f"{c['key']} {r:.0%}" for c, r in zip(CLASSES, val["recall"])))

        # look-up table over the whole volume depth
        nz = int(round(v["depth"] / LUT_DZ)) + 1
        zs = np.arange(nz) * LUT_DZ
        xs = v["vlo"] + (v["vhi"] - v["vlo"]) * (np.arange(LUT_NR) + 0.5) / LUT_NR
        ZZ, XX = np.meshgrid(zs, xs, indexing="ij")
        cls, conf, tot = classify(S, XX.ravel(), ZZ.ravel())
        lut = np.zeros((nz, LUT_NR, 4), dtype=np.uint8)
        lut[..., 0] = cls.reshape(nz, LUT_NR)
        lut[..., 1] = np.round(conf.reshape(nz, LUT_NR) * 255)
        lut[..., 2] = np.round(np.clip(tot.reshape(nz, LUT_NR) / 20.0, 0, 1) * 255)
        lut[..., 3] = 255
        lut_file = f"vol/{key}_litho.bin"
        lut.tofile(os.path.join(OUT, lut_file))

        # material share of the filled volume (what the viewer will show)
        filled = ~np.isnan(vol.logr)
        kz = np.clip(np.round(np.arange(v["nz"]) * v["dz"] / LUT_DZ).astype(int), 0, nz - 1)
        kr = np.clip((np.nan_to_num(vol.logr, nan=v["vlo"]) - v["vlo"]) / (v["vhi"] - v["vlo"]) * LUT_NR,
                     0, LUT_NR - 1).astype(int)
        vcls = lut[kz[:, None, None], np.where(filled, kr, 0), 0]
        share = {(CLASSES + [UNCONSTRAINED])[i]["key"]: round(float((vcls[filled] == i).mean()), 3)
                 for i in range(len(CLASSES) + 1)}
        print("  volume share: " + ", ".join(f"{k} {s:.0%}" for k, s in share.items()))

        out = {
            "key": key,
            "classes": CLASSES, "unconstrained": UNCONSTRAINED, "subtypes": SUBTYPES,
            "lut": {"file": lut_file, "nz": nz, "nr": LUT_NR, "dz": LUT_DZ, "vlo": v["vlo"], "vhi": v["vhi"]},
            "params": {"bw_logr": BW_LOGR, "bw_z": BW_Z, "support_min": SUPPORT_MIN,
                       "rho_sand_extrap": RHO_SAND_EXTRAP, "rho_sand_dry": RHO_SAND_DRY, "edge_min": EDGE_MIN,
                       "max_sample_depth": round(float(S.z.max()), 2), "not_used": skipped},
            "stats": stats, "validation": val, "volume_share": share,
            "boreholes": holes,
        }
        with open(os.path.join(OUT, "data", f"{key}_litho.json"), "w", encoding="utf-8") as fh:
            json.dump(out, fh, ensure_ascii=False)
    print("done")


if __name__ == "__main__":
    main()
