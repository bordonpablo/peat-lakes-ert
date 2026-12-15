"""
Prepare the static web viewer data (docs/data, docs/tex, docs/img).

Reads, per zone:
  - Res2DInv .xyz exports  -> one RGBA texture per profile (transparent outside the model)
  - coordinates CSV        -> profile polyline in UTM 33N (EPSG:32633)
  - inversion image        -> web-sized JPEG for the info panel

Run from the repo root:
    .venv/Scripts/python tools/build_web.py
"""

import json
import os

import numpy as np
import pandas as pd
from PIL import Image
from scipy.interpolate import LinearNDInterpolator

OUT = "docs"
DATA = "data"

# Same colour bands as the Surfer images / view3d_ert.py
BOUNDS = [15, 25, 35, 55, 85, 115, 155, 200, 300, 500, 1000, 2000]
COLORS = ["#0000AA", "#0055FF", "#00CCFF", "#00FF99", "#AAFF00", "#FFFF00",
          "#AA7733", "#FF8800", "#FF0000", "#880000", "#440033"]

ZONES = {
    "weisseslauch": {
        "title": "Weißes Lauch",
        "folder": "Weisses Lauch",
        "coords": "coordinates/Perfiles_unified.csv",
        "coord_cols": ("Profile_ID", "Distance_m", "Easting_X", "Northing_Y"),
        "images": "ERT images",
        "xyz": {
            1: "Profil 1-Whlg.721pkt-corr.xyz",
            2: "Profil 2 -Messung1-865pkt-corr.xyz",
            4: "profil4-865pkt-corr.xyz",
            5: "Profile 5 WS-2-12+R1-corr.xyz",
            6: "Profile 6 WS-2-12+R1.xyz",
            7: "Profile 7 WS-12-2-corr.xyz",
            8: "Profile 8 WS-12-2-corr.xyz",
            9: "Profile 9 WS-48-2-13-cor.xyz",
            10: "Profile 10 WS-48-12-corr.xyz",
            11: "Profile 11 WS-48-corr_bis.xyz",
            12: "Profile 12 .xyz",
        },
        "image_files": {
            1: "Profile 1.jpg", 2: "Profile 2.jpg", 4: "Profile 4.jpg",
            5: "Profile 5.jpg", 6: "Profile 6.jpg", 7: "Profile 7.jpg",
            8: "Profile 8.jpg", 9: "Profile 9.jpg", 10: "Profile 10.bmp",
            11: "Profile 11.bmp", 12: "Profile 12.bmp",
        },
    },
    "kleinsee": {
        "title": "Kleinsee",
        "folder": "Kleinsee",
        "coords": "coordinates/kleinsee_perfiles_puntos_modificado.csv",
        "coord_cols": ("profile_id", "meter", "easting_x", "northing_y"),
        "images": "ERT values",
        "xyz": {n: f"profile{n}.xyz" for n in (1, 2, 3, 4)},
        "image_files": {n: f"profile_0{n}.tif" for n in (1, 2, 3, 4)},
    },
}


def read_xyz(path):
    rows = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("/"):
                if rows:          # first comment after the model blocks: pseudosection / sensitivity follow, stop
                    break
                continue
            p = s.split()
            if len(p) >= 3:
                try:
                    rows.append((float(p[0]), float(p[1]), float(p[2])))
                except ValueError:
                    pass
    df = pd.DataFrame(rows, columns=["x", "z", "rho"])
    return df[df["rho"] > 0].reset_index(drop=True)


def hex_rgb(h):
    return tuple(int(h[i:i + 2], 16) for i in (1, 3, 5))


def build_field(df):
    """Linear interpolator of log10(rho) over (distance, depth); the first row is extended to z=0."""
    top = df[df.z >= df.z.max() - 1e-6].copy()
    top["z"] = 0.0
    d = pd.concat([df, top])
    return LinearNDInterpolator(np.column_stack([d.x, d.z]), np.log10(d.rho))


def make_texture(df, path, px_x=0.25, px_z=0.1):
    """Linear interpolation of log10(rho) on a fine grid, painted with the banded palette."""
    x0, x1 = df.x.min() - 0.5, df.x.max() + 0.5
    zt, zb = 0.0, df.z.min()          # depth is negative downwards
    # blocks are centred: extend to the surface and just below the deepest centre
    zb = zb - 0.5
    gx = np.arange(x0, x1, px_x) + px_x / 2
    gz = np.arange(zt, zb, -px_z) - px_z / 2

    interp = build_field(df)
    GX, GZ = np.meshgrid(gx, gz)
    val = interp(GX, GZ)
    ohm = 10 ** val

    idx = np.digitize(ohm, BOUNDS[1:-1])          # 0..10
    pal = np.array([hex_rgb(c) for c in COLORS], dtype=np.uint8)
    rgba = np.zeros(val.shape + (4,), dtype=np.uint8)
    ok = ~np.isnan(val)
    rgba[ok, :3] = pal[idx[ok]]
    rgba[ok, 3] = 255
    Image.fromarray(rgba, "RGBA").save(path, optimize=True)
    return dict(xmin=float(x0), xmax=float(x1), zmin=float(zb), zmax=0.0,
                rho_min=float(df.rho.min()), rho_max=float(df.rho.max()))


def polyline_xy(path, d):
    """Position (E, N) at distance d along a [[E, N, dist], ...] polyline (linear, extrapolating at the ends)."""
    a = np.asarray(path)
    i = np.clip(np.searchsorted(a[:, 2], d) - 1, 0, len(a) - 2)
    t = (d - a[i, 2]) / (a[i + 1, 2] - a[i, 2])
    return a[i, 0] + (a[i + 1, 0] - a[i, 0]) * t, a[i, 1] + (a[i + 1, 1] - a[i, 1]) * t


V_LO, V_HI = 1.0, 4.0     # log10(ohm.m) range encoded in 8 bits (10 .. 10 000)


def make_volume(items, out_path, ds=1.0, dt=1.0, dz=0.5):
    """
    Fill the space between neighbouring profiles by linear interpolation of log10(rho).
    items: list of dicts with 'field' (interpolator), 'path', 'xmin', 'xmax', 'zmin'.
    Grid axes: s along the mean profile direction, t across it, z downwards.
    Voxels are only filled between two adjacent profiles that both have data there (no extrapolation).
    """
    # mean profile direction
    vec = np.zeros(2)
    for it in items:
        p = np.asarray(it["path"])
        vec += p[-1, :2] - p[0, :2]
    vec /= np.hypot(*vec)
    cs, sn = vec
    E0 = float(np.mean([q[0] for it in items for q in it["path"]]))
    N0 = float(np.mean([q[1] for it in items for q in it["path"]]))

    prof = []
    for it in items:
        d = np.arange(it["xmin"], it["xmax"] + 0.25, 0.25)
        e, n = polyline_xy(it["path"], d)
        s = (e - E0) * cs + (n - N0) * sn
        t = -(e - E0) * sn + (n - N0) * cs
        o = np.argsort(s)
        prof.append(dict(field=it["field"], d=d[o], s=s[o], t=t[o]))
    prof.sort(key=lambda q: q["t"].mean())

    smin = min(q["s"].min() for q in prof); smax = max(q["s"].max() for q in prof)
    tmin = min(q["t"].min() for q in prof); tmax = max(q["t"].max() for q in prof)
    depth = max(-it["zmin"] for it in items)
    S = np.arange(smin, smax + ds, ds)
    T = np.arange(tmin, tmax + dt, dt)
    Z = -np.arange(0, depth + dz, dz)
    ns, nt, nz = len(S), len(T), len(Z)

    vol = np.full((nz, nt, ns), np.nan, dtype=np.float32)
    for k, s in enumerate(S):
        cols = []
        for q in prof:
            if s < q["s"][0] or s > q["s"][-1]:
                cols.append(None)
                continue
            d = np.interp(s, q["s"], q["d"])
            cols.append((np.interp(s, q["s"], q["t"]), q["field"](np.full(nz, d), Z)))
        for a, b in zip(cols[:-1], cols[1:]):
            if a is None or b is None:
                continue
            (ta, va), (tb, vb) = a, b
            if tb <= ta:
                continue
            m = (T >= ta) & (T <= tb)
            w = ((T[m] - ta) / (tb - ta))[:, None]
            vol[:, m, k] = (va[None, :] * (1 - w) + vb[None, :] * w).T

    valid = ~np.isnan(vol)
    r = np.clip((vol - V_LO) / (V_HI - V_LO), 0, 1) * 255
    rg = np.zeros((nz, nt, ns, 2), dtype=np.uint8)
    rg[..., 0] = np.where(valid, np.round(r), 0)
    rg[..., 1] = np.where(valid, 255, 0)
    rg.tofile(out_path)
    return dict(file=os.path.basename(out_path), nx=ns, ny=nt, nz=nz,
                s0=float(S[0]), t0=float(T[0]), ds=ds, dt=dt, dz=dz,
                lenS=float(ds * (ns - 1)), lenT=float(dt * (nt - 1)), depth=float(dz * (nz - 1)),
                cos=float(cs), sin=float(sn), E0=E0, N0=N0, vlo=V_LO, vhi=V_HI,
                filled=float(valid.mean()))


def main():
    for d in ("data", "tex", "img", "vol"):
        os.makedirs(os.path.join(OUT, d), exist_ok=True)

    legend = {"bounds": BOUNDS, "colors": COLORS}
    for key, cfg in ZONES.items():
        base = os.path.join(DATA, cfg["folder"])
        cid, cdist, ce, cn = cfg["coord_cols"]
        coords = pd.read_csv(os.path.join(base, cfg["coords"]))
        coords.columns = coords.columns.str.strip()

        profiles = []
        vol_items = []
        for num, fname in sorted(cfg["xyz"].items()):
            name = f"Profile {num}"
            xyz_path = os.path.join(base, "xyz", fname)
            if not os.path.isfile(xyz_path):
                print(f"[skip] {key} {name}: no xyz")
                continue
            c = coords[coords[cid].str.strip() == name].sort_values(cdist)
            if len(c) < 2:
                print(f"[skip] {key} {name}: no coordinates")
                continue
            df = read_xyz(xyz_path)
            tex_name = f"{key}_p{num}.png"
            ext = make_texture(df, os.path.join(OUT, "tex", tex_name))
            path_pts = [[float(a), float(b), float(m)] for m, a, b in zip(c[cdist], c[ce], c[cn])]
            vol_items.append(dict(field=build_field(df), path=path_pts, xmin=float(df.x.min()),
                                  xmax=float(df.x.max()), zmin=ext["zmin"]))

            img_name = None
            src = cfg["image_files"].get(num)
            if src and os.path.isfile(os.path.join(base, cfg["images"], src)):
                im = Image.open(os.path.join(base, cfg["images"], src)).convert("RGB")
                im.thumbnail((1600, 1600))
                img_name = f"{key}_p{num}.jpg"
                im.save(os.path.join(OUT, "img", img_name), quality=85, optimize=True)

            profiles.append({
                "id": num, "name": name, "tex": f"tex/{tex_name}", "img": f"img/{img_name}" if img_name else None,
                "path": [[float(a), float(b), float(m)] for m, a, b in
                         zip(c[cdist], c[ce], c[cn])],
                **ext,
            })
            print(f"{key} {name}: {len(df)} blocks, x {ext['xmin']:.0f}-{ext['xmax']:.0f} m, "
                  f"depth {ext['zmin']:.1f} m")

        vol = make_volume(vol_items, os.path.join(OUT, "vol", f"{key}.bin"))
        print(f"{key} volume: {vol['nx']}x{vol['ny']}x{vol['nz']} voxels, {vol['filled']*100:.0f}% filled")
        vol["file"] = f"vol/{vol['file']}"
        with open(os.path.join(OUT, "data", f"{key}.json"), "w", encoding="utf-8") as fh:
            json.dump({"key": key, "title": cfg["title"], "legend": legend,
                       "profiles": profiles, "volume": vol}, fh, ensure_ascii=False)

    print("done")


if __name__ == "__main__":
    main()
