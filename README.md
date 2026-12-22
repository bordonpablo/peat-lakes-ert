# Peatland ERT Survey, Brandenburg

> 🔗 **[Open the 3D viewer](https://bordonpablo.github.io/peat-lakes-ert/)**

![ERT sections over satellite imagery](docs/screenshots/web-sections.png)

ERT survey results from two peatland sites in the Cottbus-Brandenburg area of northeastern Germany: **Weißes Lauch** and **Kleinsee**.

The measurements were carried out during field campaigns between 2023 and 2026 as part of the NRI (Natural Resources Investigations) course of the ERM (Environmental and Resource Management) Master's programme at the BTU Cottbus-Senftenberg.

## Why ERT in peatlands?

![Kleinsee: peatland edge with the lake in the background](docs/images/Kleinsee.jpg)

Brandenburg is a glacial landscape. During the last ice age, retreating glaciers left behind layers of sand, gravel and clay, along with many small lakes and wetlands, and peat has been accumulating in them ever since. That peat matters because it stores a lot of carbon, and knowing how thick it is and where it sits is useful.

ERT works well here because the materials have very different resistivities. Peat is wet and organic so it conducts well. Dry sand and gravel are poor conductors. Clay falls somewhere in the middle. That contrast is what shows up in the inversion images.

The two sites were surveyed with multiple parallel profiles, and the results are what this viewer lets you explore.

## The web viewer

Each profile is drawn as a vertical section in its real position, on top of satellite imagery. You can:

- Hover a section to read the resistivity band, the distance along the line and the depth.
- Click a section (or its number) to select it and see the original inversion image.
- Switch to **Particles** to fill the space between profiles with a cloud of points, colored by resistivity.
- Filter the cloud by resistivity range (for example only the conductive part, which is where peat and clay show up) and cut the block to look inside.
- Change the vertical exaggeration and the satellite opacity.
- Read depths on the vertical depth scale, hide the particles above a given depth (*Hide above*), or show a **horizontal depth slice**: a map of the volume at any depth chosen with a slider, colored by resistivity or material. It reads best with *Sections* and the *Top* view.

![Particle view](docs/screenshots/web-particles.png)

The particle cloud is a linear interpolation between neighbouring profiles, so it is an estimate and not measured data. It is only filled where two adjacent profiles both have data.

### Boreholes and material view (Weißes Lauch)

The drillings at Weißes Lauch are shown as colored columns at their true position and depth:

- 27 drillings from a 2006–08 soil survey of the mire (up to 9.4 m, white ring).
- 23 hand-auger drillings from the field course, along the profiles (up to 2.3 m, yellow ring).

Hover a borehole to read the layer and the resistivity there. Click it to see its log next to the resistivity curve and the predicted material.

The survey summary gives the typical sequence: sand at the base, then silt and organic muds, then thick reed and Sphagnum peat. At the rim, the peat lies directly on sand.

With **Color by → Material**, the volume is painted as **peat**, **lake mud (gyttja)**, **dry sand** (above the water table, at the rim) or **saturated sand (inferred)** (the basin floor). Each borehole is compared with the resistivity every 10 cm. From those pairs, a kernel density over depth and resistivity gives the most likely material and a confidence for every voxel. Voxels far from any borehole sample, mostly below ~9 m, are *unconstrained*.

Saturated sand conducts like the mud, so it is placed by depth alone: an interpretation, not something the ERT resolves. In the borehole columns, lake mud is split into organic and mineral mud; the volume cannot tell them apart.

Reliability is in the *Boreholes vs resistivity* panel. Away from the boreholes, the material comes from resistivity alone. To test it, each borehole was hidden in turn, its material predicted from the ERT and the other boreholes, and compared with its real log: about 80 % correct. Saying "peat" everywhere would already give 70 %. Peat and mud overlap in resistivity (medians ~150 vs ~110 Ω·m) and differ mostly by depth.

Imagery is from Esri World Imagery. You need an internet connection because the satellite tiles and three.js are loaded from the web.

### Running it locally

```bash
python -m http.server 8000 --directory docs
```

Then open http://localhost:8000. Opening `docs/index.html` by double click will not work, the browser blocks loading the data files that way.

### Updating the data

The viewer reads pre-built files in `docs/`. After changing anything in `data/`, rebuild them:

```bash
python tools/build_web.py
```

This reads the Res2DInv `.xyz` files and the coordinates, and writes the section textures, the interpolated volume and the web-sized inversion images. Only the first block of each `.xyz` is used (the model blocks), the pseudosection and sensitivity data further down in the file are ignored.

Then rebuild the boreholes and the material classification. It needs the volume from the step above:

```bash
python tools/build_boreholes.py
```

It reads `data/Weisses Lauch/boreholes/`:

| File | Content |
|---|---|
| `survey_collars.csv` | survey drillings: id, date, Gauss-Krüger zone 5 coordinates (EPSG:31469, converted to UTM 33N), elevation |
| `survey_layers.csv` | their layers: base depth (dm) and KA5 code |
| `dp_layers.csv` | field-course hand-auger drillings: profile, distance along it, layers with material group |

It writes `docs/data/weisseslauch_litho.json` and the look-up table `docs/vol/weisseslauch_litho.bin`. Boreholes within 3 m of the end of a profile model are shown but not used for the correlation, because the inversion is poorly resolved there.

The site is published with GitHub Pages from the `docs/` folder of `main`.

## Other versions

**Map viewer (Streamlit)**

> 🔗 [geoviewer-ghwnbvhsbfwvkvxflu2msr.streamlit.app](https://geoviewer-ghwnbvhsbfwvkvxflu2msr.streamlit.app)

A flat 2D map. Pick a zone, click a profile line, and the inversion image opens on the right.

```bash
pip install -r requirements.txt
streamlit run app.py
```

**3D block on your machine (PyVista)**

All profiles stacked and interpolated into a 3D resistivity volume. You need Python and a local copy of the repo.

```bash
git clone https://github.com/bordonpablo/peat-lakes-ert.git
cd peat-lakes-ert

python -m venv .venv
.\.venv\Scripts\activate
pip install -r requirements_dev.txt

python view3d_ert.py weisseslauch
python view3d_ert.py kleinsee
```

Controls in the 3D window:

| Key / action | Effect |
|---|---|
| `T` | Switch between cut planes and fence diagram |
| Right-click | Show nearest profile name |
| Left-click drag | Rotate |
| Scroll | Zoom |
| `R` | Reset camera |
| `P` | Save screenshot |

## Color scale

Log scale from 15 to 2000 Ohm/m, matching the Surfer output from the field reports:

dark blue / cyan / green / yellow / brown / orange / red / dark purple

## Adding a new zone

**Web viewer:** add an entry to the `ZONES` dict in `tools/build_web.py` (folder, coordinates CSV, `.xyz` files per profile, inversion images), add the zone to the selector in `docs/index.html`, and run `python tools/build_web.py`.

**Map viewer (Streamlit):** create `data/<zone>/inventory.csv` with these columns:

| Column | What it is |
|---|---|
| `name` | Profile name |
| `type` | `ERT` |
| `zone` | Zone name |
| `lat`, `lon` | Center point (WGS84) |
| `start_lat/lon`, `end_lat/lon` | Line endpoints |
| `image_path` | Path to inversion image |
| `description` | Any notes |

The zone shows up automatically in the app on next restart.

**PyVista viewer:** add an entry to the `ZONES` dict at the top of `view3d_ert.py`:

```python
"mynewzone": {
    "title":     "My New Zone",
    "xyz_dir":   r"data\MyNewZone\xyz",
    "y_ref":     1,
    "y_spacing": 15.0,
    "ve":        5,
    "clim":      [15.0, 2000.0],
    "res":       (2.0, 2.0, 1.0),
    "profiles":  {1: "profile1.xyz", 2: "profile2.xyz"},
},
```

## Project structure

```
peat-lakes-ert/
├── docs/                  <- web viewer (published with GitHub Pages)
│   ├── index.html
│   ├── data/ tex/ img/ vol/   <- generated by tools/build_web.py
│   └── screenshots/
├── tools/build_web.py     <- builds the web viewer data
├── tools/build_boreholes.py <- boreholes, correlation and material classification
├── app.py                 <- Streamlit map viewer
├── view3d_ert.py          <- PyVista 3D viewer
├── requirements.txt       <- Streamlit app only
├── requirements_dev.txt   <- full local setup (includes PyVista)
└── data/
    ├── Weisses Lauch/
    │   ├── inventory.csv
    │   ├── ERT images/
    │   ├── coordinates/
    │   └── xyz/
    └── Kleinsee/
        ├── inventory.csv
        ├── ERT values/
        ├── coordinates/
        └── xyz/
```

## Stack

[three.js](https://threejs.org) · [Esri World Imagery](https://www.arcgis.com/home/item.html?id=10df2279f9684e4a9f6a7f08febac2a9) · [SciPy](https://scipy.org) · [Pillow](https://pillow.readthedocs.io) · [Streamlit](https://streamlit.io) · [Folium](https://python-visualization.github.io/folium/) · [PyVista](https://pyvista.org)
