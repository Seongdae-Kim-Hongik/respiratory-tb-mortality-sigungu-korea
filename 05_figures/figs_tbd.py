#!/usr/bin/env python3
# Part of the public analysis code for district-level respiratory tuberculosis mortality in Korea, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
import os, json, unicodedata
import numpy as np, pandas as pd, geopandas as gpd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, ListedColormap
from labels_tbd import _cov_label
SHP = os.environ["ST_SHP"]; RES = os.environ["ST_RES"]; NUMF = os.environ["ST_NUMBERS"]; FIGOUT = os.environ["ST_FIGOUT"]
_NUM = json.load(open(NUMF, encoding="utf-8")); NV = lambda k: _NUM[k]
NFC = lambda s: unicodedata.normalize("NFC", str(s))
plt.rcParams.update({"font.family": "Arial", "font.size": 9})
G = gpd.read_file(SHP); G["region"] = G["region"].map(NFC)
if G.crs is None: G = G.set_crs(5179, allow_override=True)
R = pd.read_csv(os.path.join(RES, "S6_spatial_RR.csv")); R["fbd_region"] = R.fbd_region.map(NFC)
M = G.merge(R, left_on="region", right_on="fbd_region", how="left"); assert M.RR.notna().all()
fig, ax = plt.subplots(1, 2, figsize=(7.2, 4.6))
norm = TwoSlopeNorm(vmin=M.RR.min(), vcenter=1.0, vmax=M.RR.max())
M.plot(column="RR", cmap="RdBu_r", norm=norm, linewidth=0.15, edgecolor="#555555", ax=ax[0])
sm = plt.cm.ScalarMappable(cmap="RdBu_r", norm=norm); cb = fig.colorbar(sm, ax=ax[0], fraction=0.04, pad=0.01); cb.set_label("Relative risk")
col = {"hotspot": "#c0392b", "coldspot": "#2471a3", "neutral": "#e5e5e5"}
M.plot(color=M["class"].map(col), linewidth=0.15, edgecolor="#555555", ax=ax[1])
from matplotlib.patches import Patch
ax[1].legend(handles=[Patch(color=col["hotspot"], label="Hotspot"), Patch(color=col["coldspot"], label="Coldspot"), Patch(color=col["neutral"], label="Neither")], loc="lower right", frameon=False, fontsize=8)
for a, l in zip(ax, "AB"):
    a.set_axis_off(); a.text(0.02, 0.98, l, transform=a.transAxes, fontsize=12, fontweight="bold", va="top")
plt.tight_layout()
os.makedirs(FIGOUT, exist_ok=True)
for ext, dpi in (("tif", 600), ("png", 200)):
    fig.savefig(os.path.join(FIGOUT, f"Figure1.{ext}"), dpi=dpi, pil_kwargs={"compression": "tiff_lzw"} if ext == "tif" else None)
plt.close(fig)
from PIL import Image
for k in (1,):
    fp = os.path.join(FIGOUT, f"Figure{k}.tif"); im = Image.open(fp)
    if im.mode != "RGB": im.convert("RGB").save(fp, compression="tiff_lzw", dpi=(600, 600))
print("figs ok")
