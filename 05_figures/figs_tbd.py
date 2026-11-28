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
R = pd.read_csv(os.path.join(RES, "S6_spatial_RR.csv"), dtype={"sigungu_cd": str}); R["fbd_region"] = R.fbd_region.map(NFC)
G["sigungu_cd"] = G["sigungu_cd"].astype(str)
M = G.merge(R.drop(columns=["fbd_region"]), on="sigungu_cd", how="left", validate="one_to_one"); assert M.RR.notna().all() and len(M) == 229
from matplotlib.patches import Patch
from matplotlib.colors import ListedColormap, BoundaryNorm
fig, ax = plt.subplots(1, 2, figsize=(7.2, 4.8))
BR = [0, 0.8, 0.9, 1.1, 1.25, 10]; LAB = ["<0.80", "0.80–0.89", "0.90–1.09", "1.10–1.24", "≥1.25"]
COL = ["#2166ac", "#92c5de", "#f7f7f7", "#f4a582", "#b2182b"]
M["cls"] = pd.cut(M.RR, BR, right=False, labels=False)
M.plot(color=[COL[int(k)] for k in M.cls], linewidth=0.15, edgecolor="#555555", ax=ax[0])
ax[0].legend(handles=[Patch(facecolor=c, edgecolor="#555555", label=l) for c, l in zip(COL, LAB)], title="Relative risk", loc="lower right", frameon=False, fontsize=7.5, title_fontsize=8)
col = {"hotspot": "#67001f", "coldspot": "#4393c3", "neutral": "#f0f0f0"}
M.plot(color=M["class"].map(col), linewidth=0.15, edgecolor="#555555", ax=ax[1])
ax[1].legend(handles=[Patch(facecolor=col["hotspot"], edgecolor="#555555", label="Hotspot"), Patch(facecolor=col["coldspot"], edgecolor="#555555", label="Coldspot"), Patch(facecolor=col["neutral"], edgecolor="#555555", label="Neither")], loc="lower right", frameon=False, fontsize=7.5)
x0, y0, x1, y1 = M.total_bounds
for a, l in zip(ax, "AB"):
    a.set_axis_off(); a.text(0.02, 0.98, l, transform=a.transAxes, fontsize=12, fontweight="bold", va="top")
    a.annotate("N", xy=(0.10, 0.80), xytext=(0.10, 0.70), xycoords="axes fraction", ha="center", fontsize=8, fontweight="bold", arrowprops=dict(arrowstyle="-|>", color="k", lw=1))
    sx, sy = x0 + 0.55 * (x1 - x0), y0 - 0.01 * (y1 - y0)
    a.plot([sx, sx + 100000], [sy, sy], color="k", lw=2); a.text(sx + 50000, sy + 0.015 * (y1 - y0), "100 km", ha="center", fontsize=7)
plt.tight_layout()
os.makedirs(FIGOUT, exist_ok=True)
for ext, dpi in (("tif", 600), ("png", 200)):
    fig.savefig(os.path.join(FIGOUT, f"Figure1.{ext}"), dpi=dpi, pil_kwargs={"compression": "tiff_lzw"} if ext == "tif" else None, metadata=({"Software": None} if ext == "png" else None))
plt.close(fig)
from PIL import Image
for k in (1,):
    fp = os.path.join(FIGOUT, f"Figure{k}.tif"); im = Image.open(fp)
    if im.mode != "RGB": im.convert("RGB").save(fp, compression="tiff_lzw", dpi=(600, 600))
print("figs ok")
