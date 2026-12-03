#!/usr/bin/env python3
# Part of the public analysis code for district markers of respiratory tuberculosis deaths in the Republic of Korea, 2011-2024 (MIT licence). See README.md.
"""Figures for the district TB-death marker paper (no model fitting; reads fitted outputs).
Figure 1: posterior district relative risk (A) and hotspot/coldspot class (B), main model.
Figure 2: medical aid type 1 and current smoking rate ratios across main, education and other models.
usage: python3 -I fig_tbd.py <results_dir> <shapefile> <out_dir>"""
import sys, os, re
import numpy as np, pandas as pd, geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Patch, FancyArrow

RES, SHP, OUT = sys.argv[1:4]
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.family": "Arial", "font.size": 10, "axes.linewidth": 1.0})
LETTER = 48  # one constant for every panel letter (house rule: same size, upper case)
from matplotlib.patches import Polygon, Rectangle

def north(ax, x=0.86, y=0.80, h=0.09, w=0.035):
    """slim triangle north arrow with N (axes fraction)"""
    ax.add_patch(Polygon([(x - w / 2, y), (x, y + h), (x + w / 2, y), (x, y + h * 0.28)], closed=True, transform=ax.transAxes, facecolor="black", edgecolor="black", lw=0.6))
    ax.text(x, y + h + 0.01, "N", transform=ax.transAxes, ha="center", va="bottom", fontsize=14, fontweight="bold")

def scalebar(ax, x0=1230000, y0=1490000, seg=50000):
    """0-50-100 km alternating black/white bar in EPSG:5179 metres (sea, south-east of the peninsula)"""
    for k in range(2):
        ax.add_patch(Rectangle((x0 + k * seg, y0), seg, 9000, facecolor="black" if k == 0 else "white", edgecolor="black", lw=0.8))
    for k, lab in enumerate(("0", "50", "100")):
        ax.text(x0 + k * seg, y0 - 6000, lab, ha="center", va="top", fontsize=7)
    ax.text(x0 + 2 * seg + 12000, y0 + 4500, "km", ha="left", va="center", fontsize=7)

# ---------- Figure 1 ----------
G = gpd.read_file(SHP)
if G.crs is None: G = G.set_crs(epsg=5179, allow_override=True)
print("CRS", G.crs.to_epsg())
G["sigungu_cd"] = G.sigungu_cd.astype(str).str.replace(r"\.0$", "", regex=True)
R = pd.read_csv(f"{RES}/S6_spatial_RR.csv", dtype={"sigungu_cd": str})
assert len(R) == 229 and R.sigungu_cd.is_unique
sd = set(G.sigungu_cd) ^ set(R.sigungu_cd)
print("geometry vs analytic districts symmetric difference:", sorted(sd)); assert not sd, "지도와 분석 시군구 불일치"
M = G.merge(R[["sigungu_cd", "RR", "class"]], on="sigungu_cd", how="left", validate="one_to_one")
assert M.RR.notna().all(), "district without RR"
fig, axs = plt.subplots(1, 2, figsize=(7.2, 4.6))
br = np.quantile(M.RR, [0, .2, .4, .6, .8, 1.0])
cols5 = ["#2166ac", "#92c5de", "#f7f7f7", "#f4a582", "#b2182b"]
k5 = np.clip(np.searchsorted(br, M.RR.values, side="right") - 1, 0, 4)
M.plot(color=[cols5[k] for k in k5], ax=axs[0], linewidth=0.1, edgecolor="#555555")
labs = [f"{br[k]:.2f}\u2013{br[k + 1]:.2f}" for k in range(5)]
axs[0].legend(handles=[Patch(facecolor=c, edgecolor="#555555", label=l) for c, l in zip(cols5, labs)], title="Relative risk",
              loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=3, frameon=False, fontsize=9, title_fontsize=9)
col = {"hotspot": "#c0392b", "coldspot": "#2471a3", "neutral": "#e5e5e5"}
M.plot(color=M["class"].map(col), ax=axs[1], linewidth=0.1, edgecolor="#555555")
n = M["class"].value_counts()
axs[1].legend(handles=[Patch(facecolor=col["hotspot"], edgecolor="#555555", label=f"Hotspot (n = {n['hotspot']})"),
                       Patch(facecolor=col["coldspot"], edgecolor="#555555", label=f"Coldspot (n = {n['coldspot']})"),
                       Patch(facecolor=col["neutral"], edgecolor="#555555", label=f"Neither (n = {n['neutral']})")],
              loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=2, frameon=False, fontsize=9)
for ax in axs:
    ax.set_axis_off(); north(ax); scalebar(ax)
fig.tight_layout(rect=(0, 0.02, 1, 0.93))
for ax, L in zip(axs, "AB"):
    bb = ax.get_position(); fig.text(bb.x0, 0.99, L, fontsize=LETTER, fontweight="bold", va="top", ha="left")
for ext, kw in (("tiff", dict(dpi=600, pil_kwargs={"compression": "tiff_lzw"})), ("png", dict(dpi=300))):
    fig.savefig(f"{OUT}/Figure1.{ext}", facecolor="white", **kw)
plt.close(fig)

# ---------- Figure 2 ----------
def row(path, model):
    d = pd.read_csv(path)
    c = {k: k for k in d.columns}
    vcol = next(x for x in ("cov", "variable", "term") if x in d.columns)
    out = {}
    for v in ("ext__medical_aid1_per100k", "current_smoking_rate"):
        r = d[d[vcol] == v].iloc[0]
        out[v] = (float(r["IRR"]), float(r["lo"]), float(r["hi"]), str(r["cred"]).upper() == "TRUE")
    return model, out

MODELS = [("Main model", "S3_main_IRR.csv"),
          ("+ University graduates", "../results_sedu/S3_main_IRR.csv"),
          ("+ Graduates fixed at 2015", "S62_table_T7_sedu_fixed2015.csv"),
          ("+ University level incl. enrolled", "S62_table_T7_sedu_incl_enrolled.csv"),
          ("+ Graduates of each level only", "S62_table_T7_sedu_each.csv"),
          ("+ Graduates, 2015\u20132020", "S62_table_T7_sedu_2015_2020.csv"),
          ("+ Graduates, excl. Sejong 2013\u20132014", "S62_table_T7_sedu_excl_sejong1314.csv"),
          ("Older single households, 2015\u20132024", "S62_table_T8_s2_2015_2024.csv"),
          ("+ General recipients, 2016\u20132024", "S62_table_T13_general_recipient_2016_2024.csv"),
          ("+ All recipients, 2013\u20132024", "S62_table_T13_total_recipient_2013_2024.csv"),
          ("Without long-term care hospitals", "S62_table_H1_excl_ltch.csv"),
          ("2011\u20132020", "S62_table_H2_2011_2020.csv")]
rows = [row(os.path.normpath(os.path.join(RES, f)), m) for m, f in MODELS]
fig, axs = plt.subplots(1, 2, figsize=(7.2, 5.0), sharey=True)
y = np.arange(len(rows))[::-1]
from matplotlib.lines import Line2D
for ax, (v, title, c, L) in zip(axs, [("ext__medical_aid1_per100k", "Medical aid type 1", "#7d3c98", "A"),
                                       ("current_smoking_rate", "Current smoking", "#d35400", "B")]):
    est = np.array([r[1][v][:3] for r in rows]); cred = [r[1][v][3] for r in rows]
    ax.grid(axis="x", color="#dddddd", lw=0.5); ax.set_axisbelow(True)
    ax.hlines(y, est[:, 1], est[:, 2], color=c, lw=1.6)
    ax.scatter(est[:, 0], y, s=30, color=[c if k else "white" for k in cred], edgecolor=c, linewidths=1.2, zorder=3)
    ax.axvline(1, color="black", lw=0.8, ls="--")
    ax.set_xlim(0.95, 1.21); ax.set_xticks([0.95, 1.0, 1.05, 1.1, 1.15, 1.2]); ax.set_xticklabels(["", "1.00", "", "1.10", "", "1.20"])
    for yy, (e, lo, h) in zip(y, est):
        ax.text(1.03, yy, f"{e:.3f} ({lo:.3f}\u2013{h:.3f})", va="center", ha="left", fontsize=7, transform=ax.get_yaxis_transform(), clip_on=False)
    ax.set_xlabel("Rate ratio per SD (95% CrI)", fontsize=9); ax.tick_params(labelsize=8)
axs[0].set_yticks(y); axs[0].set_yticklabels([r[0] for r in rows], fontsize=8)
fig.legend(handles=[Line2D([], [], marker="o", ls="", color="#555555", markerfacecolor="#555555", label="Credible (95% CrI excludes 1)"),
                    Line2D([], [], marker="o", ls="", color="#555555", markerfacecolor="white", label="Not credible")],
           loc="lower center", ncol=2, frameon=False, fontsize=8)
fig.subplots_adjust(left=0.29, right=0.83, wspace=0.80, top=0.85, bottom=0.17)
for ax, L in zip(axs, "AB"):
    bb = ax.get_position(); fig.text(0.01 if L == "A" else bb.x0, 0.99, L, fontsize=LETTER, fontweight="bold", va="top", ha="left")
for ext, kw in (("tiff", dict(dpi=600, pil_kwargs={"compression": "tiff_lzw"})), ("png", dict(dpi=300))):
    fig.savefig(f"{OUT}/Figure2.{ext}", facecolor="white", **kw)
plt.close(fig)
print("ok", {m: {k: v for k, v in r.items()} for m, r in rows[:2]})

from PIL import Image
for n in ("Figure1", "Figure2"):
    im = Image.open(f"{OUT}/{n}.tiff"); im.convert("RGB").save(f"{OUT}/{n}.tiff", compression="tiff_lzw", dpi=(600, 600))
