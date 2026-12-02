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
plt.rcParams.update({"font.family": "Arial", "font.size": 9})
LETTER = 48  # one constant for every panel letter (house rule: same size, upper case)

def north(ax, x=0.90, y=0.86):
    ax.annotate("", xy=(x, y + 0.10), xytext=(x, y), xycoords="axes fraction",
                arrowprops=dict(facecolor="black", width=6, headwidth=18, headlength=16))
    ax.text(x, y + 0.115, "N", transform=ax.transAxes, ha="center", va="bottom", fontsize=27, fontweight="bold")

# ---------- Figure 1 ----------
G = gpd.read_file(SHP)
G["sigungu_cd"] = G.sigungu_cd.astype(str).str.replace(r"\.0$", "", regex=True)
R = pd.read_csv(f"{RES}/S6_spatial_RR.csv", dtype={"sigungu_cd": str})
assert len(R) == 229 and R.sigungu_cd.is_unique
M = G.merge(R[["sigungu_cd", "RR", "class"]], on="sigungu_cd", how="left", validate="one_to_one")
assert M.RR.notna().all(), "district without RR"
fig, axs = plt.subplots(1, 2, figsize=(7.2, 4.4))
norm = TwoSlopeNorm(vmin=float(M.RR.min()), vcenter=1.0, vmax=float(M.RR.max()))
M.plot(column="RR", cmap="RdBu_r", norm=norm, ax=axs[0], linewidth=0.1, edgecolor="#555555")
sm = plt.cm.ScalarMappable(cmap="RdBu_r", norm=norm); sm.set_array([])
cb = fig.colorbar(sm, ax=axs[0], fraction=0.035, pad=0.01); cb.set_label("Posterior relative risk")
col = {"hotspot": "#c0392b", "coldspot": "#2471a3", "neutral": "#e5e5e5"}
M.plot(color=M["class"].map(col), ax=axs[1], linewidth=0.1, edgecolor="#555555")
n = M["class"].value_counts()
axs[1].legend(handles=[Patch(color=col["hotspot"], label=f"Hotspot (n = {n['hotspot']})"),
                       Patch(color=col["coldspot"], label=f"Coldspot (n = {n['coldspot']})"),
                       Patch(color=col["neutral"], label=f"Neither (n = {n['neutral']})")],
              loc="lower right", frameon=False, fontsize=8)
for ax, L in zip(axs, "AB"):
    ax.set_axis_off(); north(ax, x=0.80, y=0.70)
fig.tight_layout(rect=(0, 0, 1, 0.90))
for ax, L in zip(axs, "AB"):
    bb = ax.get_position(); fig.text(bb.x0, 0.99, L, fontsize=LETTER, fontweight="bold", va="top", ha="left")
for ext, kw in (("tiff", dict(dpi=600, pil_kwargs={"compression": "tiff_lzw"})), ("png", dict(dpi=300))):
    fig.savefig(f"{OUT}/Figure1.{ext}", **kw)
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
          ("+ Graduates, 2015-2020", "S62_table_T7_sedu_2015_2020.csv"),
          ("+ Graduates, excl. Sejong 2013-2014", "S62_table_T7_sedu_excl_sejong1314.csv"),
          ("Older single households, 2015-2024", "S62_table_T8_s2_2015_2024.csv"),
          ("+ General recipients, 2016-2024", "S62_table_T13_general_recipient_2016_2024.csv"),
          ("+ All recipients, 2013-2024", "S62_table_T13_total_recipient_2013_2024.csv"),
          ("Without long-term care hospitals", "S62_table_H1_excl_ltch.csv"),
          ("2011-2020", "S62_table_H2_2011_2020.csv")]
rows = [row(os.path.normpath(os.path.join(RES, f)), m) for m, f in MODELS]
fig, axs = plt.subplots(1, 2, figsize=(7.2, 4.6), sharey=True)
y = np.arange(len(rows))[::-1]
for ax, (v, title, c, L) in zip(axs, [("ext__medical_aid1_per100k", "Medical aid type 1", "#7d3c98", "A"),
                                       ("current_smoking_rate", "Current smoking", "#d35400", "B")]):
    est = np.array([r[1][v][:3] for r in rows]); cred = [r[1][v][3] for r in rows]
    ax.hlines(y, est[:, 1], est[:, 2], color=c, lw=1.6)
    ax.scatter(est[:, 0], y, s=28, color=[c if k else "white" for k in cred], edgecolor=c, zorder=3)
    ax.axvline(1, color="black", lw=0.8, ls="--")
    ax.set_xlabel("Rate ratio per SD (95% CrI)"); ax.set_title(title, fontsize=10)
axs[0].set_yticks(y); axs[0].set_yticklabels([r[0] for r in rows], fontsize=8)
fig.tight_layout(rect=(0, 0, 1, 0.84))
for ax, L in zip(axs, "AB"):
    bb = ax.get_position(); fig.text(0.01 if L == "A" else bb.x0, 0.99, L, fontsize=LETTER, fontweight="bold", va="top", ha="left")
for ext, kw in (("tiff", dict(dpi=600, pil_kwargs={"compression": "tiff_lzw"})), ("png", dict(dpi=300))):
    fig.savefig(f"{OUT}/Figure2.{ext}", **kw)
plt.close(fig)
print("ok", {m: {k: v for k, v in r.items()} for m, r in rows[:2]})
