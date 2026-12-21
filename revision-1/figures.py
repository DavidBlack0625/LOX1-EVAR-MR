#!/usr/bin/env python3
"""Generate the four v11 journal figures from the audited processed CSVs.

Run from any directory:
    python3 figures.py

Inputs are resolved relative to this script. The four TIFFs are written next
 to this script. No Word files are modified.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator, FuncFormatter
import numpy as np
from PIL import Image
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
PROC = HERE / "v11_data" / "processed"
OUT = HERE

# Journal-oriented defaults: Arial, >=10 pt after placement, no top/right spines.
plt.rcParams.update({
    "font.family": "Liberation Sans",
    "font.size": 10,
    "axes.labelsize": 10,
    "axes.titlesize": 10,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "legend.fontsize": 10,
    "axes.linewidth": 0.7,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.facecolor": "white",
    "figure.facecolor": "white",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

RED = "#C43C39"       # primary FinnGen
BLUE = "#0072B2"      # AAAgen / external outcome
GRAY = "#626973"      # secondary or descriptive analyses; print-safe contrast
DARK = "#222222"
LIGHT_GRAY = "#D9D9D9"


def read_csv(name: str) -> list[dict[str, str]]:
    # Prefer version-neutral filenames, while retaining compatibility with the
    # processed directory before the package-wide rename.
    aliases = {
        "OLR1_31_official_instrument_audit.csv": "OLR1_31_official_instrument_audit_v7.csv",
        "variants24_correlated_comparison_set.csv": "v6_wald24_comparison_set.csv",
    }
    neutral = PROC / name
    legacy = PROC / aliases.get(name, name)
    path = neutral if neutral.exists() else legacy
    with open(path, newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def save_tiff(fig, name: str) -> None:
    """Write RGB, 300 dpi, LZW-compressed TIFF with explicit print dimensions."""
    path = OUT / name
    fig.savefig(path, dpi=300, format="tiff", pil_kwargs={
        "compression": "tiff_lzw",
        "dpi": (300, 300),
    })
    plt.close(fig)
    # Matplotlib's TIFF backend writes RGBA by default. Flatten onto white and
    # store true RGB, as requested for print production.
    with Image.open(path) as image:
        rgb = image.convert("RGB")
        rgb.save(path, format="tiff", compression="tiff_lzw", dpi=(300, 300))
    print(f"Wrote {path}")


def pooled_row(summary: list[dict[str, str]], outcome: str, analysis: str,
               method: str) -> dict[str, str]:
    matches = [r for r in summary if r["outcome"] == outcome
               and r["analysis"] == analysis and r["method"] == method]
    if len(matches) != 1:
        raise ValueError(f"Expected one summary row for {outcome}/{analysis}/{method}; got {len(matches)}")
    return matches[0]


def p_text(p: float) -> str:
    return f"{p:.3f}"


# ---------------------------------------------------------------------------
# Inputs and invariant checks
# ---------------------------------------------------------------------------
instrument_rows = read_csv("OLR1_31_official_instrument_audit.csv")
instrument = {r["snp"]: r for r in instrument_rows}
fin_rows = read_csv("finngen_R12_OLR1_31_harmonised.csv")
fin = {r["snp"]: r for r in fin_rows if r["status"] == "included"}
summary = read_csv("v11_MR_summary.csv")
ld_rows = read_csv("v11_LD_threshold_sensitivity.csv")
ld_signed_rows = read_csv("LD_signed_r_31_EUR.csv")
ld_signed = {r["SNP"]: r for r in ld_signed_rows}
comparison_rows = read_csv("variants24_correlated_comparison_set.csv")
comparison_set = {r["snp"] for r in comparison_rows}
PRIMARY = ["rs11053653", "rs11053632", "rs7313061", "rs2896042", "rs7315597"]
ALL31 = [r["snp"] for r in instrument_rows]
NEW7 = [s for s in ALL31 if s not in comparison_set]
OTHER20 = [s for s in ALL31 if s in comparison_set and s not in PRIMARY]
ADDITIONAL_NONPRIMARY = [s for s in NEW7 if s not in PRIMARY]

assert len(instrument) == len(ALL31) == 31
assert len(fin) == 31 and set(fin) == set(ALL31)
assert len(PRIMARY) == 5 and len(OTHER20) == 20 and len(ADDITIONAL_NONPRIMARY) == 6
assert set(PRIMARY).isdisjoint(OTHER20)
assert set(PRIMARY).isdisjoint(ADDITIONAL_NONPRIMARY)
assert set(OTHER20).isdisjoint(ADDITIONAL_NONPRIMARY)
assert set(PRIMARY) | set(OTHER20) | set(ADDITIONAL_NONPRIMARY) == set(ALL31)

fin_primary = pooled_row(summary, "finngen", "primary_GIVW", "GIVW")
aaa_primary = pooled_row(summary, "aaagen", "primary_GIVW", "GIVW")
SLOPE = float(fin_primary["beta"])
assert math.isclose(SLOPE, 0.09322578513801649, rel_tol=0, abs_tol=1e-14)
assert math.isclose(float(fin_primary["OR"]), 1.0977095537932644, rel_tol=0, abs_tol=1e-14)
assert math.isclose(float(aaa_primary["OR"]), 1.0255920135332035, rel_tol=0, abs_tol=1e-14)

# ---------------------------------------------------------------------------
# Figure 1. Signed LD among the five primary representatives.
# ---------------------------------------------------------------------------
ld_order = PRIMARY[:]
R5 = np.array([[float(ld_signed[a][b]) for b in ld_order] for a in ld_order])
assert R5.shape == (5, 5) and np.allclose(R5, R5.T)
off_diagonal = R5[~np.eye(5, dtype=bool)]
max_abs_r = float(np.max(np.abs(off_diagonal)))

fig, ax = plt.subplots(figsize=(6.8, 6.2))
fig.subplots_adjust(left=0.20, right=0.88, bottom=0.21, top=0.90)
image = ax.imshow(R5, cmap="RdBu_r", vmin=-1, vmax=1, aspect="equal")
ax.set_xticks(range(5), ld_order, rotation=35, ha="right", rotation_mode="anchor")
ax.set_yticks(range(5), ld_order)
ax.tick_params(length=0, labelsize=10)
ax.set_xticks(np.arange(-0.5, 5, 1), minor=True)
ax.set_yticks(np.arange(-0.5, 5, 1), minor=True)
ax.grid(which="minor", color="white", linewidth=1.2)
ax.tick_params(which="minor", bottom=False, left=False)
for i in range(5):
    for j in range(5):
        value = R5[i, j]
        ax.text(j, i, f"{value:.3f}", ha="center", va="center",
                fontsize=10, fontweight="bold" if i == j else "normal",
                color="white" if abs(value) >= 0.60 else DARK)
for spine in ax.spines.values():
    spine.set_visible(False)
ax.set_title(f"Maximum off-diagonal |r| = {max_abs_r:.3f}; r² = {max_abs_r**2:.3f}",
             fontsize=10, pad=10)
cbar = fig.colorbar(image, ax=ax, fraction=0.046, pad=0.04,
                    ticks=[-1, -0.5, 0, 0.5, 1])
cbar.ax.tick_params(labelsize=10, length=2)
cbar.set_label("Signed pairwise correlation (r)", fontsize=10)
cbar.outline.set_linewidth(0.6)
save_tiff(fig, "Figure_1_LD_heatmap.tiff")

# ---------------------------------------------------------------------------
# Supplemental Figure 2. All 31 FinnGen variants; three strata; GIVW slope.
# ---------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(7.0, 7.5))
fig.subplots_adjust(left=0.12, right=0.97, bottom=0.28, top=0.95)

groups = [
    (PRIMARY, "o", RED, "Five primary representatives (n=5)"),
    (OTHER20, "s", GRAY, "Other comparison-set variants (n=20)"),
    (ADDITIONAL_NONPRIMARY, "^", BLUE, "Additional non-primary palindromic variants (n=6)"),
]
for names, marker, color, _label in [groups[2], groups[1], groups[0]]:
    x = np.array([float(instrument[s]["beta_per_allele"]) for s in names])
    y = np.array([float(fin[s]["beta_EA"]) for s in names])
    se = np.array([float(fin[s]["se_EA"]) for s in names])
    ax.errorbar(x, y, yerr=1.96 * se, fmt=marker, color=color,
                markersize=5.2 if marker == "o" else 4.6,
                markerfacecolor=color, markeredgecolor="white",
                markeredgewidth=0.35, ecolor=color, elinewidth=0.65,
                capsize=1.7, capthick=0.65, alpha=0.90, zorder=3)

# GIVW slope is per one-unit increase in OLR1 expression, through the origin.
x_line = np.linspace(-0.49, 0.065, 200)
ax.plot(x_line, SLOPE * x_line, color=DARK, linewidth=1.35,
        label=f"Primary GIVW; slope = {SLOPE:.3f}\nper one-unit increase in genetically predicted OLR1 expression\non the reconstructed eQTLGen normalized expression scale", zorder=2)
ax.axhline(0, color="#777777", linewidth=0.6, linestyle="--", zorder=1)
ax.axvline(0, color="#777777", linewidth=0.6, linestyle="--", zorder=1)
ax.set_xlim(-0.50, 0.075)
ax.set_ylim(-0.34, 0.31)
ax.set_xlabel("eQTLGen SNP effect on OLR1 expression (effect-allele units)")
ax.set_ylabel("FinnGen R12 effect on AAA risk (log OR)")
# Only the five primary variants and the rare, widely separated rs185502955
# are named on the full panel. Labels are placed outside the central cluster.
label_positions = {
    "rs11053653": (-0.315, 0.213),
    "rs11053632": (-0.258, -0.088),
    "rs7313061": (-0.215, 0.275),
    "rs2896042": (0.014, 0.255),
    "rs7315597": (-0.101, -0.225),
    "rs185502955": (-0.440, 0.230),
}
for snp, (tx, ty) in label_positions.items():
    x = float(instrument[snp]["beta_per_allele"])
    y = float(fin[snp]["beta_EA"])
    color = RED if snp in PRIMARY else BLUE
    ax.annotate(snp, xy=(x, y), xytext=(tx, ty), textcoords="data",
                fontsize=10, color=color, ha="center", va="center", zorder=6,
                arrowprops={"arrowstyle": "-", "color": color, "lw": 0.55,
                            "shrinkA": 2, "shrinkB": 3},
                bbox={"boxstyle": "round,pad=0.12", "fc": "white",
                      "ec": "none", "alpha": 0.85})

# Show the exact central region enlarged in an inset; all 31 points remain in A.
inset_bounds = (-0.065, 0.014, -0.050, 0.045)
ax.add_patch(Rectangle((inset_bounds[0], inset_bounds[2]),
                       inset_bounds[1] - inset_bounds[0],
                       inset_bounds[3] - inset_bounds[2],
                       fill=False, edgecolor="#555555", linewidth=0.65,
                       linestyle=":", zorder=4))
ins = ax.inset_axes([0.08, 0.05, 0.31, 0.26])
for names, marker, color, _label in [groups[2], groups[1], groups[0]]:
    names_in = [s for s in names if inset_bounds[0] <= float(instrument[s]["beta_per_allele"]) <= inset_bounds[1]]
    x = np.array([float(instrument[s]["beta_per_allele"]) for s in names_in])
    y = np.array([float(fin[s]["beta_EA"]) for s in names_in])
    se = np.array([float(fin[s]["se_EA"]) for s in names_in])
    ins.errorbar(x, y, yerr=1.96 * se, fmt=marker, color=color,
                 markersize=4.0, markerfacecolor=color,
                 markeredgecolor="white", markeredgewidth=0.3,
                 ecolor=color, elinewidth=0.55, capsize=1.4,
                 capthick=0.55, alpha=0.90, zorder=3)
ins.plot(x_line, SLOPE * x_line, color=DARK, linewidth=1.0, zorder=2)
ins.axhline(0, color="#888888", linewidth=0.5, linestyle="--", zorder=1)
ins.axvline(0, color="#888888", linewidth=0.5, linestyle="--", zorder=1)
ins.set_xlim(inset_bounds[0], inset_bounds[1])
ins.set_ylim(inset_bounds[2], inset_bounds[3])
ins.set_xticks([-0.06, -0.04, -0.02, 0.00])
ins.set_yticks([-0.04, -0.02, 0.00, 0.02, 0.04])
ins.tick_params(labelsize=10, length=2, pad=1.5)
ins.set_title("Central variants (expanded)", fontsize=10, pad=6)
for spine in ins.spines.values():
    spine.set_linewidth(0.6)
    spine.set_color("#555555")

legend_handles = [Line2D([0], [0], marker=m, color="none", markerfacecolor=c,
                         markeredgecolor="white", markeredgewidth=0.35,
                         markersize=5.5, label=lab)
                  for _names, m, c, lab in groups]
legend_handles.append(Line2D([0], [0], color=DARK, lw=1.35,
                             label=f"Primary GIVW; slope = {SLOPE:.3f}\nper one-unit increase in genetically predicted OLR1 expression\non the reconstructed eQTLGen normalized expression scale"))
ax.legend(handles=legend_handles, loc="upper center", bbox_to_anchor=(0.5,-0.16), frameon=False,
          framealpha=0.95, edgecolor="#DDDDDD", borderpad=0.6,
          labelspacing=0.45, handlelength=1.8)
save_tiff(fig, "Supplemental_Figure_2_scatter_plot.tiff")

# ---------------------------------------------------------------------------
# Figure 2. Primary GIVW analyses and prespecified/comparative rows.
# ---------------------------------------------------------------------------
fin_ivw = pooled_row(summary, "finngen", "primary_conventional_IVW", "IVW")
fin_exclude = pooled_row(summary, "finngen", "exclude_lowfreq_rs11053632_GIVW", "GIVW")
fin_joint = pooled_row(summary, "finngen", "exclude_lowfreq_and_palindrome_GIVW", "GIVW")
aaa_joint = pooled_row(summary, "aaagen", "exclude_lowfreq_and_palindrome_GIVW", "GIVW")
zero_ld = next((r for r in summary if r["outcome"] == "finngen"
                and r["method"] == "GIVW"
                and r["analysis"] in {"GIVW_zero_LD_rs11053632",
                                      "zero_LD_rs11053632_GIVW",
                                      "LD_rs11053632_set_zero_GIVW"}), None)
if zero_ld is None:
    raise ValueError("Missing zero-LD sensitivity analysis in v11_MR_summary.csv")

forest_rows = [
    ("FinnGen primary GIVW (5 representatives)", fin_primary, RED, "o", True),
    ("FinnGen GIVW, rs11053632 LD set to zero", zero_ld, GRAY, "o", False),
    ("FinnGen GIVW, excluding rs11053632 (4 variants)", fin_exclude, GRAY, "o", False),
    ("FinnGen GIVW, jointly excluding rs11053653/rs11053632", fin_joint, GRAY, "o", False),
    ("FinnGen IVW sensitivity (5 representatives)", fin_ivw, GRAY, "s", False),
    ("AAAgen external-outcome GIVW (5 representatives)", aaa_primary, BLUE, "o", False),
    ("AAAgen external-outcome GIVW, joint exclusion", aaa_joint, BLUE, "o", False),
]


def forest(rows,name):
 fig,ax=plt.subplots(figsize=(7,0.76*len(rows)+1.2))
 fig.subplots_adjust(left=.41,right=.672,top=.92,bottom=.14)
 ax.set_xscale('log')
 ax.set_xlim(.25,4)
 ax.axvline(1,ls='--',lw=1,color=GRAY)
 ax.set_ylim(-.5,len(rows)-.5)
 ax.set_yticks([])
 ax.set_xticks([.25,.5,1,2,4],['0.25','0.5','1','2','4'])
 ax.minorticks_off()
 ax.set_xlabel('Odds ratio (log scale)')
 ax.spines['left'].set_visible(False)
 for j,(label,v,c,m,b) in enumerate(rows):
  y=len(rows)-1-j
  o,l,h=map(float,[v['OR'],v['CI_low'],v['CI_high']])
  assert .25<l<h<4
  ax.errorbar(o,y,xerr=[[o-l],[h-o]],fmt=m,color=c,capsize=3)
  for x,t in [(-1.50,label),(1.05,f'{o:.2f} ({l:.2f}–{h:.2f})'),(1.94,p_text(float(v['p'])))]:
   ax.text(x,y,t,transform=ax.get_yaxis_transform(),va='center',ha='right' if x>1.9 else 'left',color=c,weight='bold' if b else 'normal')
 for x,t in [(-1.50,'Analysis'),(1.05,'OR (95% CI)'),(1.94,'P')]:
  ax.text(x,1.03,t,transform=ax.transAxes,weight='bold',ha='right' if x>1.9 else 'left')
 save_tiff(fig,name)
labels=['FinnGen GIVW (primary)','FinnGen GIVW\nZero LD for rs11053632','FinnGen GIVW\nWithout rs11053632','FinnGen GIVW\nJoint exclusion','FinnGen IVW (5 variants)','AAAgen GIVW (5 variants)','AAAgen GIVW\nJoint exclusion']
forest([(z,*r[1:]) for z,r in zip(labels,forest_rows)],'Figure_2_forest_plot.tiff')
loo = [r for r in summary if r["outcome"] == "finngen"
       and r["analysis"].startswith("GIVW_LOO_without_")]
assert len(loo) == 5
loo.sort(key=lambda r: PRIMARY.index(r["analysis"].removeprefix("GIVW_LOO_without_")))
loo_rows = [("Primary GIVW (all 5 variants)", fin_primary, RED, True)]
for r in loo:
    dropped = r["analysis"].removeprefix("GIVW_LOO_without_")
    loo_rows.append((f"Without {dropped}", r, BLUE, False))

forest([(a,b,c,'o',d) for a,b,c,d in loo_rows],'Supplemental_Figure_1_leave_one_out.tiff')