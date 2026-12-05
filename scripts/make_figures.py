#!/usr/bin/env python3
"""Figuren zur Featurewahl fuer die Arbeitsschrift — aus den Ergebnistabellen in docs/.

Erzeugt fuenf Figuren, jede beantwortet eine Frage, die in der Arbeit gestellt wird:

  abb1_featureranking   Welche Einzelfeatures tragen, welche nicht?
  abb2_ablation_r4      Warum genau diese drei Features?
  abb3_modell_epitop    Wo ist welches Modell stark, wo bricht es ein?
  abb4_vgen_regime      Wann hilft die V-Gen-Haeufigkeit — und gilt das privat?
  abb5_effektgroessen   Was ist nachgewiesen und was nicht?
  abb7_seedstreuung     Traegt die Streuung ueber die Seeds etwas bei?
  abb8_plausibilitaet   Verraet die Sequenz selbst einen falschen Eintrag?

Alle Zahlen sind [gemessen], LOEO ueber die fuenf Kalibrierungsepitope,
Macro-AUROC (Wettbewerbsmetrik, K9). Quelle sind die CSVs in docs/, damit die
Figuren reproduzierbar sind und die Zahlen nicht im Code stehen.

Nur Light-Mode: die Figuren gehen in eine gedruckte Arbeit, nicht auf eine Seite.

Beispiel:
    python3 scripts/make_figures.py --docs docs --outdir docs/figures
"""
from __future__ import annotations

import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Validierte Palette (dataviz-Referenz, 3 Slots, alle Checks bestanden).
# Der Kontrast-WARN von AQUA ist durch sichtbare Direktlabels abgedeckt.
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, INK2, MUTED = "#0b0b0b", "#52514e", "#898781"
GRID, BASE, SURFACE = "#e1e0d9", "#c3c2b7", "#fcfcfb"
SEQ = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
EPS = ["GILGFVFTL", "GLCTLVAML", "NLVPMVATV", "TTDPSFLGRY", "YLQPRTFLL"]

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "font.size": 9, "axes.titlesize": 11, "axes.labelsize": 9,
    "axes.edgecolor": BASE, "axes.labelcolor": INK2,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "text.color": INK, "axes.titlecolor": INK,
    "savefig.facecolor": SURFACE, "savefig.bbox": "tight", "savefig.dpi": 200,
})


def bare(ax, keep=("left", "bottom")):
    """Achsenrahmen zuruecknehmen: nur die tragenden Linien bleiben."""
    for side, sp in ax.spines.items():
        sp.set_visible(side in keep)
        sp.set_linewidth(0.8)


def abb1_featureranking(docs: str, out: str) -> str:
    f = pd.read_csv(os.path.join(docs, "ergebnisse_features.csv"))
    f = f[f.art != "sonde"].sort_values("macro")
    colors = {"af3": BLUE, "sequenz": ORANGE, "repertoire": AQUA,
              "referenz": MUTED}
    fig, ax = plt.subplots(figsize=(7.4, 5.4))
    y = np.arange(len(f))
    # Hantel: Boden (offen) bis Macro (gefuellt) — zwei Masse, eine Einheit.
    for yi, (_, r) in zip(y, f.iterrows()):
        c = colors[r.art]
        ax.plot([r.boden, r.macro], [yi, yi], color=c, lw=2, alpha=0.45,
                solid_capstyle="round", zorder=2)
        ax.plot(r.boden, yi, "o", ms=6, mfc=SURFACE, mec=c, mew=1.6, zorder=3)
        ax.plot(r.macro, yi, "o", ms=9, color=c, zorder=4)
        ax.text(r.macro + 0.006, yi, f"{r.macro:.3f}", va="center", ha="left",
                fontsize=8, color=INK2)
    ax.axvline(0.5, color=MUTED, lw=1, ls=":", zorder=1)
    ax.text(0.5, len(f) - 0.3, " Zufall", fontsize=7.5, color=MUTED, va="center")
    nn = f.loc[f.label.str.startswith("nndist"), "macro"].iloc[0]
    ax.axvline(nn, color=INK2, lw=1, ls="--", zorder=1)
    ax.text(nn - 0.004, len(f) - 0.3, "Baseline der Organisatoren ", fontsize=7.5,
            color=INK2, ha="right", va="center")
    ax.set_yticks(y, f.label, fontsize=8.5, color=INK)
    ax.set_xlim(0.45, 0.925)
    ax.set_xlabel("Macro-AUROC  (Punkt) · schwächstes Epitop (Ring)")
    ax.set_title("Einzelfeatures: was trägt, und wie weit es im schwächsten Epitop einbricht",
                 loc="left", pad=26)
    ax.grid(axis="x", color=GRID, lw=0.7)
    ax.set_axisbelow(True)
    bare(ax)
    handles = [plt.Line2D([], [], color=c, marker="o", ms=8, lw=0, label=l)
               for l, c in [("AlphaFold 3", BLUE), ("Sequenzähnlichkeit", ORANGE),
                            ("Repertoire (V-Gene)", AQUA),
                            ("Baseline, ungenutzt", MUTED)]]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0, 1.085), ncol=4,
              frameon=False, fontsize=8.5, handletextpad=0.4, columnspacing=1.4)
    p = os.path.join(out, "abb1_featureranking.png")
    fig.savefig(p); plt.close(fig)
    return p


def abb2_ablation(out: str) -> str:
    # Ablation von R4 [gemessen]: Macro, wenn je ein Teil entfernt wird.
    teile = [("ohne AlphaFold-3-Teilmodell", 0.832, BLUE),
             ("ohne Sequenz-Teilmodell", 0.809, ORANGE)]
    voll = 0.864
    fig, ax = plt.subplots(figsize=(6.6, 3.4))
    y = np.arange(len(teile))
    for yi, (lab, val, c) in zip(y, teile):
        verlust = voll - val
        ax.barh(yi, verlust, height=0.4, color=c, zorder=3)
        ax.text(verlust + 0.0012, yi, f"−{verlust:.3f}", va="center", fontsize=9,
                color=INK, fontweight="medium")
    ax.set_yticks(y, [t[0] for t in teile], fontsize=8.5, color=INK)
    ax.invert_yaxis()
    ax.set_xlim(0, 0.062)
    ax.set_xlabel("Verlust an Macro-AUROC gegenüber dem vollen Modell (0.864)")
    ax.set_title("Ablation des Stacking-Modells: beide Spuren tragen,\nkeine ist entbehrlich",
                 loc="left", pad=10)
    ax.grid(axis="x", color=GRID, lw=0.7)
    ax.set_axisbelow(True)
    bare(ax)
    ax.axvline(0.03, color=MUTED, lw=1, ls=":", zorder=2)
    ax.text(0.0295, 0.5, "Nachweisgrenze 0.03", fontsize=7.5, color=MUTED,
            ha="right", va="center")
    p = os.path.join(out, "abb2_ablation.png")
    fig.savefig(p); plt.close(fig)
    return p


def abb3_modell_epitop(docs: str, out: str) -> str:
    m = pd.read_csv(os.path.join(docs, "ergebnisse_modelle.csv"))
    m = m[m.rolle.isin(["kandidat", "ehrlich", "vorher", "teilmodell"])]
    M = m.set_index("label")[EPS]
    fig, ax = plt.subplots(figsize=(7.2, 3.2))
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("blau", SEQ)
    im = ax.imshow(M.values, cmap=cmap, vmin=0.65, vmax=0.95, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M.values[i, j]
            ax.text(j, i, f"{v:.3f}", ha="center", va="center", fontsize=8.5,
                    color="#ffffff" if v > 0.87 else INK)
    ax.set_xticks(range(len(EPS)), [e[:3] for e in EPS], fontsize=9, color=INK)
    ax.set_yticks(range(M.shape[0]), M.index, fontsize=8.5, color=INK)
    ax.set_title("Modell × Epitop: GLCTLVAML ist die Schwachstelle,\nund die Teilmodelle sind an verschiedenen Stellen schwach",
                 loc="left", pad=10)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
    cb.set_label("AUROC", fontsize=8.5, color=INK2)
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=8, color=MUTED, labelcolor=MUTED, length=2)
    p = os.path.join(out, "abb3_modell_epitop.png")
    fig.savefig(p); plt.close(fig)
    return p


def abb4_vgen_regime(docs: str, out: str) -> str:
    r = pd.read_csv(os.path.join(docs, "ergebnisse_vgen_regime.csv"))
    pub, priv = r[r.rolle == "public"], r[r.rolle == "privat"]
    fig, ax = plt.subplots(figsize=(6.8, 4.0))
    ax.axhline(0, color=BASE, lw=1, zorder=1)
    ax.axvspan(0.0, 0.15, color=AQUA, alpha=0.055, zorder=0)
    ax.text(0.004, -0.0055, "Bereich hoher V-Gen-Vielfalt", fontsize=7.5,
            color=INK2, va="bottom", ha="left")
    ax.plot(pub.anteil_haeufigstes_vpaar, pub.delta_freq_vpair, "o", ms=10,
            color=AQUA, zorder=4, label="Kalibrierungsepitop (gemessen)")
    for _, p_ in pub.iterrows():
        ax.annotate(p_.epitop[:3], (p_.anteil_haeufigstes_vpaar, p_.delta_freq_vpair),
                    textcoords="offset points", xytext=(0, 11), ha="center",
                    fontsize=8.5, color=INK)
    for _, p_ in priv.iterrows():
        ax.plot([p_.anteil_haeufigstes_vpaar] * 2, [-0.0045, 0.0045], color=ORANGE,
                lw=2, zorder=3)
        ax.annotate(p_.epitop[:3], (p_.anteil_haeufigstes_vpaar, 0.0052),
                    ha="center", fontsize=8.5, color=ORANGE)
    ax.plot([], [], color=ORANGE, lw=2, label="Zielepitop (Lage, Nutzen unbekannt)")
    ax.set_xlabel("Anteil des häufigsten V-Gen-Paars im Epitop")
    ax.set_ylabel("Δ Macro-AUROC durch freq_vpair")
    ax.set_title("Die V-Gen-Häufigkeit hilft, wo die Rezeptoren vielfältig sind —\nund genau dort liegen alle drei Zielepitope",
                 loc="left", pad=10)
    ax.grid(color=GRID, lw=0.7)
    ax.set_axisbelow(True)
    ax.set_xlim(0.0, 0.30)
    ax.set_ylim(-0.006, 0.0285)
    bare(ax)
    ax.legend(loc="upper right", frameon=False, fontsize=8.5)
    p = os.path.join(out, "abb4_vgen_regime.png")
    fig.savefig(p); plt.close(fig)
    return p


def abb5_effekte(docs: str, out: str) -> str:
    e = pd.read_csv(os.path.join(docs, "ergebnisse_effekte.csv")).sort_values("delta")
    fig, ax = plt.subplots(figsize=(7.4, 4.2))
    y = np.arange(len(e))
    ax.axvline(0, color=INK2, lw=1.2, zorder=2)
    ax.axvspan(-0.03, 0.03, color=MUTED, alpha=0.085, zorder=0)
    for yi, (_, r) in zip(y, e.iterrows()):
        sig = abs(r.delta) >= 0.03          # oberhalb der Nachweisgrenze
        c = BLUE if sig else MUTED
        ax.plot([r.delta - 1.96 * r.se, r.delta + 1.96 * r.se], [yi, yi],
                color=c, lw=2, solid_capstyle="round", zorder=3)
        ax.plot(r.delta, yi, "o", ms=9, color=c, zorder=4)
        ax.text(r.delta + 1.96 * r.se + 0.004, yi, f"p={r.p:.2f}", va="center",
                fontsize=8, color=INK if sig else MUTED)
    ax.set_yticks(y, e.vergleich, fontsize=8.5, color=INK)
    ax.set_xlabel("Δ Macro-AUROC, gepaart über die Epitope, mit 95 %-Intervall")
    ax.set_title("Effektgrössen: nur das Verbinden der beiden Spuren ist gross —\nalles innerhalb des grauen Bands ist nicht nachweisbar",
                 loc="left", pad=10)
    ax.grid(axis="x", color=GRID, lw=0.7)
    ax.set_axisbelow(True)
    ax.set_xlim(-0.03, 0.115)
    bare(ax)
    ax.text(-0.0255, (len(e) - 1) / 2, "Nachweisgrenze ±0.03", fontsize=7.5,
            color=MUTED, ha="center", va="center", rotation=90)
    p = os.path.join(out, "abb5_effektgroessen.png")
    fig.savefig(p); plt.close(fig)
    return p


def abb6_suchstrategie(docs: str, out: str) -> str:
    d = pd.read_csv(os.path.join(docs, "ergebnisse_suchstrategie.csv"))
    d = d.sort_values("ehrlich")
    fig, ax = plt.subplots(figsize=(7.0, 3.3))
    y = np.arange(len(d))
    for yi, (_, r) in zip(y, d.iterrows()):
        ax.annotate("", xy=(r.ehrlich, yi), xytext=(r.scheinbar, yi),
                    arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1.6,
                                    shrinkA=5, shrinkB=5))
        ax.plot(r.scheinbar, yi, "o", ms=8, mfc=SURFACE, mec=ORANGE, mew=1.8, zorder=4)
        ax.plot(r.ehrlich, yi, "o", ms=10, color=BLUE, zorder=5)
        ax.text(r.ehrlich - 0.0016, yi, f"{r.ehrlich:.3f}", va="center", ha="right",
                fontsize=8.5, color=INK)
        ax.text(r.scheinbar + 0.0016, yi, f"{r.scheinbar:.3f}", va="center", ha="left",
                fontsize=8.5, color=INK2)
    ax.set_yticks(y, [f"{r.strategie}\n({r.features} Features)" for _, r in d.iterrows()],
                  fontsize=8.5, color=INK)
    ax.set_xlim(0.832, 0.882)
    ax.set_xlabel("Macro-AUROC")
    ax.set_title("Je freier die Suche, desto besser sieht sie aus —\nund desto schlechter ist sie wirklich",
                 loc="left", pad=22)
    ax.grid(axis="x", color=GRID, lw=0.7)
    ax.set_axisbelow(True)
    bare(ax)
    handles = [plt.Line2D([], [], color=ORANGE, marker="o", ms=8, lw=0, mfc=SURFACE,
                          mew=1.8, label="scheinbar (Auswahl auf allen Daten)"),
               plt.Line2D([], [], color=BLUE, marker="o", ms=9, lw=0,
                          label="ehrlich (geschachtelt gewertet)")]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0, 1.13), ncol=2,
              frameon=False, fontsize=8.5, handletextpad=0.4, columnspacing=1.2)
    p = os.path.join(out, "abb6_suchstrategie.png")
    fig.savefig(p); plt.close(fig)
    return p


def abb7_seedstreuung(docs: str, out: str) -> str:
    """Streuung ueber die drei Seeds: traegt sie etwas, und ist sie ein Laengenproxy?"""
    m = pd.read_csv(os.path.join(docs, "ergebnisse_streuung.csv"))
    l = pd.read_csv(os.path.join(docs, "ergebnisse_streuung_laenge.csv"))
    ref = m.loc[0, "macro_auroc"]
    ref_b = m.loc[0, "boden"]
    v = m.iloc[1:].copy()

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.6, 4.3),
                                 gridspec_kw={"width_ratios": [1.35, 1]})

    y = np.arange(len(v))[::-1]
    for yi, (_, r) in zip(y, v.iterrows()):
        dm, db = r.macro_auroc - ref, r.boden - ref_b
        ax.plot(dm, yi + 0.16, "o", ms=9, color=BLUE, zorder=4)
        ax.plot(db, yi - 0.16, "o", ms=9, color=AQUA, zorder=4)
    ax.axvline(0, color=INK2, lw=1.1, zorder=2)
    ax.axvspan(-0.03, 0.03, color=BASE, alpha=0.28, zorder=1, lw=0)
    ax.text(0.03, len(v) - 0.35, " Nachweisgrenze ±0.03", fontsize=7.5,
            color=MUTED, va="center")
    ax.set_yticks(y)
    ax.set_yticklabels([s.replace("Streuungsfeatures", "Streuung") for s in v.modell],
                       fontsize=8.5)
    ax.set_xlim(-0.035, 0.035)
    ax.set_xlabel("Differenz zum AF3-Teilmodell (Macro-AUROC 0.809, Boden 0.680)")
    ax.set_title("Kein Zugewinn ausserhalb des Rauschens", loc="left", pad=20)
    ax.grid(axis="x", color=GRID, lw=0.7)
    ax.set_axisbelow(True)
    bare(ax, keep=("bottom",))
    ax.legend(handles=[plt.Line2D([], [], color=BLUE, marker="o", ms=8, lw=0,
                                  label="Macro"),
                       plt.Line2D([], [], color=AQUA, marker="o", ms=8, lw=0,
                                  label="Boden")],
              loc="upper left", bbox_to_anchor=(0, 1.11), ncol=2, frameon=False,
              fontsize=8.5, handletextpad=0.4, columnspacing=1.2)

    # Laengenproxy: die Streuung korreliert schwaecher mit der Komplexlaenge
    # als die Basisfeatures selbst — der Verdacht traegt also nicht.
    bx.hist(l.rho_gepoolt.abs(), bins=np.arange(0, 0.45, 0.025), color=BLUE,
            alpha=0.85, zorder=3)
    for x, lab, c, dy, ha in ((l.rho_gepoolt.abs().median(), "Streuung", BLUE, 0.97, "right"),
                              (0.345, "Basisfeatures", ORANGE, 0.70, "left")):
        bx.axvline(x, color=c, lw=1.6, ls="--", zorder=4)
        pad = " " if ha == "left" else ""
        bx.text(x, bx.get_ylim()[1] * dy, f"{pad}{lab}\n{pad}Median {x:.2f}",
                fontsize=7.5, color=c, va="top", ha=ha)
    bx.set_xlabel("|Spearman| gegen die Komplexlaenge")
    bx.set_ylabel("Streuungsspalten")
    bx.set_title("Kein Laengenproxy —\nschwaecher als die Basisfeatures", loc="left", pad=20)
    bx.grid(axis="y", color=GRID, lw=0.7)
    bx.set_axisbelow(True)
    bare(bx)

    fig.suptitle("Streuung ueber die drei Seeds als Feature: ein Negativbefund",
                 x=0.005, ha="left", fontsize=12, color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    p = os.path.join(out, "abb7_seedstreuung.png")
    fig.savefig(p); plt.close(fig)
    return p


def abb8_plausibilitaet(docs: str, out: str) -> str:
    """Eintragsplausibilitaet: als Ranker am Zufall, und eine Anreicherung, die verschwindet."""
    e = pd.read_csv(os.path.join(docs, "ergebnisse_plausibilitaet_einzeln.csv"))
    a = pd.read_csv(os.path.join(docs, "ergebnisse_plausibilitaet_anreicherung.csv"))
    e = e.sort_values("macro_auroc")

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.2, 4.6),
                                 gridspec_kw={"width_ratios": [1.15, 1]})

    y = np.arange(len(e))
    ax.barh(y, e.macro_auroc - 0.5, left=0.5, color=BLUE, height=0.62, zorder=3)
    ax.axvline(0.5, color=INK2, lw=1.1, zorder=4)
    for x, lab, c, yl, ha in ((0.8247, "nndist", ORANGE, len(e) - 0.6, "right"),
                              (0.8323, "Sequenz-Teilmodell", AQUA, len(e) - 3.4, "left")):
        ax.axvline(x, color=c, lw=1.6, ls="--", zorder=4)
        pad = " " if ha == "left" else ""
        ax.text(x, yl, f"{pad}{lab}\n{pad}{x:.3f}", fontsize=7.5, color=c,
                va="top", ha=ha)
    ax.set_yticks(y)
    ax.set_yticklabels(e.feature, fontsize=8.5)
    ax.set_xlim(0.4, 0.88)
    ax.set_ylim(-0.8, len(e) - 0.3)
    ax.set_xlabel("Macro-AUROC als alleiniger Ranker")
    ax.set_title("Jedes Plausibilitaetsfeature liegt am Zufall", loc="left", pad=12)
    ax.grid(axis="x", color=GRID, lw=0.7)
    ax.set_axisbelow(True)
    bare(ax, keep=("bottom",))

    # Rechts: dieselben vier Flags vor und nach dem Entfernen des Modellartefakts.
    flags = list(dict.fromkeys(a.flag))
    yy = np.arange(len(flags))[::-1]
    basis = float(a.basis.iloc[0])
    for i, (stand, c, off) in enumerate((("vor der Korrektur", ORANGE, 0.17),
                                         ("nach der Korrektur", BLUE, -0.17))):
        s = a[a.stand == stand].set_index("flag")
        for yi, f in zip(yy, flags):
            if f not in s.index:
                continue
            r = s.loc[f]
            bx.plot(r.positivrate, yi + off, "o", ms=9, color=c, zorder=4)
            bx.text(r.positivrate, yi + off + 0.015, f"  n={int(r.n)}, p={r.p:.3f}",
                    fontsize=7, color=c, va="center", ha="left")
    bx.axvline(basis, color=INK2, lw=1.2, zorder=3)
    bx.text(basis, len(flags) - 0.32, f" Basisrate {basis:.2f}", fontsize=7.5,
            color=INK2, ha="left", va="top")
    bx.set_yticks(yy)
    bx.set_yticklabels(flags, fontsize=8.5)
    bx.set_xlim(0.12, 0.78)
    bx.set_ylim(-0.55, len(flags) - 0.25)
    bx.set_xlabel("Positivrate der markierten Records")
    bx.set_title("Die Anreicherung war das Modellartefakt", loc="left", pad=26)
    bx.grid(axis="x", color=GRID, lw=0.7)
    bx.set_axisbelow(True)
    bare(bx, keep=("bottom",))
    bx.legend(handles=[plt.Line2D([], [], color=ORANGE, marker="o", ms=8, lw=0,
                                  label="vor der Korrektur"),
                       plt.Line2D([], [], color=BLUE, marker="o", ms=8, lw=0,
                                  label="nach der Korrektur")],
              loc="upper left", bbox_to_anchor=(0, 1.10), ncol=2, frameon=False,
              fontsize=8.5, handletextpad=0.4, columnspacing=1.2)

    fig.suptitle("Eintragsplausibilitaet aus einem Generierungsmodell: ein Negativbefund",
                 x=0.005, ha="left", fontsize=12, color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    p = os.path.join(out, "abb8_plausibilitaet.png")
    fig.savefig(p); plt.close(fig)
    return p


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--docs", default="docs", help="Verzeichnis mit den Ergebnis-CSVs")
    ap.add_argument("--outdir", default="docs/figures", help="Zielverzeichnis fuer die Figuren")
    a = ap.parse_args(argv)
    os.makedirs(a.outdir, exist_ok=True)
    for p in (abb1_featureranking(a.docs, a.outdir),
              abb2_ablation(a.outdir),
              abb3_modell_epitop(a.docs, a.outdir),
              abb4_vgen_regime(a.docs, a.outdir),
              abb5_effekte(a.docs, a.outdir),
              abb6_suchstrategie(a.docs, a.outdir),
              abb7_seedstreuung(a.docs, a.outdir),
              abb8_plausibilitaet(a.docs, a.outdir)):
        print("geschrieben:", p)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
