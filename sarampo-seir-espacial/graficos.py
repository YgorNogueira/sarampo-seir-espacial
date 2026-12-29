"""Figuras do manuscrito. As estatísticas vêm de simular.py, sem valores fixados."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import FuncFormatter
import numpy as np

from modelo import CENARIOS, ROTULOS, N, LADO, suscetiveis

TINTA = "#162F43"
SEC = "#405D6F"
AZUL = "#355F9C"
VERDE = "#00776C"
CORAL = "#BE4726"
CORES = dict(zip(CENARIOS, (AZUL, VERDE, CORAL)))
ESTILOS = dict(zip(CENARIOS, ("--", "-.", "-")))
CINZA = "#D7E1E5"


def decimal(x, n=1):
    return f"{x:.{n}f}".replace(".", ",")


def inteiro(x):
    return f"{int(x):,}".replace(",", ".")


def guardar(fig, pasta, nome):
    fig.savefig(pasta / (nome + ".png"), dpi=360, facecolor="white")
    plt.close(fig)


def base(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=CINZA, lw=.55)
    for lado in ["top", "right", "left"]:
        ax.spines[lado].set_visible(False)
    ax.spines["bottom"].set_color("#96ACB8")
    ax.tick_params(axis="both", length=0, pad=4, colors=SEC)


def mapas(pasta):
    fig = plt.figure(figsize=(6.68, 1.99))
    for j, c in enumerate(CENARIOS):
        ax = fig.add_axes([.015 + j*.335, .021, .3, .84])
        ax.set_aspect("equal")
        ax.set(xlim=(0, LADO), ylim=(LADO, 0))
        ax.axis("off")
        for (l, k), s in np.ndenumerate(suscetiveis(c).reshape(LADO, LADO)):
            fundo = {10: "#E3F1F1", 25: "#AED7D5", 70: "#065E62"}[s]
            ax.add_patch(Rectangle((k, l), 1, 1, fc=fundo, ec="white", lw=1.4))
            ax.text(k+.5, l+.5, f"{100*s/N:.0f}%", va="center", ha="center",
                    size=9.2, weight="bold" if s == 70 else "normal",
                    color="white" if s == 70 else TINTA)
        ax.text(.5, 1.05, f"{'abc'[j]}   {ROTULOS[c]}", transform=ax.transAxes,
                ha="center", va="bottom", weight="bold", size=9.6)
    guardar(fig, pasta, "fig1_mapas")


def desfechos(pasta, curvas, amostras):
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.68, 2.95))
    fig.subplots_adjust(left=.068, right=.982, bottom=.18, top=.72, wspace=.315)
    for sub in (ax, bx):
        base(sub)
    handles = []
    for c in CENARIOS:
        kwargs = {"color": CORES[c], "ls": ESTILOS[c], "lw": 1.8}
        ax.plot(curvas[c][:, 2], **kwargs)
        z = np.sort(amostras[c])
        grade = np.arange(10, 251)
        pct = 100 * (1 - np.searchsorted(z, grade, side="left") / len(z))
        bx.step(grade, pct, where="post", **kwargs)
        handles.append(Line2D([0], [0], label=ROTULOS[c], **kwargs))
    fig.legend(handles=handles, ncol=3, frameon=False, loc="upper center",
               bbox_to_anchor=(.525, 1.012), handlelength=2.3, columnspacing=2.4)
    ax.set_title("a   Pessoas infecciosas nas EDOs", loc="left", pad=9)
    ax.set(xlim=(0, 365), ylim=(0, 7), xticks=[0, 90, 180, 270, 365],
           yticks=[0, 2, 4, 6], xlabel="Dias desde o caso inicial")
    t = np.argmax(curvas["bloco"][:, 2])
    valor = curvas["bloco"][t, 2]
    ax.scatter(t, valor, s=17, c=CORAL, zorder=3)
    ax.annotate(f"{decimal(valor, 2)} no dia {t}", (t, valor), xytext=(6, -3),
                textcoords="offset points", fontsize=8, color=CORAL, weight="bold")
    bx.set_title("b   Frequência de pelo menos z casos", loc="left", pad=9)
    bx.set(xlim=(10, 250), ylim=(0, 31), xticks=[20, 50, 100, 150, 200, 250],
           yticks=[0, 10, 20, 30], xlabel="Limiar z de casos acumulados")
    bx.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:.0f}%"))
    bx.axvline(20, lw=.85, ls=":", color=SEC, zorder=1)
    for c in CENARIOS:
        pct = 100*np.mean(amostras[c] >= 20)
        bx.scatter([20], [pct], s=14, color=CORES[c], zorder=4, edgecolors="white", linewidths=.5)
    guardar(fig, pasta, "fig2_dinamica")


def sensibilidade(pasta, pares, valores, sens, r0s, misturas):
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.68, 2.7), width_ratios=[1.06, 1.03])
    fig.subplots_adjust(left=.078, right=.986, bottom=.23, top=.82, wspace=.32)
    base(ax)
    ax.set_title("a   Faixa de reprodução inicial", loc="left", pad=13)
    ax.axhline(1, linestyle="--", color=CORAL, lw=1.05)
    ax.set(ylim=(.90, 1.56), xlim=(-.5, 4.5), yticks=[1., 1.2, 1.4, 1.5],
           xlabel="Pares adjacentes e total de mapas")
    ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: decimal(y)))
    ticks = np.arange(5)
    ax.set_xticks(ticks, [f"{k}\n({(pares==k).sum()})" for k in ticks])
    for k in ticks:
        x = valores[pares == k]
        ax.vlines(k, x.min(), x.max(), color=VERDE, lw=2.6, zorder=3)
        ax.plot([k, k], [x.min(), x.max()], marker="_", color=VERDE,
                ms=10, mew=1.65, ls="none", zorder=4)
    ax.text(2.22, 1.027, "Limiar = 1", color=CORAL, fontsize=7.7)
    bx.set_title("b   Mapas acima do limiar", loc="left", pad=13)
    escala = LinearSegmentedColormap.from_list("escala", ["#EAF4F2", "#8BC6BF", "#005659"])
    bx.imshow(sens, aspect="auto", cmap=escala, vmin=0, vmax=len(valores))
    for (l, c), v in np.ndenumerate(sens):
        bx.text(c, l, inteiro(v), va="center", ha="center", fontsize=8.6,
                color=("white" if v/len(valores) > .69 else TINTA), weight="bold")
    bx.set_xticks(np.arange(len(misturas)), [f"{m:.0%}" for m in misturas])
    bx.set_yticks(np.arange(len(r0s)), [str(r) for r in r0s])
    bx.set_xticks(np.arange(.5, len(misturas)-1), minor=True)
    bx.set_yticks(np.arange(.5, len(r0s)-1), minor=True)
    bx.grid(which="minor", color="white", lw=1.5)
    bx.tick_params(which="both", length=0, pad=4, colors=SEC)
    bx.spines[:].set_visible(False)
    bx.set_xlabel("Contatos com vizinhos (m)", labelpad=12)
    bx.set_ylabel(r"$R_0$", rotation=0, labelpad=9, va="center")
    guardar(fig, pasta, "fig3_sensibilidade")


def desenhar(pasta, curvas, amostras, pares, valores, sens, r0s, misturas):
    pasta.mkdir(parents=True, exist_ok=True)
    with plt.rc_context({"font.family":"DejaVu Sans", "font.size":8.5,
                         "text.color":TINTA, "axes.labelcolor":TINTA,
                         "axes.titleweight":"bold", "axes.titlesize":9.0,
                         "axes.labelsize":8.6, "axes.labelpad":6,
                         "xtick.labelsize":8.0, "ytick.labelsize":8.0}):
        mapas(pasta)
        desfechos(pasta, curvas, amostras)
        sensibilidade(pasta, pares, valores, sens, r0s, misturas)
