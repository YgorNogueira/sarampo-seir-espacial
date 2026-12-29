"""Exploração opcional da vizinhança, com Matplotlib em ambiente gráfico.

Execute python explorar.py. Selecione dois bairros para trocar suas
posições. Os controles alteram apenas o cálculo de R_e, sem editar arquivos.
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.widgets import Button, Slider

from modelo import LADO, N, Parametros, adjacencia, numero_reprodutivo, suscetiveis

TINTA, VERDE, CORAL = "#162F43", "#006963", "#B54421"


class Explorador:
    def __init__(self):
        self.s = suscetiveis("bloco")
        self.selecao = None
        self.fig = plt.figure(figsize=(10.4, 6.7), facecolor="white")
        self.fig.canvas.manager.set_window_title("Sarampo em 16 bairros")
        self.fig.text(.058, .925, "Sarampo em 16 bairros", size=20, color=TINTA, weight="bold")
        self.dica = self.fig.text(.06, .864, "", size=10.8, color=TINTA)
        self.mapa = self.fig.add_axes([.055, .186, .405, .625])
        self.fig.text(.522, .756, "Número efetivo de reprodução inicial", fontsize=12, color=TINTA)
        self.valor = self.fig.text(.517, .645, "", size=38, weight="bold")
        self.legenda = self.fig.text(.522, .585, "", size=11.5, weight="bold")
        self.info = self.fig.text(.522, .475, "", color=TINTA, size=11, linespacing=1.5)
        self.fig.text(.522, .409, "Contatos com os quatro vizinhos (%)", color=TINTA, size=10)
        self.m = Slider(self.fig.add_axes([.523, .348, .348, .039]), "", 40, 80,
                        valinit=60, valstep=10, valfmt="%d%%", color=VERDE)
        self.fig.text(.522, .288, "Número básico de reprodução", color=TINTA, size=10)
        self.r0 = Slider(self.fig.add_axes([.523, .228, .348, .039]), "", 12, 18,
                         valinit=15, valstep=3, valfmt="%d", color=VERDE)
        self.botoes = []
        for i, (nome, rotulo) in enumerate([("uniforme", "Uniforme"), ("separado", "Separados"),
                                           ("bloco", "Bloco")]):
            ax = self.fig.add_axes([.056 + i*.139, .084, .126, .061])
            botao = Button(ax, rotulo, color="#E3F1F1", hovercolor="#B0DAD6")
            botao.on_clicked(lambda evento, chave=nome: self.carregar(chave))
            self.botoes.append(botao)
        self.fig.text(.522, .084, "Valores da cidade simulada. O limiar de crescimento\n"
                      "é 1. A probabilidade de atingir 20 casos exige\n"
                      "simulações estocásticas separadas.", color="#415B6A", size=10, linespacing=1.35)
        self.fig.canvas.mpl_connect("button_press_event", self.clique)
        self.m.on_changed(self.atualizar)
        self.r0.on_changed(self.atualizar)
        self.atualizar()

    def carregar(self, nome):
        self.s = suscetiveis(nome)
        self.selecao = None
        self.atualizar()

    def clique(self, evento):
        if evento.inaxes != self.mapa or evento.button != 1 or np.ptp(self.s) == 0:
            return
        if not (0 <= evento.xdata < LADO and 0 <= evento.ydata < LADO):
            return
        idx = int(evento.ydata)*LADO + int(evento.xdata)
        if self.selecao is None:
            self.selecao = idx
        else:
            j = self.selecao
            self.s[idx], self.s[j] = self.s[j], self.s[idx]
            self.selecao = None
        self.atualizar()

    def atualizar(self, _=None):
        ax = self.mapa
        ax.clear()
        ax.set(xlim=(0, LADO), ylim=(LADO, 0), aspect="equal")
        ax.axis("off")
        for idx, s in enumerate(self.s):
            l, k = divmod(idx, LADO)
            cor = {10:"#E3F1F1", 25:"#AED7D5", 70:VERDE}[s]
            ax.add_patch(Rectangle((k, l), 1, 1, fc=cor, ec="white", lw=2))
            ax.text(k+.5, l+.5, f"{100*s/N:.0f}%", size=15, weight="bold",
                    color="white" if s == 70 else TINTA, va="center", ha="center")
            if self.selecao == idx:
                ax.add_patch(Rectangle((k+.042, l+.042), .916, .916, fill=False,
                                       ec="#F19C33", lw=3))
        instrucao = ("Selecione outro bairro para concluir a troca." if self.selecao is not None
                     else "Clique em dois bairros para trocar suas proporções de suscetíveis.")
        if np.ptp(self.s) == 0:
            instrucao = "Todos os bairros têm 5% de suscetíveis. Escolha Separados ou Bloco para experimentar trocas."
        self.dica.set_text(instrucao)
        p = Parametros(r0=self.r0.val, m=self.m.val/100)
        re = numero_reprodutivo(self.s, p)
        cor = CORAL if re > 1 else VERDE
        self.valor.set_text(f"{re:.4f}".replace(".", ","))
        self.valor.set_color(cor)
        self.legenda.set_text("Acima do limiar" if re > 1 else
                              ("No limiar" if np.isclose(re, 1) else "Abaixo do limiar"))
        self.legenda.set_color(cor)
        altos = (self.s == 70).astype(int)
        pares = altos @ adjacencia() @ altos // 2
        self.info.set_text(f"400 suscetíveis em 8.000 moradores\nPares de bolsões adjacentes: {pares}")
        self.fig.canvas.draw_idle()


if __name__ == "__main__":
    janela = Explorador()
    plt.show()
