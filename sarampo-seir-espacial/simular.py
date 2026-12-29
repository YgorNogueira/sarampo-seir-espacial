"""Recria os dados e as três figuras do artigo. Execute python simular.py."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
import numpy as np

from modelo import (CENARIOS, N, B, Parametros, deterministico, estocastico,
                    numero_reprodutivo, prob_so_indice, suscetiveis, todos_mapas, wilson)

RAIZ = Path(__file__).resolve().parent
LIMITES = (10, 20, 50, 100)
MISTURAS = (0.4, 0.5, 0.6, 0.7, 0.8)
R0S = (12, 15, 18)


def gravar(arquivo, cabecalho, linhas):
    with arquivo.open("w", encoding="utf-8", newline="") as stream:
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(cabecalho)
        w.writerows(linhas)


def executar(destino, replicas=10_000, semente=20261228, figuras=True):
    if replicas < 1 or semente < 0:
        raise ValueError("Use um número positivo de réplicas e uma semente não negativa")
    p = Parametros()
    pasta = Path(destino) / "resultados"
    pasta.mkdir(parents=True, exist_ok=True)
    curvas, amostras = {}, {}
    resumo, frequencias, diarias, series, origens = [], [], [], [], []
    for ordem, nome in enumerate(CENARIOS):
        s = suscetiveis(nome)
        re = float(numero_reprodutivo(s, p))
        curva = deterministico(s, p)
        curvas[nome] = curva
        diarias.extend((nome, t, *linha, s.sum() - linha[0]) for t, linha in enumerate(curva))
        seed = semente + ordem
        sim = estocastico(s, p, replicas, seed)
        casos = sim["casos"]
        amostras[nome] = casos
        series.extend((nome, seed, j+1, *linha) for j, linha in enumerate(zip(*sim.values())))
        resumo.append([nome, re, curva[:, 2].max(), int(curva[:, 2].argmax()),
                       s.sum() - curva[-1, 0], casos.mean(), np.median(casos),
                       np.quantile(casos, .95), (casos == 1).mean(), prob_so_indice(s, p)])
        # Sensibilidade ao modo de introdução. Atribuir peso igual por bairro
        # equivale a usar o peso de cada classe na geografia, não entre suscetíveis.
        for tamanho in np.unique(s):
            idx = s[sim["origem"]] == tamanho
            n_classe = int(idx.sum())
            sucessos = int((casos[idx] >= 20).sum())
            taxa = sucessos/n_classe if n_classe else ""
            origens.append([nome, tamanho, (s == tamanho).mean(), n_classe, sucessos, taxa])
        for limite in LIMITES:
            k = int((casos >= limite).sum())
            frequencias.append((nome, limite, k, replicas, k/replicas, *wilson(k, replicas)))
        print(f"{nome:10s}  Re={re:.6f}  P(Z>=20)={(casos>=20).mean():.2%}"
              f"  média={casos.mean():.2f}  semente={seed}")
    gravar(pasta / "origem.csv",
           ["cenario", "suscetiveis_por_bairro", "fracao_bairros", "n", "com_20_ou_mais",
            "frequencia_condicional"], origens)
    gravar(pasta / "resumo.csv",
           ["cenario", "Re", "pico_I_edo", "dia_pico_edo", "casos_edo_d365",
            "media_Z", "mediana_Z", "p95_Z", "p_so_indice_mc", "p_so_indice_exata"], resumo)
    gravar(pasta / "limiares.csv",
           ["cenario", "min_casos", "sucessos", "replicas", "frequencia", "wilson_inf", "wilson_sup"],
           frequencias)
    gravar(pasta / "replicas.csv",
           ["cenario", "semente", "replica", "origem", "casos", "pico_I", "duracao_dias"], series)
    gravar(pasta / "curvas_edo.csv",
           ["cenario", "dia", "S", "E", "I", "R", "casos_acumulados"], diarias)
    ids, pares, valores = todos_mapas(p)
    gravar(pasta / "mapas.csv", ["bairro_1", "bairro_2", "bairro_3", "bairro_4",
                                "pares", "Re", "acima_de_um"],
           ((*a, int(b), float(r), int(r > 1)) for a, b, r in zip(ids, pares, valores)))
    sens = np.zeros((len(R0S), len(MISTURAS)), dtype=int)
    linhas = []
    for i, r0 in enumerate(R0S):
        for j, m in enumerate(MISTURAS):
            alt = Parametros(r0=r0, m=m)
            _, _, re = todos_mapas(alt)
            sens[i, j] = (re > 1).sum()
            destaques = [numero_reprodutivo(suscetiveis(c), alt) for c in CENARIOS]
            linhas.append([r0, m, len(re), sens[i,j], re.min(), re.max(), *destaques])
    gravar(pasta / "sensibilidade.csv",
           ["R0", "m", "n_mapas", "n_acima_de_um", "Re_min", "Re_max",
            "Re_uniforme", "Re_separado", "Re_bloco"], linhas)
    assert all(suscetiveis(c).sum() == B * N * .05 for c in CENARIOS)
    print(f"Mapas com Re > 1: {(valores > 1).sum()}/{len(valores)}")
    print(f"Sem pares adjacentes e com Re > 1: {((pares == 0) & (valores > 1)).sum()}/{(pares == 0).sum()}")
    if figuras:
        from graficos import desenhar
        desenhar(Path(destino) / "figuras", curvas, amostras, pares, valores, sens, R0S, MISTURAS)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--replicas", type=int, default=10_000, help="por cenário")
    cli.add_argument("--semente", type=int, default=20261228, help="semente do primeiro cenário")
    cli.add_argument("--saida", type=Path, default=RAIZ, help="diretório de saída")
    cli.add_argument("--sem-figuras", action="store_true", help="gerar apenas arquivos CSV")
    args = cli.parse_args()
    executar(args.saida, args.replicas, args.semente, not args.sem_figuras)
