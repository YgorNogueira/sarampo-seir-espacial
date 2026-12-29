"""Testes estruturais e verificações que independem do artigo."""
from __future__ import annotations

import csv
import contextlib
import io
import tempfile
import unittest
from pathlib import Path
import numpy as np

from modelo import (B, N, CENARIOS, Parametros, adjacencia, contatos, derivada,
                    deterministico, estado_inicial, estocastico, numero_reprodutivo,
                    prob_so_indice, suscetiveis, todos_mapas, wilson)
from simular import executar


class TestModelo(unittest.TestCase):
    def setUp(self):
        self.p = Parametros()
        self.s = suscetiveis("bloco")

    def test_total_e_distribuicao(self):
        for c in CENARIOS:
            s = suscetiveis(c)
            self.assertEqual(s.sum(), 400)
            self.assertEqual(1-s.sum()/(N*B), .95)
        np.testing.assert_array_equal(np.sort(self.s), np.sort(suscetiveis("separado")))

    def test_matriz_de_contatos(self):
        a = adjacencia()
        self.assertEqual(set(np.flatnonzero(a[0])), {1, 3, 4, 12})
        np.testing.assert_array_equal(a, a.T)
        np.testing.assert_array_equal(a.diagonal(), 0)
        np.testing.assert_array_equal(a.sum(axis=1), 4)
        for m in (0, .6, 1):
            c = contatos(m)
            self.assertGreaterEqual(c.min(), 0)
            np.testing.assert_allclose(c.sum(axis=1), 1)
            np.testing.assert_allclose(c.sum(axis=0), 1)

    def test_indice_substitui_um_suscetivel(self):
        y = estado_inicial(self.s, [0, 3, 7])
        np.testing.assert_array_equal(y.sum(axis=1), N)
        np.testing.assert_array_equal(y.sum(axis=2), [[399, 0, 1, 7600]] * 3)
        np.testing.assert_array_equal(y[:, 2, :].argmax(axis=1), [0, 3, 7])

    def test_conservacao_de_massa(self):
        y = estado_inicial(self.s, np.arange(B))
        dy = derivada(y, contatos(.6), self.p)
        np.testing.assert_allclose(dy.sum(axis=1), 0, atol=1e-12)
        for c in CENARIOS:
            curva = deterministico(suscetiveis(c), self.p)
            np.testing.assert_allclose(curva.sum(axis=1), B*N, atol=1e-7, rtol=0)
            self.assertGreaterEqual(curva.min(), -1e-8)
            self.assertTrue((np.diff(curva[:, 0]) <= 1e-8).all())
            self.assertTrue((np.diff(curva[:, 3]) >= -1e-8).all())

    def test_limite_uniforme_e_isolado(self):
        for m in [0, .4, .6, .9, 1]:
            self.assertAlmostEqual(numero_reprodutivo(suscetiveis("uniforme"),
                                                      Parametros(m=m)), .75)
        self.assertAlmostEqual(numero_reprodutivo(self.s, Parametros(m=0)), 15*.14)

    def test_espectro_confere_com_matriz_direta(self):
        for c in CENARIOS:
            s = suscetiveis(c)
            k = self.p.r0 * np.diag(s/N) @ contatos(self.p.m)
            self.assertAlmostEqual(max(abs(np.linalg.eigvals(k))), numero_reprodutivo(s, self.p))

    def test_enumera_exatamente_1820_mapas(self):
        ids, pares, re = todos_mapas(self.p)
        self.assertEqual(len(set(map(tuple, ids))), 1820)
        self.assertTrue((np.diff(ids, axis=1) > 0).all())
        np.testing.assert_array_equal(np.bincount(pares), [228, 576, 736, 256, 24])
        self.assertEqual(int((re > 1).sum()), 1624)
        self.assertEqual(int(((re > 1) & (pares == 0)).sum()), 32)

    def test_sem_transmissao(self):
        p = Parametros(r0=0)
        r = estocastico(self.s, p, 200, 13)
        np.testing.assert_array_equal(r["casos"], 1)
        np.testing.assert_array_equal(r["pico_I"], 1)
        self.assertAlmostEqual(prob_so_indice(self.s, p), 1.)
        np.testing.assert_allclose(deterministico(self.s, p, dias=10)[:, 0], 399)

    def test_estocastico_reprodutivel_e_limitado(self):
        r = estocastico(self.s, self.p, 250, 27)
        repetido = estocastico(self.s, self.p, 250, 27)
        for k in r:
            np.testing.assert_array_equal(r[k], repetido[k])
        self.assertTrue((r["duracao_dias"] > 0).all())
        self.assertTrue((r["pico_I"] >= 1).all())
        self.assertTrue((r["pico_I"] <= r["casos"]).all())
        self.assertTrue((r["casos"] <= 400).all())

    def test_probabilidade_de_nenhuma_transmissao(self):
        # Cálculo independente para o mapa uniforme. Retirar o índice
        # reduz em (1-m)/N a fração suscetível vista por ele.
        s = suscetiveis("uniforme")
        exata = 1 / (1 + self.p.r0 * (.05 - (1 - self.p.m)/N))
        self.assertAlmostEqual(prob_so_indice(s, self.p), exata)
        for j, c in enumerate(CENARIOS):
            s = suscetiveis(c)
            exata = prob_so_indice(s, self.p)
            r = estocastico(s, self.p, 10_000, 20261228+j)
            erro = abs((r["casos"] == 1).mean() - exata)
            self.assertLess(erro, 5 * np.sqrt(exata*(1-exata)/10_000))

    def test_wilson(self):
        lo, hi = wilson(0, 100)
        self.assertAlmostEqual(lo, 0)
        self.assertAlmostEqual(hi, .0369934982)
        self.assertAlmostEqual(wilson(100, 100)[1], 1)
        for k, n in [(-1, 10), (1, 0), (12, 10)]:
            with self.assertRaises(ValueError):
                wilson(k, n)

    def test_parametros_invalidos(self):
        for x in [dict(m=-.1), dict(m=1.1), dict(r0=-1), dict(infeccioso=0),
                  dict(latencia=0), dict(latencia=np.inf)]:
            with self.assertRaises(ValueError):
                Parametros(**x)

    def test_exportacao(self):
        with tempfile.TemporaryDirectory() as tmp:
            with contextlib.redirect_stdout(io.StringIO()):
                executar(tmp, replicas=12, semente=17, figuras=False)
            for arquivo, esperado in {"replicas":36, "resumo":3, "mapas":1820,
                                      "curvas_edo":3*366, "limiares":12,
                                      "sensibilidade":15, "origem":5}.items():
                with (Path(tmp) / "resultados" / (arquivo+".csv")).open(encoding="utf-8") as f:
                    self.assertEqual(len(list(csv.DictReader(f))), esperado)


if __name__ == "__main__":
    unittest.main()
