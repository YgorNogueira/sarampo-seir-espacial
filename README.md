# Bolsões de suscetibilidade ao sarampo em uma cidade com 95% de imunidade

**Ygor Fellipe Macêdo Nogueira**  
Epidemiologia Computacional, Universidade Federal Rural de Pernambuco (UFRPE)

[Fonte em LaTeX](sarampo-seir-espacial/main.tex) · [Prompt de IA](sarampo-seir-espacial/PROMPT_IA.md) · [Resultados](sarampo-seir-espacial/resultados/)

**Se a cidade tem o mesmo número de pessoas protegidas, faz diferença onde vivem as que continuam suscetíveis?** O programa compara 16 bairros de 500 moradores. Em todos os cenários há 7.600 pessoas imunes e 400 suscetíveis antes do primeiro caso. São dados sintéticos. Os 95% representam imunidade efetiva assumida, distinta da cobertura vacinal registrada.

![Três grades com a fração de suscetíveis de cada bairro. A primeira é uniforme. Nas outras duas, quatro bairros com 14% de suscetíveis aparecem separados ou em bloco.](sarampo-seir-espacialfiguras/fig1_mapas.png)

## Principais resultados

O desfecho é uma cadeia com pelo menos 20 infecções acumuladas, incluindo o primeiro caso. Esse corte corresponde a 5% dos 400 suscetíveis e serve para comparar as simulações.

| Distribuição | Reprodução inicial | Cadeias com 20 casos ou mais | Frequência e IC de 95% | Média de casos | Mediana |
|:--|--:|--:|--:|--:|--:|
| Uniforme | 0,750 | 257 em 10.000 | 2,57% (2,28 a 2,90%) | 3,33 | 1 |
| Bolsões separados | 0,976 | 844 em 10.000 | 8,44% (7,91 a 9,00%) | 6,01 | 1 |
| Bolsões em bloco | 1,492 | 2.505 em 10.000 | 25,05% (24,21 a 25,91%) | 41,58 | 2 |

No mapa em bloco, a frequência foi 2,97 vezes a do mapa com bolsões separados. Os mesmos quatro bairros têm 70 suscetíveis e os outros doze têm dez nos dois mapas. Apenas suas posições mudam. A média de 41,58 casos e a mediana de dois no bloco mostram quanto poucas cadeias extensas podem influenciar a média.

![Curvas de pessoas infecciosas e frequência de atingir diferentes tamanhos de cadeia.](sarampo-seir-espacial/figuras/fig2_dinamica.png)

O programa também examina as 1.820 escolhas de quatro bairros entre 16. Para os parâmetros centrais, 1.624 arranjos têm $R_e>1$. O programa calcula o raio espectral em todos esses arranjos e reserva as simulações estocásticas para os três cenários da tabela. A fração de mapas acima do limiar não é uma probabilidade de surto.

![Faixas de reprodução por número de pares de bolsões vizinhos e contagens acima do limiar para 15 combinações de parâmetros.](sarampo-seir-espacial/figuras/fig3_sensibilidade.png)

## Execução

O projeto foi testado com Python 3.12.16. Use Python 3.12 para reproduzir o ambiente com as versões fixadas em [requirements.txt](sarampo-seir-espacial/requirements.txt). Os comandos partem da pasta que contém `simular.py`. Não é necessário baixar dados.

### Windows com PowerShell

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe simular.py
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
.\.venv\Scripts\python.exe explorar.py
```

### Linux ou macOS

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python simular.py
.venv/bin/python -m unittest discover -s tests -v
.venv/bin/python explorar.py
```

### Demonstração interativa

A última linha de cada sequência abre a interface do Matplotlib e exige uma sessão gráfica. A simulação principal e os testes funcionam também sem uma janela gráfica.

1. Clique em **Bloco** e mantenha 60% dos contatos com vizinhos e $R_0=15$. O valor inicial de $R_e$ é 1,4922.
2. Escolha um bairro verde-escuro e depois um claro para trocar suas posições. Observe os pares adjacentes e a mudança no indicador.
3. Clique em **Separados** para obter 0,9755. Clique em **Uniforme** para obter 0,7500.
4. Altere os controles de contatos e de reprodução básica. As bordas opostas da grade são vizinhas. O painel recalcula $R_e$ sem modificar os CSVs ou repetir as trajetórias aleatórias.

### Rodada curta

Com o ambiente virtual ativo, execute `python simular.py --replicas 300 --semente 42 --saida experimento`. Se preferir, troque `python` pelo executável da pasta `.venv` usado nos comandos anteriores. A opção `--sem-figuras` gera apenas os dados. O argumento `--saida` mantém os resultados originais intactos. Os números do artigo usam a configuração padrão e podem mudar com outra semente, quantidade de réplicas ou versão de biblioteca.

## Modelo

O arquivo [modelo.py](sarampo-seir-espacial/modelo.py) contém a formulação. Os quatro compartimentos são suscetíveis $S$, expostos $E$, infecciosos $I$ e recuperados ou previamente imunes $R$. O total em cada bairro permanece igual a 500. O caso inicial substitui um suscetível sorteado entre os 400 da cidade.

Cada linha de $C$ distribui os contatos de um bairro. A fração $1-m$ ocorre no próprio bairro e cada um dos quatro vizinhos laterais recebe $m/4$. A matriz $A$ representa essa vizinhança periódica.

$$
C_{ij}=(1-m)\delta_{ij}+\frac{m}{4}A_{ij}, \qquad
\lambda_i(t)=\beta\sum_{j=1}^{16} C_{ij}\frac{I_j(t)}{500}.
$$

$$
\begin{aligned}
\dot S_i&=-\lambda_i S_i, & \dot E_i&=\lambda_i S_i-\sigma E_i,\\
\dot I_i&=\sigma E_i-\gamma I_i, & \dot R_i&=\gamma I_i.
\end{aligned}
$$

Se $s_i$ é o número de suscetíveis antes da introdução, a matriz da próxima geração tem elementos $K_{ij}=R_0(s_i/500) C_{ij}$. Seu raio espectral fornece $R_e$. O programa calcula o maior autovalor da forma simétrica equivalente.

| Parâmetro | Valor central | Origem |
|:--|:--|:--|
| População e distribuição | 16 bairros de 500 pessoas | Desenho sintético |
| Imunidade média | 95% | Cenário de [Truelove et al.](https://doi.org/10.1016/j.vaccine.2018.12.012) |
| $R_0$ | 15, com análise em 12 e 18 | [Guerra et al.](https://doi.org/10.1016/S1473-3099(17)30307-9) e Truelove et al. |
| Latência e período infeccioso | 8 e 5 dias, em média | Tabela 1 de [Wearing et al.](https://doi.org/10.1371/journal.pmed.0020174) |
| $\sigma$, $\gamma$ e $\beta$ | 1/8, 1/5 e 3 por dia | Inversos dos tempos médios e $\beta=R_0\gamma$ |
| $m$ | 0,60, com análise de 0,40 a 0,80 | Hipótese experimental |

A solução determinística usa DOP853 por 365 dias e pondera as 16 origens por $s_i/400$. As trajetórias estocásticas usam o método direto de Gillespie até que $E+I=0$ em toda a cidade. Os intervalos de Wilson medem a incerteza de Monte Carlo sob parâmetros fixos. Uma população finita pode experimentar extinção imediata mesmo com $R_e>1$.

## Como conferir os resultados

[simular.py](sarampo-seir-espacial/simular.py) conduz o experimento e [graficos.py](sarampo-seir-espacial/graficos.py) produz os painéis. Os CSVs usam vírgula como delimitador, ponto decimal e índices de bairro de 0 a 15, em ordem de leitura. As sementes são 20261228, 20261229 e 20261230 na ordem da tabela. Frequências e limites dos intervalos têm escala de 0 a 1.

| Arquivo | Conteúdo |
|:--|:--|
| [resumo.csv](sarampo-seir-espacial/resultados/resumo.csv) | Reprodução, pico determinístico, média, mediana, percentil 95 e extinção imediata |
| [replicas.csv](sarampo-seir-espacial/resultados/replicas.csv) | 30.000 trajetórias resumidas por origem, tamanho final, pico simultâneo e duração |
| [limiares.csv](sarampo-seir-espacial/resultados/limiares.csv) | Contagens, frequências e intervalos de Wilson para 10, 20, 50 e 100 casos |
| [origem.csv](sarampo-seir-espacial/resultados/origem.csv) | Frequência de 20 casos ou mais por classe de suscetibilidade do bairro inicial |
| [curvas_edo.csv](sarampo-seir-espacial/resultados/curvas_edo.csv) | Totais diários dos quatro compartimentos e casos acumulados |
| [mapas.csv](sarampo-seir-espacial/resultados/mapas.csv) | Posições dos quatro bolsões, número de pares adjacentes e reprodução inicial |
| [sensibilidade.csv](sarampo-seir-espacial/resultados/sensibilidade.csv) | Contagens e valores de reprodução para as 15 combinações de $R_0$ e $m$ |

Para reproduzir a análise de origem alternativa da página 3, multiplique `fracao_bairros` por `frequencia_condicional` e some os produtos de cada cenário em [origem.csv](resultados/origem.csv). Os valores são 6,46% para os bolsões separados e 14,12% para o bloco.

Os [testes automatizados](sarampo-seir-espacial/tests/test_modelo.py) verificam a conservação da população, os limites sem transmissão, o espectro da matriz, a enumeração, o sorteio de origem, a repetibilidade e a probabilidade analítica de nenhuma transmissão secundária. Esses testes verificam a implementação. A cidade sintética não foi calibrada para Recife ou qualquer outro município.

## Edição do artigo

Para editar no Overleaf, importe [main.tex](sarampo-seir-espacial/main.tex) e a pasta [figuras](sarampo-seir-espacial/figuras/) no mesmo projeto. Escolha **XeLaTeX** como compilador. As referências já fazem parte do arquivo. Para compilar localmente com TeX Live, execute `xelatex main.tex` duas vezes. A compilação gera `main.pdf`. A versão de entrega está em [Artigo-Sarampo-SEIR.pdf](sarampo-seir-espacial/Artigo-Sarampo-SEIR.pdf).

## Contexto acadêmico

O trabalho segue o enunciado de [Epidemiologia Computacional](https://jonesalbuquerque.blogspot.com/2016/03/ComputationalEpidemiology.html).  O [registro de uso de IA](sarampo-seir-espacial/PROMPT_IA.md) inclui o pedido original. A bibliografia científica completa está na última página do artigo.
