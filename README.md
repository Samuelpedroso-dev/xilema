# XILEMA

Gerador bioinspirado de peças de troca térmica. Você descreve uma placa fria em texto, uma rede de canais cresce sobre o mapa de calor como vasos sanguíneos, a física mede o resultado e a peça sai como modelo 3D fechado, pronto para impressão em STL.

Site em `index.html`, um arquivo só, sem build.

## Como funciona

1. **Texto vira especificação.** Placa, fontes de calor, portas, vazão e prioridade.
2. **Um modelo de custo treinado escolhe o genoma de crescimento.** São oito parâmetros biológicos, e o modelo testa mais de dois mil candidatos em milissegundos.
3. **A rede vascular cresce.** Árvores arterial e venosa no estilo Physarum, resposta conduzida de Pries e Secomb, apoptose de vasos sem fluxo e volume fixo pela lei de Murray.
4. **Uma geração curta de refino evolutivo** cresce nove variações e fica com a melhor.
5. **Física em rede.** Escoamento laminar e condução com convecção acoplada calculam pressão, vazão e temperatura.
6. **Sólido 3D.** Campo de distâncias em voxels com uniões suaves, malha por surface nets e exportação STL. São três modos, coletor orgânico com árvores de Murray, placa com canais internos e vasos expostos.

## Resultados medidos

São 200 placas aleatórias e 8.200 crescimentos simulados. Separei 42 placas antes do treino, e todos os números vêm do solver, não da rede.

| Método | Vence o melhor convencional | Pico térmico, mediana | Crescimentos por placa |
|---|---|---|---|
| Projetista treinado com refino | 71% das placas | 21% menor | 9 |
| Busca evolutiva completa | 71% das placas | 16% menor | 41 |
| Projetista sem refino | 48% das placas | 12% menor | 1 |

O convencional é o melhor entre canais paralelos e serpentina, ambos otimizados, com a mesma vazão e a mesma área de canais.

## Limites

A física é 2D reduzida. Não é CFD 3D nem teste de bancada. As árvores do modo coletor seguem a rede simulada, mas o efeito hidráulico delas em 3D não foi simulado.

## Pastas

* `src` tem o motor físico e generativo (`engine.js`), a geometria 3D (`geo.js`) e o código da página.
* `treino` tem a geração do dataset, o treino do modelo de custo e a avaliação.
* `dados` tem o dataset, os pesos treinados e os resultados da avaliação.

Para regenerar a página, rode `python3 src/build2.py` dentro de `src`, com os pesos em `dados`.
