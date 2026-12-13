# Fase 0, relatório

Concluída em dezembro de 2026.

## Critério de saída

1. **Paridade com o motor do navegador.** A placa padrão gerada em Python dá o mesmo pico térmico do JavaScript. A diferença ficou na décima quarta casa decimal, bem abaixo do limite de 1%. Física uniforme, baselines, crescimento, projetista, refino e gerador aleatório batem.
2. **STL fechado a 0,15 mm.** A placa com canais internos sai com 2,27 milhões de triângulos, fechada, 2 manifold e com orientação consistente, em cerca de 50 segundos num ambiente de dois núcleos.

## O que existe agora

* Pacote Python `murray` em `src/murray`, instalável com uv e com o comando `murray`.
* Física rápida em rede, morfogênese vascular, baselines convencionais e projetista com modelo de custo, portados linha a linha do JavaScript, com os laços sequenciais compilados pelo Numba.
* Núcleo geométrico PicoGK pela PicoPie, atrás de uma interface própria.
* Placa com canais internos e coletor orgânico com árvores de Murray, a partir da rede crescida.
* Oito testes, lint e CI no GitHub Actions.

## Números medidos

* Um crescimento completo leva 0,65 s em Python, contra cerca de 0,6 s no Node.
* Projetista mais uma geração de refino leva 2,2 s.
* A placa padrão fica 13,4% mais fria que o melhor projeto convencional otimizado, igual à versão 0.

## Pendências levadas para a fase 1

* Vincos visíveis onde segmentos de tubo com raios diferentes se encontram.
* A montagem por vigas empilhadas para formar a seção em fenda gera mais de 40 mil vigas e domina o tempo. A fase 1 troca isso por seção paramétrica.
* A câmara de foguete ainda não foi portada para o novo núcleo.
