# Murray

## A bíblia do projeto

Versão 1.0, dezembro de 2026. Autor Samuel Pedroso.

Este documento é a fonte única de verdade do Murray. Ele descreve o que o produto é, por que cada tecnologia foi escolhida, o que deliberadamente não será feito, como o sistema é montado camada por camada, como se mede se ele funciona e em que ordem ele será construído. Foi escrito do ponto de vista de duas pessoas trabalhando juntas, um engenheiro de software com mais de dez anos de experiência em sistemas de produção e um engenheiro de IA com experiência em simulação física e aprendizado de máquina científico.

Quando uma decisão daqui for mudada, a mudança entra neste arquivo antes de entrar no código.

---

## Sumário

1. Visão e tese
2. Onde estamos hoje, a versão 0
3. A referência que queremos alcançar
4. Princípios de engenharia
5. Decisões que o time tomaria e decisões que o time recusaria
6. Arquitetura geral
7. Pilha tecnológica e alternativas descartadas
8. Módulo 1, especificação e linguagem natural
9. Módulo 2, biblioteca de morfogênese bioinspirada
10. Módulo 3, física
11. Módulo 4, geometria e núcleo de voxels
12. Módulo 5, biblioteca de componentes funcionais
13. Módulo 6, regras de manufatura aditiva
14. Módulo 7, inteligência artificial
15. Módulo 8, interface e visualização
16. A build final, do texto ao arquivo de impressão
17. Estrutura do repositório
18. Dados, experimentos e reprodutibilidade
19. Testes, validação e critérios de qualidade
20. Desempenho, hardware e orçamento de recursos
21. Roteiro por fases com critérios de saída
22. Riscos e mitigação
23. Anti padrões, o que nunca fazer
24. Glossário
25. Referências

---

## 1. Visão e tese

### 1.1 O que é o Murray

O Murray é um modelo de engenharia computacional que transforma uma descrição em linguagem natural numa peça de troca térmica pronta para impressão em metal. A peça é projetada por regras de crescimento copiadas da biologia, avaliada por física e entregue como arquivo de manufatura.

O primeiro domínio é a gestão térmica por líquido. Isso inclui placas frias para eletrônica de potência e baterias, câmaras de combustão de foguete com refrigeração regenerativa e, mais tarde, trocadores de calor compactos.

### 1.2 A tese central

A LEAP 71 provou com o Noyron que um programa determinístico, que codifica física e regras de manufatura, consegue gerar motores de foguete que funcionam no primeiro teste. O Noyron codifica o raciocínio de engenheiros humanos.

O Murray aposta numa segunda fonte de lógica de projeto, a natureza. Sistemas vasculares, nervuras de folhas, osso trabecular e o fungo Physarum resolvem há milhões de anos o mesmo problema que um engenheiro de refrigeração resolve, que é distribuir um fluido para onde há demanda gastando o mínimo de energia e de material. As leis que governam esses sistemas são conhecidas, quantitativas e implementáveis.

O diferencial do Murray, portanto, não é ter um núcleo geométrico melhor do que o da LEAP. Vamos usar o mesmo núcleo, o PicoGK, que é aberto. O diferencial é a lógica de crescimento biológico acoplada à física e um projetista treinado que aprende quais regras de crescimento funcionam para cada problema.

### 1.3 O que o Murray não é

* Não é um gerador de imagens 3D. Não produz objetos que apenas parecem peças.
* Não é um CAD. O usuário não desenha nada.
* Não é um simulador genérico. A física existe para avaliar e guiar o crescimento, não para competir com pacotes comerciais de CFD.
* Não é um produto de dimensionamento certificado. Até haver validação experimental, os números servem para comparar projetos entre si.

### 1.4 Usuário e caso de uso

O usuário inicial é o próprio Samuel, seguido de estudantes de engenharia, equipes universitárias de foguetes e pequenas empresas de hardware que querem uma peça de refrigeração otimizada sem contratar um especialista em CFD. O fluxo típico é descrever a peça, ver crescer ao vivo, ajustar por texto, comparar com projetos convencionais e baixar o arquivo de impressão.

---

## 2. Onde estamos hoje, a versão 0

A versão 0 está publicada em murray gen ponto vercel ponto app e no repositório Samuelpedroso dev barra xilema. Ela existe e funciona, e serve de prova de conceito. Este capítulo registra o que ela faz e o que ela ensinou.

### 2.1 O que existe

* Motor físico em JavaScript que roda no navegador e no Node, com escoamento laminar em rede e condução térmica acoplada à convecção numa grade 2D de 48 células na direção principal.
* Gerador biológico que combina adaptação tipo Physarum com árvores arterial e venosa, resposta conduzida no estilo Pries e Secomb e apoptose de vasos sem fluxo.
* Modelo de custo treinado em numpy, um perceptron de duas camadas ocultas de 64 neurônios, alimentado por 8.200 crescimentos simulados de 200 placas.
* Projetista que avalia mais de dois mil genomas candidatos no modelo de custo e refina com uma geração evolutiva curta.
* Geometria por campo de distância em grade densa com voxel de 0,4 mm, malha por surface nets e exportação STL.
* Interface web clara com crescimento ao vivo em 3D, menus, iluminação HDRI e exportação.

### 2.2 Resultados medidos

Em 42 placas de teste nunca vistas no treino, o projetista com uma geração de refino venceu o melhor projeto convencional otimizado em 71% das placas, com mediana de 21% menos pico térmico e custo médio 9% menor. Isso empatou com a busca evolutiva completa, usando 9 crescimentos em vez de 41.

O projetista sozinho, sem refino, venceu em 48% das placas e travou numa delas. Essa falha é importante e será tratada no capítulo de IA.

Na câmara de foguete com carga de demonstração, o Murray ficou 28% mais frio que canais paralelos otimizados a 5 kN e 54% mais frio a 12 kN.

### 2.3 O que a versão 0 ensinou

1. **A grade limita tudo.** Os canais nascem como arestas de uma grade, por isso viram escadas e malhas ortogonais. Nenhuma suavização posterior resolve um problema que nasceu na topologia.
2. **Grade densa não escala.** Voxel denso a 0,4 mm já custa segundos e centenas de megabytes. A 0,12 mm seria inviável. A solução é armazenamento esparso.
3. **Surface nets gera pinças.** Paredes mais finas que dois voxels produzem arestas não manifold. É preciso um núcleo com operações robustas de offset e malha.
4. **Prever o genoma ótimo direto é ruim.** Muitos genomas diferentes dão resultados quase iguais. Aprender a paisagem de custo e escolher nela funcionou muito melhor.
5. **A física é o gargalo de credibilidade.** Sem carga térmica real, os números de foguete não podem ser usados para decidir nada.
6. **O navegador é ótimo para prévia, ruim para a peça final.** A prévia ao vivo deve continuar no navegador. A geometria final de alta resolução deve rodar num motor nativo.

---

## 3. A referência que queremos alcançar

A referência é o motor cortado da LEAP 71, impresso em cobre, com camisa de refrigeração helicoidal, coletores orgânicos, flange de base com furos e acabamento sem degraus visíveis.

### 3.1 Lacunas entre a versão 0 e a referência

1. **Resolução.** A referência tem detalhes de 0,1 a 0,2 mm. A versão 0 tem 0,4 mm com ruído.
2. **Topologia dos canais.** A referência tem nervuras contínuas em hélice com seção variável. A versão 0 tem escadas numa grade.
3. **Componentes.** A referência tem injetor, coletor toroidal, flange, portas de sensor e de ignição. A versão 0 só tem portas cilíndricas.
4. **Física.** A referência foi projetada com propriedades reais de combustão e refrigerante. A versão 0 usa carga ilustrativa.
5. **Manufatura.** A referência respeita ângulos de impressão, remoção de pó e espessuras mínimas. A versão 0 não verifica nada disso.
6. **Estrutura.** A referência tem nervuras e pernas de suporte pensadas para carga. A versão 0 não tem análise estrutural.

### 3.2 Verificação de viabilidade já feita

O núcleo PicoGK, acessado pela biblioteca PicoPie em Python, foi testado no ambiente de desenvolvimento em dezembro de 2026. Uma câmara de 5 kN com 110 mm de comprimento e 40 canais helicoidais, totalizando 2.400 segmentos, foi construída a 0,12 mm em 6,2 segundos, usando 207 MB de memória e produzindo uma malha de 8,9 milhões de triângulos. A 0,2 mm o mesmo modelo levou 2,5 segundos e 72 MB. A máquina de teste tinha dois núcleos de CPU e nenhuma GPU. Isso significa que a resolução da referência cabe num notebook comum.

---

## 4. Princípios de engenharia

Estes princípios decidem empates. Quando duas opções parecerem equivalentes, ganha a que respeita mais princípios.

1. **Física antes da forma.** Nenhuma geometria é gerada sem uma pergunta física que ela responde. Beleza é consequência, nunca objetivo.
2. **A biologia é a lei de projeto, não a decoração.** Toda regra de crescimento precisa ter um análogo biológico citado e uma justificativa de por que ele resolve o problema de engenharia.
3. **Determinismo.** A mesma especificação com a mesma semente produz exatamente a mesma peça, bit a bit. Isso torna testes, depuração e comparações possíveis.
4. **A IA acelera, a física decide.** Redes neurais sugerem, ordenam e aproximam. A palavra final sobre desempenho é sempre de um solver físico.
5. **Medir tudo e publicar o que foi medido.** Todo resultado vem com o método, o conjunto de teste e a comparação contra um baseline otimizado. Números sem baseline não são publicados.
6. **Honestidade de domínio.** Cada número exibido carrega o nível de confiança do modelo que o produziu. Carga de demonstração é rotulada como tal.
7. **Simples até doer.** Um processo, um repositório, uma linguagem principal. Complexidade só entra quando uma medição mostra que ela é necessária.
8. **O núcleo não é nosso diferencial.** Usamos o melhor núcleo aberto disponível e investimos o tempo onde está o valor, na lógica biológica, na física e no projetista.

---

## 5. Decisões que o time tomaria e decisões que o time recusaria

### 5.1 Decisões tomadas

1. **Usar o PicoGK como núcleo geométrico.** É o mesmo núcleo que produz as peças da LEAP, é aberto sob Apache 2.0, é baseado em OpenVDB esparso e já resolve booleanos, offsets, treliças, implícitos e exportação. Reescrever isso seria meses de trabalho para chegar a algo pior.
2. **Usar Python como linguagem principal, via PicoPie.** O ecossistema científico inteiro está em Python, incluindo RocketCEA, CoolProp, SciPy, PyTorch, JAX e scikit fem. A PicoPie traz o PicoGK para Python com binários prontos para Linux, Mac e Windows.
3. **Manter um caminho para C# com o PicoGK oficial.** Se a PicoPie, que é mantida pela comunidade, ficar para trás, a camada de geometria é isolada atrás de uma interface própria e pode ser trocada pela versão oficial em C# chamada por processo.
4. **Separar prévia de produção.** O navegador faz o crescimento ao vivo em baixa resolução. Um motor local em Python faz a peça final em alta resolução. Os dois compartilham a mesma especificação e a mesma semente.
5. **Física em camadas de fidelidade.** Rápida e reduzida no laço de otimização, média na validação de cada projeto, alta e offline em CFD só para calibrar os modelos rápidos.
6. **Morfogênese sobre superfícies, não sobre grades.** Os vasos crescem sobre uma malha triangular da superfície curva ou num grafo não estruturado de pontos amostrados, e saem como curvas suaves. A grade regular é aposentada.
7. **Modelo de custo em vez de regressão do ótimo.** A lição da versão 0 vira regra. A IA aprende a avaliar e o otimizador escolhe.
8. **Monólito modular.** Um único pacote Python com módulos de fronteiras claras, uma API local e uma interface web. Nada de microserviços.
9. **Especificação tipada.** Toda peça nasce de um objeto Pydantic validado, com unidades explícitas. O texto é só uma forma de preencher esse objeto.
10. **Formato de troca 3MF e STL, com VDB para o campo.** STL para compatibilidade, 3MF para cor e metadados, VDB para guardar o campo de distância e permitir reprocessamento sem regenerar.

### 5.2 Decisões recusadas

1. **Usar modelos generativos de malha como base.** Modelos como Hunyuan3D 2.1 e TRELLIS produzem a aparência de um objeto a partir de imagem ou texto. Não geram canais internos, não respeitam física, não garantem malha fechada e exigem GPU com vários gigabytes de memória de vídeo. Servem para arte conceitual, não para engenharia. Ficam fora do caminho principal.
2. **Escrever um núcleo geométrico próprio.** Já foi feito na versão 0 e mostrou os limites. Não há ganho em competir com OpenVDB.
3. **Rodar CFD 3D dentro do laço de otimização.** Cada simulação levaria minutos a horas. O laço precisa de milissegundos. CFD entra só para calibrar.
4. **Treinar um modelo grande de ponta a ponta do texto para a geometria.** Não há dados, a física não seria respeitada e o resultado seria impossível de depurar.
5. **Microserviços, Kubernetes, filas distribuídas.** Um usuário e um notebook não justificam nada disso. Se um dia houver usuários pagantes em volume, a separação será feita nas fronteiras de módulo que já existem.
6. **Banco de dados relacional desde o início.** Experimentos ficam em arquivos Parquet e JSON versionados. Um banco entra quando houver múltiplos usuários.
7. **Interface pesada em framework de componentes logo de saída.** A versão 0 mostrou que HTML, CSS e Three.js resolvem. Migrar para React só se a interface crescer a ponto de exigir.
8. **Prometer dimensionamento de motor real.** Até haver teste de bancada, o Murray compara projetos e sinaliza o nível de confiança.

---

## 6. Arquitetura geral

### 6.1 Visão em camadas

```
                 ┌──────────────────────────────────────────────┐
  Interface      │ Web (Three.js) · prévia ao vivo · visualizador│
                 │ texto · menus · corte · exportação           │
                 └───────────────▲───────────────┬──────────────┘
                                 │ WebSocket      │ REST
                 ┌───────────────┴───────────────▼──────────────┐
  Orquestração   │ API local (FastAPI) · jobs · cache · eventos  │
                 └───────────────▲───────────────┬──────────────┘
                                 │                │
          ┌──────────────────────┼────────────────┼─────────────────────┐
          │                      │                │                     │
  ┌───────┴───────┐   ┌──────────┴──────┐  ┌──────┴────────┐   ┌────────┴───────┐
  │ Especificação │   │ Morfogênese     │  │ Física        │   │ IA             │
  │ Pydantic      │   │ Physarum        │  │ combustão     │   │ modelo de custo│
  │ unidades      │   │ Pries Secomb    │  │ refrigerante  │   │ substitutos    │
  │ parser LLM    │   │ Murray · Wolff  │  │ condução      │   │ otimizadores   │
  └───────┬───────┘   └──────────┬──────┘  │ estrutura     │   └────────┬───────┘
          │                      │         └──────┬────────┘            │
          └──────────────┬───────┴────────────────┴─────────────────────┘
                         │
                 ┌───────▼──────────────────────────────────────┐
  Geometria      │ Componentes funcionais · regras de impressão │
                 │ PicoGK via PicoPie (OpenVDB esparso)         │
                 └───────┬──────────────────────────────────────┘
                         │
                 ┌───────▼──────────────────────────────────────┐
  Saída          │ STL · 3MF · VDB · CLI de fatias · relatório   │
                 └──────────────────────────────────────────────┘
```

### 6.2 Fluxo de dados

1. O texto vira um objeto de especificação validado.
2. A especificação gera uma geometria base, como o contorno da câmara ou a placa.
3. A geometria base gera uma superfície de crescimento, que é a malha onde os vasos vão crescer.
4. A física rápida calcula a demanda térmica sobre essa superfície.
5. O projetista escolhe o genoma de crescimento usando o modelo de custo.
6. A morfogênese cresce a rede de vasos, consultando a física a cada passo.
7. A física média avalia a rede final e um refino evolutivo curto escolhe a melhor variação.
8. A rede vira curvas suaves com raio variável, depois canais com seção imprimível.
9. Os componentes funcionais são adicionados e unidos.
10. As regras de manufatura verificam e corrigem a peça.
11. O núcleo gera a malha final e os arquivos de saída, junto com um relatório.

### 6.3 Contratos entre módulos

Cada módulo expõe funções puras que recebem e devolvem objetos tipados. Exemplos dos contratos principais.

```python
class PartSpec(BaseModel):          # o que o usuário quer
class GrowthSurface(BaseModel):     # malha onde os vasos crescem, com campos por vértice
class ThermalLoad(BaseModel):       # fluxo de calor e temperatura de parede por vértice
class Genome(BaseModel):            # parâmetros biológicos do crescimento
class VascularNetwork(BaseModel):   # grafo de nós 3D, arestas, raios, vazões
class ChannelSet(BaseModel):        # curvas suaves com seção por ponto
class Part(BaseModel):              # referência ao campo de voxels e à malha
class Evaluation(BaseModel):        # métricas físicas com nível de confiança
```

Nenhum módulo importa outro por dentro. A orquestração monta o pipeline. Isso permite testar cada módulo sozinho e trocar implementações.

---

## 7. Pilha tecnológica e alternativas descartadas

### 7.1 Linguagem e ambiente

* **Python 3.12.** Linguagem principal. Escolhida pelo ecossistema científico. Alternativas descartadas foram C# puro, por perder o ecossistema, e Rust, pela curva e pela falta de bibliotecas científicas maduras.
* **uv.** Gerenciador de pacotes e ambientes. É rápido, cria ambientes reproduzíveis e funciona igual no Windows e no Linux.
* **Ruff e mypy.** Formatação, lint e checagem de tipos obrigatórios no CI.

### 7.2 Geometria

* **PicoGK via PicoPie.** Núcleo de voxels esparsos baseado em OpenVDB, com booleanos, offsets, treliças, implícitos, fatiamento e exportação. Binários prontos para Linux, Mac e Windows.
* **ShapeKernel e LatticeLibrary.** Bibliotecas de formas e treliças da LEAP. A PicoPie traz uma versão em Python das formas paramétricas do ShapeKernel.
* **trimesh.** Leitura, escrita, inspeção e reparos simples de malha.
* **manifold3d.** Booleanos de malha com garantia de saída manifold, usados quando uma operação precisar ser feita em malha em vez de voxel, por exemplo para importar uma peça do usuário.
* **Alternativas descartadas.** CadQuery e OpenCascade foram descartados por serem baseados em fronteira e sofrerem com booleanos de formas orgânicas. O núcleo próprio da versão 0 foi descartado pelos motivos do capítulo 2.

### 7.3 Física

* **RocketCEA.** Envolve o código CEA da NASA e calcula temperatura de câmara, velocidade característica, impulso específico e propriedades dos gases.
* **CoolProp.** Propriedades termofísicas de alta precisão para água, metano, oxigênio, hidrogênio, querosene aproximado e muitos outros fluidos.
* **SciPy.** Integração de EDOs, sistemas esparsos, otimização.
* **scikit fem.** Elementos finitos leves em Python puro para condução na parede e tensões termomecânicas. Escolhido em vez do FEniCSx por instalar com pip no Windows sem compiladores.
* **OpenFOAM, offline.** CFD 3D só para calibrar correlações, rodado em máquina com mais recursos ou na nuvem.
* **Bibliotecas de referência para validar.** LREKit, Bamboo da Cambridge University Spaceflight e SLRE servem como comparação cruzada dos cálculos de refrigeração regenerativa.

### 7.4 Inteligência artificial

* **PyTorch.** Treino dos modelos de custo e substitutos. Roda na CPU para os tamanhos previstos.
* **PyTorch Geometric.** Redes neurais em grafo para avaliar redes vasculares diretamente.
* **Optuna e CMA ES.** Otimização de hiperparâmetros e busca evolutiva.
* **API do Claude com chamada de ferramentas.** Interpretação de linguagem natural para a especificação tipada, com validação Pydantic e um parser local de reserva.
* **NVIDIA Warp, opcional.** Kernels diferenciáveis para a física rápida quando houver GPU. Roda também na CPU.
* **Alternativa descartada.** JAX foi considerado para física diferenciável, mas o suporte no Windows é limitado. Fica como opção para a fase de pesquisa.

### 7.5 Serviço e interface

* **FastAPI com WebSocket.** API local que dispara jobs e transmite os quadros do crescimento ao vivo.
* **Three.js.** Visualização no navegador, como na versão 0, com carregamento de GLB comprimido por meshoptimizer.
* **Vite.** Empacotamento da interface quando ela sair do arquivo único.
* **Vercel.** Hospedagem da interface pública e da demonstração no navegador.
* **Alternativa descartada.** Electron e Tauri para aplicativo de desktop ficam para depois. O motor local com a interface no navegador entrega o mesmo resultado com menos código.

### 7.6 Dados e infraestrutura

* **Parquet e JSON.** Datasets de treino e resultados de experimentos.
* **DVC ou Git LFS.** Versionamento de datasets e pesos grandes.
* **GitHub Actions.** CI com testes, lint, testes de regressão geométrica e publicação.
* **Hydra ou TOML simples.** Configuração de experimentos com registro completo dos parâmetros.

---

## 8. Módulo 1, especificação e linguagem natural

### 8.1 Objetivo

Transformar texto livre em um objeto PartSpec válido, completo e com unidades corretas, e permitir ajustes incrementais por texto.

### 8.2 Esquema

Toda peça tem um tipo e campos específicos. Exemplos.

```python
class ColdPlateSpec(BaseModel):
    kind: Literal["cold_plate"]
    size_mm: tuple[float, float]
    thickness_mm: float = 6.0
    heat_sources: list[HeatSource]
    coolant: Fluid = Fluid.WATER_GLYCOL_30
    flow_lpm: float
    inlet: Port
    outlet: Port
    max_pressure_drop_kpa: float | None
    objective: Objective = Objective.BALANCED
    material: Material = Material.ALSI10MG

class ThrustChamberSpec(BaseModel):
    kind: Literal["thrust_chamber"]
    thrust_kn: float
    chamber_pressure_bar: float
    propellants: tuple[Propellant, Propellant]
    mixture_ratio: float | None          # se vazio, usa o ótimo do CEA
    contour: ContourMethod = ContourMethod.RAO_80
    coolant: Literal["fuel", "oxidizer"]
    cooling_direction: Literal["counterflow", "coflow"] = "counterflow"
    material: Material = Material.CUCRZR
    injector: InjectorType = InjectorType.COAXIAL_SWIRL
```

### 8.3 Interpretação

1. O texto vai para o Claude com a definição do esquema como ferramenta. O modelo devolve chamadas de ferramenta, não texto livre.
2. O resultado é validado pelo Pydantic. Se falhar, o erro volta para o modelo numa segunda tentativa.
3. Campos ausentes recebem valores padrão documentados e a interface mostra o que foi assumido.
4. Pedidos incrementais, como "mais vazão", recebem a especificação atual junto com o texto.
5. Sem conexão, o parser local por regras da versão 0 continua como reserva, e diz claramente quando não entendeu.

### 8.4 O que não fazer

* Não deixar o LLM inventar números físicos. Ele só preenche o que o usuário disse ou escolhe entre opções enumeradas.
* Não aceitar especificação fora dos limites físicos. A validação recusa, por exemplo, pressão de câmara negativa ou placa maior que a mesa da impressora.

---

## 9. Módulo 2, biblioteca de morfogênese bioinspirada

Este é o coração do Murray e a principal diferença em relação ao Noyron.

### 9.1 Regra de ouro

Cada algoritmo de crescimento tem quatro coisas documentadas.

1. O análogo biológico.
2. A equação ou regra quantitativa.
3. O problema de engenharia que ele resolve.
4. Os parâmetros expostos ao genoma.

### 9.2 Algoritmos

**Adaptação do Physarum, já existente.** O fungo reforça tubos que carregam mais fluxo e deixa os outros atrofiarem. A condutância de cada aresta evolui proporcional ao fluxo elevado a um expoente menos um termo de decaimento. Resolve a distribuição de vazão entre entrada e saída. Parâmetros são o expoente, a taxa e o decaimento.

**Resposta conduzida de Pries e Secomb, já existente.** O tecido carente libera um sinal que viaja pelos vasos para cima e para baixo, engrossando o caminho inteiro que o alimenta. Resolve a irrigação de pontos quentes isolados. Parâmetros são o ganho e o alcance do sinal.

**Lei de Murray, já existente.** O cubo do raio do vaso pai é igual à soma dos cubos dos raios dos filhos. Minimiza a soma da energia de bombeamento com o custo de volume do vaso. Usada em todos os coletores.

**Colonização de espaço, nova.** Algoritmo que reproduz nervuras de folhas e copas de árvores. Pontos de demanda atraem pontas de crescimento, que avançam em passos e se ramificam. Resolve coletores arteriais e venosos em 3D, como no motor da referência. Parâmetros são o raio de influência, o raio de remoção e o tamanho do passo.

**Crescimento sobre superfície, novo.** O Physarum e a colonização de espaço passam a operar num grafo construído sobre a malha da superfície curva, com distâncias geodésicas. Isso gera canais que seguem a parede da câmara, inclusive em hélice quando o campo de demanda favorece.

**Remodelação óssea de Wolff, nova.** O osso se adensa onde a tensão é alta e se reabsorve onde é baixa. Implementada como otimização topológica com densidade atualizada pela energia de deformação, aplicada às nervuras, flanges e pernas de suporte. Resolve a estrutura mínima que aguenta a pressão.

**Treliça trabecular, nova.** O interior do osso é uma espuma de paredes finas com densidade variável. Implementada com superfícies mínimas como giroide e diamante, renderizadas como implícitos no PicoGK, com densidade guiada pelo campo de tensão. Usada como enchimento leve e como superfície de troca térmica em trocadores.

**Filotaxia, nova.** O arranjo de sementes no girassol segue o ângulo áureo de 137,5 graus. Usada para distribuir elementos de injeção na cabeça injetora com densidade uniforme e sem alinhamentos que causem instabilidade de combustão.

**Pulmão e árvore brônquica, pesquisa.** Ramificação com preenchimento de espaço e área de troca máxima. Candidata para trocadores de calor ar líquido.

### 9.3 Representação

* Toda rede é um grafo com nós em 3D, arestas, raio por aresta, vazão por aresta e temperatura por nó.
* O grafo final é convertido em curvas B spline suaves por cadeia, com raio interpolado.
* A conversão para canais aplica a seção imprimível do capítulo 13.

### 9.4 Genoma

O genoma é um vetor de parâmetros normalizados entre zero e um, com nomes e faixas documentados. Exemplo para câmara de foguete.

```
gamma_physarum, decaimento, taxa_adaptacao,
ganho_sinal, alcance_sinal, contraste_termico,
peso_arvores, raio_influencia, raio_remocao, passo_crescimento,
fracao_volume, inclinacao_helice_preferida
```

---

## 10. Módulo 3, física

### 10.1 Camadas de fidelidade

* **Rápida.** Usada a cada passo do crescimento. Precisa rodar em milissegundos. É uma rede hidráulica com resistência de Hagen Poiseuille ou Darcy Weisbach e um balanço térmico em rede.
* **Média.** Usada para avaliar cada projeto candidato. Roda em segundos. Inclui marcha 1D do refrigerante ao longo de cada canal, correlações de convecção nos dois lados da parede e condução 2D na parede.
* **Alta.** Usada só para calibração. CFD 3D com OpenFOAM, em casos selecionados.

### 10.2 Física da câmara de foguete

1. **Combustão.** RocketCEA calcula temperatura de câmara, velocidade característica, razão de calores específicos, viscosidade e número de Prandtl do gás ao longo do bocal.
2. **Contorno.** Bocal de Rao com 80% do comprimento de um cone de 15 graus, como é prática padrão, ou cone para casos simples.
3. **Lado do gás.** Coeficiente de convecção pela correlação de Bartz, corrigido pela temperatura da parede.
4. **Lado do refrigerante.** Correlação de Gnielinski para escoamento turbulento ou Sieder Tate quando aplicável, com propriedades do CoolProp a cada estação.
5. **Parede.** Condução radial com a condutividade do material em função da temperatura. Aletas entre canais tratadas com eficiência de aleta.
6. **Marcha.** O refrigerante é integrado da saída do bocal até o injetor, em contracorrente, resolvendo temperatura, pressão e fluxo de calor em cada estação.
7. **Saídas.** Temperatura máxima da parede quente, temperatura do refrigerante na saída, queda de pressão, margem até o limite do material.

### 10.3 Física da placa fria

1. Escoamento em rede sobre o grafo de canais, com perdas em curvas e junções.
2. Convecção com correlações de canal retangular e efeito de entrada.
3. Condução 2D ou 3D na placa por volumes finitos ou elementos finitos.
4. Saídas iguais às da versão 0, agora com propriedades reais do fluido.

### 10.4 Estrutura

* Tensão térmica e de pressão por elementos finitos lineares com scikit fem na seção da parede.
* Margem de segurança contra escoamento a quente e fadiga de baixo ciclo como métrica de saída.
* A remodelação de Wolff usa essa mesma análise como sinal de crescimento.

### 10.5 Validação da física

* Comparar os resultados com LREKit, Bamboo e SLRE em casos idênticos.
* Comparar com casos publicados, como os dados do relatório NASA SP 125 e os números públicos das câmaras de 5 kN e 20 kN da LEAP 71.
* Manter um conjunto de casos de referência com tolerâncias definidas, rodados no CI.

---

## 11. Módulo 4, geometria e núcleo de voxels

### 11.1 Por que voxels esparsos

Um campo de distância com sinal guarda, em cada voxel perto da superfície, a distância até ela. Booleanos viram mínimo e máximo, offsets viram somas, e não há casos degenerados como em malhas. O OpenVDB guarda só a faixa estreita perto da superfície, então o custo cresce com a área, não com o volume da caixa. Por isso a câmara a 0,12 mm usou 207 MB e não dezenas de gigabytes.

### 11.2 Resoluções de trabalho

* 0,4 mm para prévia local rápida.
* 0,2 mm para inspeção e testes automatizados.
* 0,12 a 0,15 mm para a peça final em metal.
* 0,08 mm para resina de alta resolução, quando o tamanho permitir.

### 11.3 Operações usadas

* Cápsulas com dois raios para cada segmento de canal, que é exatamente o que a lei de Murray pede.
* Booleanos de soma e subtração para corpo, canais e componentes.
* Offset duplo e triplo para arredondar cantos e suavizar uniões, que substitui o mínimo suave da versão 0 com resultado limpo.
* Casca com espessura para gerar paredes a partir de volumes.
* Implícitos para treliças trabeculares.
* Malhas importadas para componentes vindos de fora.

### 11.4 Da rede à peça

1. Curvas suaves com raio por ponto.
2. Amostragem em segmentos com comprimento de no máximo dois voxels.
3. Cada segmento vira uma cápsula com raio inicial e final.
4. União de todos os canais num volume de canais.
5. Offset do volume de canais pela espessura de parede para criar a camisa.
6. União da camisa com o corpo e os componentes, subtração dos canais.
7. Suavização por offset duplo.
8. Malha final e exportação.

### 11.5 Interface própria

A geometria fica atrás de uma interface do próprio Murray com operações como capsule, union, subtract, offset, shell, implicit e to_mesh. A implementação padrão chama a PicoPie. Uma implementação alternativa pode chamar o PicoGK oficial em C#. Isso protege o projeto contra mudanças em bibliotecas mantidas por terceiros.

---

## 12. Módulo 5, biblioteca de componentes funcionais

Cada componente é uma função que recebe parâmetros e o contexto da peça e devolve um volume. Todos têm testes de geometria.

* **Cabeça injetora coaxial com swirl.** Elementos distribuídos por filotaxia, câmaras de distribuição alimentadas por árvore de Murray.
* **Coletor toroidal.** Anel de distribuição com seção variável para manter a velocidade constante, alimentando os canais da camisa.
* **Flange com furos.** Padrão de furos parametrizado por norma, com rebaixos e chanfros.
* **Portas.** Rosca de vedação, porta de sensor de pressão, porta de termopar, porta de ignição.
* **Pernas e nervuras.** Geradas pela remodelação de Wolff entre a câmara e a flange de base.
* **Anel de base de impressão.** Base sacrificial para fixação na mesa e ponto de corte.
* **Marcação.** Texto e número de série gravados em relevo, gerados como implícito.

---

## 13. Módulo 6, regras de manufatura aditiva

### 13.1 Processo alvo

Fusão em leito de pó a laser, em cobre CuCrZr, Inconel 718, AlSi10Mg ou Ti6Al4V. Resina SLA para protótipos visuais e testes de vazamento.

### 13.2 Regras

1. **Ângulo de sacada.** Superfícies voltadas para baixo com menos de 45 graus em relação à mesa exigem suporte. Canais internos não podem ter suporte, então usam seção em gota ou losango apontando para cima.
2. **Diâmetro mínimo.** Canais com menos de 0,8 mm em cobre tendem a entupir de pó. O limite fica no material.
3. **Parede mínima.** Entre 0,4 e 0,6 mm conforme material e espessura de camada.
4. **Remoção de pó.** Todo volume interno precisa de caminho até o exterior. Verificado por preenchimento a partir das portas.
5. **Orientação de impressão.** Escolhida para minimizar sacadas internas e altura, com o eixo da câmara vertical como padrão.
6. **Tolerância e usinagem.** Faces de vedação e roscas ganham sobremetal para usinagem posterior.

### 13.3 Verificações automáticas

* Mapa de ângulos de sacada pintado na malha.
* Detecção de cavidades fechadas.
* Espessura mínima medida por distância ao eixo medial.
* Relatório com aprovação ou lista de violações.

### 13.4 Saída para a máquina

O PicoGK exporta fatias no formato CLI, padrão de troca com impressoras de leito de pó, além de STL e 3MF.

---

## 14. Módulo 7, inteligência artificial

### 14.1 Papel da IA

A IA tem quatro funções, e só essas.

1. Entender o pedido em linguagem natural.
2. Escolher bons genomas de crescimento rapidamente.
3. Aproximar a física média quando ela for lenta demais para um laço.
4. Decidir onde rodar a próxima simulação cara, no aprendizado ativo.

### 14.2 Modelo de custo

* **Entrada.** Uma descrição do problema e um genoma. Na versão 1 a descrição é um vetor de características, como na versão 0. Na versão 2 passa a ser a própria superfície com a demanda térmica, processada por uma rede em grafo.
* **Saída.** O ranking do genoma entre candidatos para aquele problema e as métricas físicas previstas com incerteza.
* **Treino.** Todos os crescimentos simulados ficam guardados, inclusive os ruins. O alvo de ranking dentro do problema, que funcionou na versão 0, continua.
* **Incerteza.** Conjunto de cinco redes treinadas com sementes diferentes. Alta discordância dispara uma avaliação física extra.
* **Uso.** O projetista avalia milhares de genomas no modelo, pega os cinco melhores, cresce todos com a física rápida e refina o melhor com uma geração evolutiva.

Isso corrige a falha da versão 0, em que um único genoma escolhido podia travar a rede.

### 14.3 Substituto da física

* Rede em grafo sobre a rede vascular que prevê temperatura de parede e queda de pressão a partir da geometria.
* Treinada com a física média, validada contra ela em casos nunca vistos.
* Usada só para ordenar candidatos, nunca para o número final exibido ao usuário.

### 14.4 Aprendizado ativo

1. Começar com um lote de problemas aleatórios e busca evolutiva completa.
2. Treinar o modelo de custo.
3. Escolher novos problemas onde o modelo está mais incerto.
4. Rodar a busca completa neles e retreinar.
5. Parar quando o desempenho em teste estabilizar.

### 14.5 Métricas da IA

* Correlação de Spearman entre o ranking previsto e o real, por problema. A versão 0 teve 0,63 e a meta é 0,85.
* Fração de problemas em que o genoma escolhido cai no melhor quartil. A versão 0 teve 55% e a meta é 85%.
* Taxa de vitória contra o melhor convencional otimizado, com refino. A versão 0 teve 71% e a meta é 90%.
* Taxa de falha, definida como rede travada ou desconectada. A meta é zero.

### 14.6 O que a IA não faz

* Não gera geometria diretamente.
* Não substitui a física no número final.
* Não decide nada sem um baseline para comparar.

---

## 15. Módulo 8, interface e visualização

### 15.1 Dois modos

* **Modo demonstração, no navegador.** É a versão 0 evoluída, publicada na Vercel. Roda tudo no cliente em baixa resolução, para qualquer pessoa ver o conceito.
* **Modo estúdio, local.** A mesma interface conectada ao motor Python local por WebSocket. Mostra o crescimento ao vivo vindo do motor e carrega a peça final em alta resolução.

### 15.2 Funções da interface

1. Campo de texto com histórico de pedidos e desfazer.
2. Menus de peça, forma, material, acabamento e iluminação, como na versão 0.
3. Crescimento ao vivo sobre a superfície real, com mapa de calor e partículas de fluxo.
4. Comparação lado a lado com os baselines convencionais.
5. Corte com tampa de seção preenchida, feita com buffer de estêncil, como na foto de referência.
6. Mapa de violações de manufatura pintado na peça.
7. Painel de física com gráficos de temperatura e pressão ao longo do canal.
8. Exportação de STL, 3MF, VDB e relatório em PDF.

### 15.3 Desempenho da visualização

* Malhas de alta resolução são decimadas para exibição com meshoptimizer, mantendo a malha cheia só no arquivo de saída.
* Transferência em GLB comprimido.
* Nível de detalhe automático conforme a distância da câmara.
* Migração para WebGPU quando o suporte for amplo, sem pressa.

---

## 16. A build final, do texto ao arquivo de impressão

Este capítulo descreve o que acontece, com tempos estimados num notebook com processador de quatro núcleos e 8 GB de memória, ao digitar "câmara de foguete de 5 kN, metano e oxigênio líquido, 20 bar, em cobre".

1. **Interpretação, cerca de 2 s.** O Claude preenche ThrustChamberSpec. A validação confirma os limites.
2. **Combustão, menos de 1 s.** RocketCEA devolve temperatura de câmara, velocidade característica e a razão de mistura ótima. O dimensionamento calcula o diâmetro da garganta e o contorno de Rao.
3. **Superfície, cerca de 1 s.** A superfície interna da câmara vira uma malha de crescimento com cerca de 20 mil vértices.
4. **Demanda térmica, cerca de 1 s.** Bartz estima o fluxo de calor em cada vértice, com pico na garganta.
5. **Escolha do genoma, menos de 1 s.** O modelo de custo avalia 4.096 genomas e escolhe os cinco melhores.
6. **Crescimento, 5 a 15 s.** Cinco crescimentos com a física rápida, transmitidos ao vivo para a interface.
7. **Avaliação e refino, 10 a 30 s.** A física média avalia os cinco e uma geração evolutiva refina o melhor.
8. **Coletores, cerca de 2 s.** A colonização de espaço cresce as árvores arterial e venosa até o coletor toroidal e as portas.
9. **Estrutura, 10 a 30 s.** A remodelação de Wolff gera as nervuras e pernas até a flange.
10. **Geometria, 10 a 40 s.** O PicoGK monta camisa, canais em gota, coletores, injetor, flange e portas a 0,12 mm, e suaviza por offset duplo.
11. **Manufatura, cerca de 5 s.** Verificação de sacadas, cavidades e espessuras, com correção automática quando possível.
12. **Saída, cerca de 10 s.** STL, 3MF, VDB, fatias CLI e um relatório com todas as métricas, o genoma, a semente e as versões das bibliotecas.

Tempo total esperado de um a três minutos, quase todo visível ao vivo na interface.

---

## 17. Estrutura do repositório

```
murray/
  pyproject.toml
  uv.lock
  README.md
  BIBLIA.md                      este documento
  src/murray/
    spec/                        esquemas Pydantic, unidades, parser LLM e local
    morpho/                      physarum, pries_secomb, murray_law, space_colonization,
                                 surface_growth, wolff, trabecular, phyllotaxis
    physics/
      combustion/                RocketCEA, contorno de Rao
      coolant/                   CoolProp, correlações, marcha 1D
      wall/                      condução, aletas
      structure/                 scikit fem, margens
      network/                   física rápida em rede
    geometry/
      kernel.py                  interface própria do núcleo
      picogk_backend.py          implementação com PicoPie
      channels.py                curvas, seções em gota, cápsulas
      surfaces.py                superfícies de crescimento
    components/                  injetor, coletor toroidal, flange, portas, base
    manufacturing/               sacadas, pó, espessuras, orientação, exportação CLI
    ai/
      features.py
      cost_model.py
      surrogate_gnn.py
      designer.py
      active_learning.py
    pipeline/                    orquestração das etapas, cache, eventos
    api/                         FastAPI, WebSocket
    report/                      relatório PDF e JSON
  web/                           interface Three.js
  experiments/                   configurações e resultados versionados
  data/                          datasets controlados por DVC
  tests/
    unit/
    physics_reference/           casos com valores de literatura
    geometry_golden/             peças de referência com hash e métricas
    e2e/
  docs/
```

---

## 18. Dados, experimentos e reprodutibilidade

1. Todo experimento tem um arquivo de configuração com as versões do código, das bibliotecas e a semente.
2. Todo crescimento simulado é guardado com especificação, genoma, métricas e tempo de execução, em Parquet.
3. A separação entre treino e teste é feita por problema e fixada por hash, como na versão 0. Nenhum problema de teste é visto no treino.
4. Os pesos treinados levam junto o hash do dataset e o relatório de validação.
5. Cada peça exportada carrega nos metadados a versão do Murray, a especificação e a semente. Isso permite regenerar exatamente a mesma peça.

---

## 19. Testes, validação e critérios de qualidade

### 19.1 Tipos de teste

* **Unitários.** Cada função de crescimento, física e geometria.
* **Propriedade.** Conservação de massa e energia em toda rede. Lei de Murray respeitada em toda bifurcação. Malha sempre fechada e manifold.
* **Referência física.** Casos com valores conhecidos de literatura e de ferramentas abertas, com tolerância.
* **Peças douradas.** Um conjunto fixo de especificações cuja peça gerada tem volume, área e métricas guardados. Qualquer mudança acima da tolerância falha o CI e exige aprovação explícita.
* **Ponta a ponta.** Do texto ao STL, rodado a cada versão.

### 19.2 Critérios de qualidade da peça

1. Malha fechada, 2 manifold, sem autointerseção.
2. Zero cavidades sem saída.
3. Zero violações de sacada em canais internos.
4. Espessura mínima respeitada em toda a peça.
5. Desvio entre a geometria final e a rede projetada menor que meio voxel.

### 19.3 Validação física de longo prazo

1. Imprimir uma placa fria em resina e medir vazão e queda de pressão em bancada caseira.
2. Imprimir em alumínio por serviço terceirizado e medir temperatura com resistências de potência conhecida.
3. Comparar com a previsão e calibrar as correlações.

---

## 20. Desempenho, hardware e orçamento de recursos

### 20.1 Máquina atual

Dell Inspiron com Core i5 de décima geração, 8 GB de memória e vídeo integrado. Tudo no caminho principal roda na CPU. A câmara a 0,12 mm cabe na memória com folga, segundo a medição do capítulo 3.

### 20.2 Orçamentos

* Física rápida abaixo de 50 ms por passo.
* Crescimento completo abaixo de 15 s.
* Peça final abaixo de 3 minutos.
* Memória de pico abaixo de 4 GB.

### 20.3 Se houver GPU

Com um notebook com RTX 4050, a física rápida pode ir para NVIDIA Warp, o treino do substituto em grafo acelera e o aprendizado ativo roda com mais problemas. Nada no projeto depende disso.

### 20.4 Nuvem

Para gerar datasets grandes, uma máquina alugada por hora com muitos núcleos roda a busca evolutiva em paralelo. O código já é paralelo por problema, então escala linearmente.

---

## 21. Roteiro por fases com critérios de saída

Cada fase só termina quando todos os critérios de saída forem medidos e cumpridos.

### Fase 0, fundação, uma semana

* Repositório novo com a estrutura do capítulo 17, uv, ruff, mypy, CI.
* Interface de geometria com implementação PicoPie.
* Porta da física rápida e da morfogênese da versão 0 para Python, com resultados iguais aos do JavaScript.
* **Critério de saída.** A placa padrão da versão 0 gerada em Python dá o mesmo pico térmico com diferença menor que 1%, e o STL a 0,15 mm sai fechado.

### Fase 1, qualidade geométrica, duas semanas

* Conversão da rede em curvas suaves e cápsulas com raio variável.
* Suavização por offset duplo.
* Câmara enrolada construída direto em 3D no PicoGK, sem enrolar um campo plano.
* **Critério de saída.** Câmara de 5 kN a 0,12 mm sem nenhuma aresta não manifold e com superfície visivelmente lisa, comparável à referência em fotos lado a lado.

### Fase 2, crescimento sobre superfície, três semanas

* Malha de crescimento sobre a superfície curva.
* Physarum, Pries e Secomb e colonização de espaço no grafo da superfície.
* Canais helicoidais emergentes.
* **Critério de saída.** Nenhum canal em escada, e desempenho igual ou melhor que a versão 0 nas 42 placas de teste.

### Fase 3, física real de foguete, três semanas

* RocketCEA, contorno de Rao, Bartz, Gnielinski, CoolProp, marcha 1D.
* Validação cruzada com LREKit, Bamboo e SLRE.
* **Critério de saída.** Diferença menor que 10% em temperatura de parede e queda de pressão em relação às ferramentas de referência em cinco casos.

### Fase 4, componentes e manufatura, três semanas

* Injetor com filotaxia, coletor toroidal, flange, portas, base.
* Seções em gota, verificação de sacadas, cavidades e espessuras.
* Exportação CLI.
* **Critério de saída.** Uma câmara completa com todos os componentes passa em todas as verificações de manufatura.

### Fase 5, IA de segunda geração, três semanas

* Novo dataset com a física real e aprendizado ativo.
* Modelo de custo com conjunto e incerteza.
* Substituto em grafo.
* **Critério de saída.** Metas do capítulo 14.5 cumpridas em teste.

### Fase 6, estrutura e osso, duas semanas

* Análise termomecânica com scikit fem.
* Remodelação de Wolff para nervuras e pernas, treliça trabecular.
* **Critério de saída.** Margem de segurança calculada para toda peça, e massa menor que a de uma camisa sólida equivalente.

### Fase 7, estúdio local e interface, duas semanas

* FastAPI com WebSocket, interface conectada ao motor, corte com tampa, mapa de violações, relatório.
* **Critério de saída.** Do texto à peça final em menos de três minutos no notebook atual, com crescimento ao vivo.

### Fase 8, validação física, contínua

* Impressão em resina, bancada de vazão, impressão em metal por serviço, comparação com previsões.

Duração total estimada de cinco a seis meses de trabalho focado em meio período.

---

## 22. Riscos e mitigação

1. **A PicoPie é mantida pela comunidade e pode parar.** Mitigação pela interface própria de geometria e pela alternativa com PicoGK oficial em C#.
2. **A física reduzida pode errar muito em casos extremos.** Mitigação pela validação cruzada, pelos casos de referência no CI e pelo rótulo de confiança em cada número.
3. **O crescimento sobre superfície pode ficar lento.** Mitigação por grafos esparsos, solvers iterativos com pré condicionador e, se preciso, Warp.
4. **O modelo de custo pode generalizar mal para tipos novos de peça.** Mitigação pelo aprendizado ativo e pela incerteza do conjunto, que força avaliações físicas quando o modelo não sabe.
5. **Malhas muito grandes podem travar o navegador.** Mitigação pela decimação para exibição e pelo carregamento progressivo.
6. **O escopo pode explodir.** Mitigação pelos critérios de saída de cada fase e pela regra de que só entra o que tem medição.
7. **Uso indevido para fins perigosos.** O Murray projeta refrigeração e não fornece receitas de propelentes, cargas explosivas ou dados de desempenho de armamento. Pedidos fora do domínio são recusados pela validação da especificação.

---

## 23. Anti padrões, o que nunca fazer

1. Ajustar parâmetros até a peça ficar bonita sem medir o desempenho.
2. Publicar um número sem baseline otimizado ao lado.
3. Deixar a rede neural dar o número final.
4. Gerar geometria fora do núcleo de voxels para depois tentar consertar.
5. Misturar unidades sem tipo. Todo valor físico tem unidade explícita.
6. Criar dependência sem necessidade medida.
7. Commitar dataset ou pesos grandes direto no Git sem DVC ou LFS.
8. Escrever código sem teste num módulo de física.
9. Esconder falhas. Toda falha conhecida vai para a seção de limitações do README.
10. Chamar o sistema de IA que projeta foguetes sem dizer o que é física, o que é biologia e o que é aprendizado.

---

## 24. Glossário

* **CEM.** Modelo de engenharia computacional, o programa que codifica lógica de projeto.
* **SDF.** Campo de distância com sinal, negativo dentro do objeto e positivo fora.
* **OpenVDB.** Estrutura de dados esparsa para volumes, criada pela DreamWorks.
* **PicoGK.** Núcleo geométrico aberto da LEAP 71 baseado em OpenVDB.
* **PicoPie.** Biblioteca Python que dá acesso ao PicoGK.
* **Physarum.** Fungo mucilaginoso que forma redes de transporte eficientes.
* **Lei de Murray.** Regra de ramificação vascular em que o cubo do raio do pai é a soma dos cubos dos raios dos filhos.
* **Pries e Secomb.** Modelo de adaptação estrutural de microvasos por sinais metabólicos conduzidos.
* **Lei de Wolff.** O osso se adapta à carga que recebe.
* **Giroide.** Superfície mínima periódica usada em treliças leves.
* **Bartz.** Correlação para o coeficiente de convecção do gás quente num bocal de foguete.
* **Refrigeração regenerativa.** O propelente passa por canais na parede antes de ser queimado, resfriando a câmara.
* **Contorno de Rao.** Perfil de bocal em sino otimizado para empuxo.
* **Modelo de custo.** Rede que prevê o quão bom será um genoma para um problema.
* **Aprendizado ativo.** Estratégia de escolher os próximos dados de treino onde o modelo está mais incerto.

---

## 25. Referências

Núcleo geométrico e manufatura
* PicoGK, repositório oficial. https://github.com/leap71/PicoGK
* PicoGK, notas de versão, incluindo campos escalares e vetoriais e exportação CLI. https://github.com/leap71/PicoGK/releases
* PicoPie, ligação Python do PicoGK. https://pypi.org/project/picopie/
* LEAP 71 ShapeKernel. https://github.com/leap71/LEAP71_ShapeKernel
* LEAP 71 LatticeLibrary. https://github.com/leap71/LEAP71_LatticeLibrary
* Lin Kayser, Fundamentals of Computational Engineering, série sobre voxels, implícitos e funções. https://www.fabbaloo.com/news/fundamentals-of-computational-engineering-part-5-all-you-need-is-a-few-functions
* OpenVDB. https://www.openvdb.org
* Manifold, booleanos de malha com saída garantida. https://github.com/elalish/manifold

LEAP 71 e o Noyron
* Tecnologia da LEAP 71. https://leap71.com/tech/
* Teste dos motores de 20 kN. https://leap71.com/2025/12/11/leap-71-hot-fires-two-orbital-class-methalox-engines-designed-autonomously-by-noyron/
* Abordagem code first e motores de classe meganewton. https://www.voxelmatters.com/code-first-approach-by-leap-71-targets-full-scale-manufacturing-of-rocket-engines/

Física de foguete e refrigeração
* RocketCEA. https://github.com/sonofeft/RocketCEA
* CoolProp. http://www.coolprop.org
* LREKit. https://pypi.org/project/lrekit/
* Bamboo, Cambridge University Spaceflight. https://pypi.org/project/cusfbamboo/
* SLRE. https://github.com/TomAveyard/SLRE

IA e simulação
* NVIDIA Warp. https://github.com/NVIDIA/warp
* Hunyuan3D 2.1, avaliado e descartado como base. https://github.com/Tencent-Hunyuan/Hunyuan3D-2.1

Biologia
* Tero e colaboradores, Rules for Biologically Inspired Adaptive Network Design, Science, 2010.
* Pries, Secomb e Gaehtgens, Structural adaptation and stability of microvascular networks, American Journal of Physiology, 1998.
* Murray, The Physiological Principle of Minimum Work, PNAS, 1926.
* Runions e colaboradores, Modeling and visualization of leaf venation patterns, SIGGRAPH, 2005.
* Huiskes e colaboradores, Effects of mechanical forces on maintenance and adaptation of form in trabecular bone, Nature, 2000.

Versão 0 do Murray
* Site. https://murray-gen.vercel.app
* Código. https://github.com/Samuelpedroso-dev/xilema
