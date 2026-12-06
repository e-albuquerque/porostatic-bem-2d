# POROSTATIC — Poroelastoestática Linear 2D pelo Método dos Elementos de Contorno (MEC)

Código didático independente em **Fortran Moderno (Fortran 2008)** acompanhado de pipeline completo em Python para o ensino e a simulação numérica de problemas bidimensionais (**estado plano de deformação** e **estado plano de tensão**) de **Poroelastoestática Linear de Biot em Regime Estacionário** pelo **Método dos Elementos de Contorno (MEC / BEM)** com elementos constantes, formulado integralmente em variáveis reais de precisão dupla (`real64`) **sem integrais de domínio**.

O projeto fundamenta-se na teoria clássica da poroelasticidade linear de **Biot (1941)**, **Rice & Cleary (1976)**, **Detournay & Cheng (1993)** e **Cheng (2016)** combinada à formulação de contorno livre de integrais de domínio de **Rizzo & Shippy (1977)** e **Brebbia, Telles & Wrobel (1984)**, reunindo:
- Formulação puramente de contorno que explora a analogia matemática exata entre a termoelastoestática estacionária e a poroelastoestática estacionária de Biot–Darcy, convertendo exatamente o efeito volumétrico de poropressão em integrais apenas sobre $\Gamma$;
- Unificação automática entre **Estado Plano de Deformação** (`iplane = 1`, $\varepsilon_{33} = 0$) e **Estado Plano de Tensão** (`iplane = 2`, $\sigma_{33} = 0$) por meio de constantes constitutivas efetivas ($\nu_{\mathrm{eff}}$, $\lambda_{\mathrm{eff}}$, $\alpha_{\mathrm{eff}}$, $\eta_{\mathrm{eff}}$, $\beta_{\mathrm{eff}}$);
- Matriz explícita de conectividade dos elementos constantes (`conec(2, ne)`), suportando domínios simplesmente ou multiplamente conexos (**poços circulares pressurizados ou em produção, cilindros porosos vazados, galerias drenadas ou impermeáveis e placas com furos**);
- Integração analítica exata sobre o elemento singular ($i = j$), quadratura de Gauss–Legendre de 8 pontos com subdivisão adaptativa para quase-singularidades e avaliação integral completa nos pontos internos de deslocamentos $(u_1, u_2)$, poropressão $p$, fluxos de fluido de Darcy $(q_1, q_2)$ e tensor de tensões poroelásticas totais $(\sigma_{11}, \sigma_{22}, \sigma_{12})$;
- Escalonamento físico das colunas ($G$ para trações e $\kappa$ para fluxos de Darcy) aliado à equilibração bilateral por normas infinito, restrição ortogonal exata dos modos de corpo rígido em problemas autoequilibrados de tração pura (e do modo hidrostático em contornos totalmente impermeáveis) e resolução via **LAPACK (`DGESV`)** com paralelismo **OpenMP**;
- Pipeline integrado em Python (**Gmsh + meshio + NumPy + Matplotlib + Graphviz**) e caderno interativo (`RunCodes.ipynb`).

---

## Sumário

1. [Analogia Termo-Poroelástica e Formulação Teórica do MEC 2D](#1-analogia-termo-poroelástica-e-formulação-teórica-do-mec-2d)
2. [Estrutura do Repositório](#2-estrutura-do-repositório)
3. [Arquitetura Modular do Código Fortran (`porostatic.f90`)](#3-arquitetura-modular-do-código-fortran-porostaticf90)
4. [Pré-requisitos e Configuração do Ambiente](#4-pré-requisitos-e-configuração-do-ambiente)
5. [Como Criar Novos Exemplos Numéricos](#5-como-criar-novos-exemplos-numéricos)
6. [Como Compilar e Executar o Solver Fortran](#6-como-compilar-e-executar-o-solver-fortran)
7. [Validação Analítica 2D (Cilindro / Poço Vazado) e Análise dos Resultados](#7-validação-analítica-2d-cilindro--poço-vazado-e-análise-dos-resultados)
8. [Uso Interativo pelo Jupyter Notebook (`RunCodes.ipynb`)](#8-uso-interativo-pelo-jupyter-notebook-runcodesipynb)
9. [Referências Bibliográficas](#9-referências-bibliográficas)

---

## 1. Analogia Termo-Poroelástica e Formulação Teórica do MEC 2D

### 1.1 Analogia Matemática Exata entre Termoelastoestática e Poroelastoestática de Biot

Em regime estacionário (após a dissipação completa dos transientes de consolidação hidromecânica, quando $\partial (\cdot)/\partial t = 0$), as equações governantes de um meio poroso elástico linear, isotrópico, homogêneo e saturado de **Biot (1941)** são matematicamente isomorfas às equações da termoelasticidade estacionária de **Duhamel–Neumann** (**Biot, 1956**; **Geertsma, 1957**; **Norris, 1992**; **Cheng, 2016**):

| Grandeza / Lei Física | Termoelastoestática Linear 2D | Poroelastoestática Linear 2D (`POROSTATIC`) |
| :--- | :--- | :--- |
| **Potencial escalar difusivo** | Variação de temperatura $\theta = T - T_0$ | Poropressão estacionária $p$ |
| **Coeficiente de transporte** | Condutividade térmica $k_t$ | Permeabilidade hidráulica de Darcy $\kappa = k / \mu_f$ |
| **Vetor de fluxo no domínio** | Fluxo condutivo de Fourier $q_i = -k_t \theta_{,i}$ | Velocidade de filtração de Darcy $q_i = -\kappa p_{,i}$ |
| **Fluxo normal externo em $\Gamma$** | Fluxo térmico normal $q_n = -k_t \partial\theta/\partial n$ | Fluxo normal de fluido $q_n = -\kappa \partial p/\partial n$ |
| **Equação escalar estacionária** | $k_t \nabla^2\theta = 0$ | $\kappa \nabla^2 p = 0$ |
| **Tensão total constitutiva 2D** | $\sigma_{ij} = \sigma_{ij}^{e} - \gamma_t \theta \delta_{ij}$ | $\sigma_{ij} = \sigma_{ij}^{\prime} - \alpha_{\mathrm{eff}} p \delta_{ij}$ |
| **Fator de acoplamento em $\Gamma$** | $\beta_{\mathrm{eff}} = \gamma_t / (\lambda_{\mathrm{eff}} + 2G)$ | $\beta_{\mathrm{eff}} = \alpha_{\mathrm{eff}} / (\lambda_{\mathrm{eff}} + 2G) = \eta_{\mathrm{eff}} / G$ |
| **CC primária (`KODE = 0`)** | Temperatura prescrita ($\theta = 0$: isotérmico) | Poropressão prescrita ($p = 0$: contorno drenado) |
| **CC secundária (`KODE = 1`)** | Fluxo prescrito ($q_n = 0$: contorno adiabático) | Fluxo de Darcy prescrito ($q_n = 0$: contorno impermeável) |

Graças a essa correspondência exata, o acoplamento em regime estacionário é unidirecional ($p \to \mathbf{u}$): o campo de poropressão satisfaz a equação de Laplace governada pela lei de Darcy, enquanto o gradiente de poropressão atua sobre o esqueleto sólido como uma força volumétrica equivalente de infiltração, cuja integral de domínio pode ser convertida **exatamente** em integrais apenas sobre o contorno $\Gamma$.

### 1.2 Constantes Efetivas 2D: Estado Plano de Deformação vs. Estado Plano de Tensão

Considere um meio poroso isotrópico ocupando um domínio $\Omega \subset \mathbb{R}^2$ de contorno $\Gamma$ e normal unitária externa $\mathbf{n} = (n_1, n_2)$, na ausência de forças de corpo e de fontes/sumidouros internos de fluido. Adota-se a convenção clássica da mecânica dos sólidos porosos: **tensões totais de tração positivas ($\sigma_{ij} > 0$)** e **poropressão compressiva positiva ($p > 0$)**.

As propriedades físicas drenadas e hidráulicas de entrada são:
- $G$ ($\mu > 0$): módulo de cisalhamento drenado do esqueleto sólido;
- $\nu$: coeficiente de Poisson drenado ($-1 < \nu < 0{,}5$ em deformação plana; $-1 < \nu \le 0{,}5$ em tensão plana);
- $\kappa = k / \mu_f$ ($> 0$): permeabilidade hidráulica de Darcy (permeabilidade intrínseca $k$ dividida pela viscosidade dinâmica do fluido $\mu_f$);
- $\alpha_{\mathrm{biot}}$: coeficiente de tensão efetiva de Biot–Willis ($\alpha_{\mathrm{biot}} \in [0, 1]$, sendo $\alpha_{\mathrm{biot}} = 0$ o limite elástico desacoplado e $\alpha_{\mathrm{biot}} = 1$ o limite de grãos sólidos incompressíveis de Terzaghi);
- `iplane`: seletor do regime plano (`1` = estado plano de deformação; `2` = estado plano de tensão).

Partindo da lei tridimensional de tensão efetiva de Biot ($\sigma_{IJ} = \lambda \varepsilon_{KK} \delta_{IJ} + 2G \varepsilon_{IJ} - \alpha_{\mathrm{biot}} p \delta_{IJ}$, com $\lambda = 2G\nu/(1 - 2\nu)$ e $E = 2G(1 + \nu)$):
- Em **estado plano de deformação** (`iplane = 1`, $\varepsilon_{33} = 0$), tem-se diretamente $\nu_{\mathrm{eff}} = \nu$ e $\alpha_{\mathrm{eff}} = \alpha_{\mathrm{biot}}$ (com tensão axial fora do plano $\sigma_{33} = \nu(\sigma_{11} + \sigma_{22}) - (1 - 2\nu)\alpha_{\mathrm{biot}} p$);
- Em **estado plano de tensão** (`iplane = 2`, $\sigma_{33} = 0$), a eliminação algébrica de $\varepsilon_{33} = -\frac{\nu}{1 - \nu}(\varepsilon_{11} + \varepsilon_{22}) + \frac{1 - 2\nu}{2G(1 - \nu)}\alpha_{\mathrm{biot}} p$ reduz tanto a rigidez volumétrica planar quanto o acoplamento efetivo de poropressão.

Assim, definindo de forma unificada:

$$
\nu_{\mathrm{eff}} = \begin{cases} \nu, & \text{se } \mathrm{iplane} = 1 \text{ (deformação plana, } \varepsilon_{33} = 0\text{)} \cr \dfrac{\nu}{1 + \nu}, & \text{se } \mathrm{iplane} = 2 \text{ (tensão plana, } \sigma_{33} = 0\text{)} \end{cases}, \qquad \alpha_{\mathrm{eff}} = \begin{cases} \alpha_{\mathrm{biot}}, & \text{se } \mathrm{iplane} = 1 \cr \dfrac{1 - 2\nu}{1 - \nu} \alpha_{\mathrm{biot}}, & \text{se } \mathrm{iplane} = 2 \end{cases}
$$

a primeira constante de Lamé efetiva $\lambda_{\mathrm{eff}}$, o coeficiente de tensão poroelástica $\eta_{\mathrm{eff}}$ (**Rice & Cleary, 1976**; **Detournay & Cheng, 1993**) e o fator de acoplamento de contorno $\beta_{\mathrm{eff}}$ escrevem-se identicamente nos dois regimes:

$$
\lambda_{\mathrm{eff}} = \frac{2G\nu_{\mathrm{eff}}}{1 - 2\nu_{\mathrm{eff}}}, \qquad \eta_{\mathrm{eff}} = \frac{1 - 2\nu_{\mathrm{eff}}}{2(1 - \nu_{\mathrm{eff}})} \alpha_{\mathrm{eff}}, \qquad \beta_{\mathrm{eff}} = \frac{\alpha_{\mathrm{eff}}}{\lambda_{\mathrm{eff}} + 2G} = \frac{\eta_{\mathrm{eff}}}{G}
$$

As relações constitutivas poroelásticas 2D ($i, j \in \lbrace 1, 2 \rbrace$) e a lei de filtração de **Darcy** resultam em:

$$
\sigma_{ij} = \sigma_{ij}^{\prime} - \alpha_{\mathrm{eff}} p \delta_{ij}, \qquad \sigma_{ij}^{\prime} = \lambda_{\mathrm{eff}} u_{k,k} \delta_{ij} + G\left(u_{i,j} + u_{j,i}\right)
$$

$$
q_i = -\kappa p_{,i}
$$

Substituindo nas equações de equilíbrio quase-estático ($\sigma_{ij,j} = 0$) e conservação estacionária de massa de fluido ($q_{i,i} = 0$), obtêm-se as equações diferenciais governantes de **Navier–Biot** e **Darcy–Laplace**:

$$
G u_{i,jj} + \left(\lambda_{\mathrm{eff}} + G\right)u_{j,ji} - \alpha_{\mathrm{eff}} p_{,i} = 0 \qquad (i = 1, 2)
$$

$$
\kappa p_{,jj} = 0
$$

No contorno $\Gamma$, o vetor de tração poroelástica total $t_i$ e o fluxo normal externo de fluido $q_n$ são:

$$
t_i = \sigma_{ij} n_j = \sigma_{ij}^{\prime} n_j - \alpha_{\mathrm{eff}} p n_i, \qquad q_n = \mathbf{q}\cdot\mathbf{n} = -\kappa\frac{\partial p}{\partial n}
$$

### 1.3 Transformação Exata ao Contorno sem Integrais de Domínio

Aplicando o teorema da reciprocidade de Betti entre o estado poroelástico $(u_j, p, \sigma_{jk})$ e a solução fundamental elastoestática 2D de Kelvin $(U_{ij}^{\ast}, T_{ij}^{\ast})$ para uma carga concentrada unitária no ponto fonte $\boldsymbol{\xi} = (\xi_1, \xi_2)$, obtém-se inicialmente:

$$
c_{ij}(\boldsymbol{\xi}) u_j(\boldsymbol{\xi}) + \int_{\Gamma} T_{ij}^{\ast}(\boldsymbol{\xi}, \mathbf{x}) u_j(\mathbf{x})\thinspace d\Gamma = \int_{\Gamma} U_{ij}^{\ast}(\boldsymbol{\xi}, \mathbf{x}) t_j(\mathbf{x})\thinspace d\Gamma + \alpha_{\mathrm{eff}} \int_{\Omega} U_{ik,k}^{\ast}(\boldsymbol{\xi}, \mathbf{x}) p(\mathbf{x})\thinspace d\Omega
$$

Como $\alpha_{\mathrm{eff}} U_{ik,k}^{\ast} = -\frac{\beta_{\mathrm{eff}}}{2\pi}\frac{r_{,i}}{r}$ (com $\mathbf{r} = \mathbf{x} - \boldsymbol{\xi}$, $r = \lVert \mathbf{r} \rVert$ e $r_{,i} = r_i / r$), define-se o potencial harmônico auxiliar análogo ao de **Rizzo & Shippy (1977)**:

$$
\Psi_i(\boldsymbol{\xi}, \mathbf{x}) = -\frac{\beta_{\mathrm{eff}}}{4\pi} r_i\left[ \mathrm{ln}\left(\frac{r}{L_{\mathrm{scale}}}\right) - \frac{1}{2} \right], \qquad \nabla_{\mathbf{x}}^2 \Psi_i(\boldsymbol{\xi}, \mathbf{x}) = -\frac{\beta_{\mathrm{eff}}}{2\pi}\frac{r_{,i}}{r} = \alpha_{\mathrm{eff}} U_{ik,k}^{\ast}(\boldsymbol{\xi}, \mathbf{x})
$$

em que $L_{\mathrm{scale}} = 4 D_{\max}$ é o comprimento característico da malha, garantindo $r / L_{\mathrm{scale}} < 1$ em todo $\Gamma$ e evitando escalas logarítmicas degeneradas (**Yan & Sloan, 1988**). Aplicando a segunda identidade de Green a $\Psi_i$ e $p$ sobre $\Omega$ (inclusive em domínios multiplamente conexos com cavidades internas) e usando $\nabla^2 p = 0$ e $\partial p / \partial n = -q_n / \kappa$, a integral de domínio de poropressão transforma-se exatamente em integrais de contorno:

$$
\alpha_{\mathrm{eff}} \int_{\Omega} U_{ik,k}^{\ast} p\thinspace d\Omega = \int_{\Gamma} \frac{\partial \Psi_i}{\partial n} p\thinspace d\Gamma + \frac{1}{\kappa}\int_{\Gamma} \Psi_i q_n\thinspace d\Gamma
$$

### 1.4 Sistema Integral Acoplado $3 \times 3$ e Integração Analítica Singular

Agrupando os **3 graus de liberdade reais** de cada elemento constante $j = 1, \dots, N_e$:

$$
\mathbf{u} = \begin{bmatrix} u_1 \cr u_2 \cr p \end{bmatrix}, \qquad \mathbf{t} = \begin{bmatrix} t_1 \cr t_2 \cr q_n \end{bmatrix}
$$

chega-se à Equação Integral de Contorno acoplada livre de integrais de domínio:

$$
c(\boldsymbol{\xi}) \mathbf{u}(\boldsymbol{\xi}) + \int_{\Gamma} \mathbf{T}^{\ast}(\boldsymbol{\xi}, \mathbf{x}) \mathbf{u}(\mathbf{x})\thinspace d\Gamma(\mathbf{x}) = \int_{\Gamma} \mathbf{U}^{\ast}(\boldsymbol{\xi}, \mathbf{x}) \mathbf{t}(\mathbf{x})\thinspace d\Gamma(\mathbf{x})
$$

com $c(\boldsymbol{\xi}) = \frac{1}{2}$ em contorno suave e $c(\boldsymbol{\xi}) = 1$ para $\boldsymbol{\xi} \in \Omega$. Os núcleos fundamentais reais $3 \times 3$ são ($i, j \in \lbrace 1, 2 \rbrace$, $U_{3j}^{\ast} = T_{3j}^{\ast} = 0$):

$$
U_{ij}^{\ast} = \frac{1}{8\pi G(1 - \nu_{\mathrm{eff}})}\left[ (3 - 4\nu_{\mathrm{eff}})\thinspace \mathrm{ln}\left(\frac{L_{\mathrm{scale}}}{r}\right)\delta_{ij} + r_{,i} r_{,j} \right]
$$

$$
T_{ij}^{\ast} = -\frac{1}{4\pi(1 - \nu_{\mathrm{eff}})r}\left\lbrace \frac{\partial r}{\partial n}\left[ (1 - 2\nu_{\mathrm{eff}})\delta_{ij} + 2 r_{,i} r_{,j} \right] + (1 - 2\nu_{\mathrm{eff}})\left(n_i r_{,j} - n_j r_{,i}\right) \right\rbrace
$$

$$
U_{i3}^{\ast} = -\frac{\beta_{\mathrm{eff}}}{4\pi\kappa} r_i\left[ \mathrm{ln}\left(\frac{r}{L_{\mathrm{scale}}}\right) - \frac{1}{2} \right], \qquad T_{i3}^{\ast} = \frac{\beta_{\mathrm{eff}}}{4\pi}\left\lbrace n_i\left[ \mathrm{ln}\left(\frac{r}{L_{\mathrm{scale}}}\right) - \frac{1}{2} \right] + r_{,i} \frac{\partial r}{\partial n} \right\rbrace
$$

$$
U_{33}^{\ast} = \frac{1}{2\pi\kappa}\thinspace \mathrm{ln}\left(\frac{r}{L_{\mathrm{scale}}}\right), \qquad T_{33}^{\ast} = -\frac{1}{2\pi r}\frac{\partial r}{\partial n}
$$

Sobre o elemento retilíneo singular $\Gamma_i$ de comprimento $L_i = 2a$ e tangente unitária $\mathbf{s} = (s_1, s_2)$ (onde $\partial r / \partial n \equiv 0$, $r = \lvert \tau \rvert$ e $\mathrm{PV}\int_{-a}^{+a} \tau^{-1}\thinspace d\tau = 0$), todas as submatrizes diagonais ($i = j$) são integradas analiticamente em forma fechada:

$$
G_{ij}^{ii} = \frac{a}{4\pi G(1 - \nu_{\mathrm{eff}})}\left\lbrace (3 - 4\nu_{\mathrm{eff}})\left[ 1 - \mathrm{ln}\left(\frac{a}{L_{\mathrm{scale}}}\right) \right]\delta_{ij} + s_i s_j \right\rbrace, \qquad H_{ij}^{ii} = \frac{1}{2}\delta_{ij}
$$

$$
G_{i3}^{ii} = 0, \qquad H_{i3}^{ii} = \frac{\beta_{\mathrm{eff}} a n_i}{2\pi}\left[ \mathrm{ln}\left(\frac{a}{L_{\mathrm{scale}}}\right) - \frac{3}{2} \right], \qquad G_{33}^{ii} = \frac{a}{\pi\kappa}\left[ \mathrm{ln}\left(\frac{a}{L_{\mathrm{scale}}}\right) - 1 \right], \qquad H_{33}^{ii} = \frac{1}{2}
$$

Após a montagem de $\mathbf{H}\mathbf{u} = \mathbf{G}\mathbf{t}$, aplicam-se os códigos `KODE` (`0` = primária prescrita; `1` = secundária prescrita) com escalonamento físico das incógnitas secundárias ($t_i / G$ e $q_n / \kappa$), tornando o condicionamento algébrico independente da ordem de grandeza de $G$ e $\kappa$. Nos pontos internos $\boldsymbol{\xi} \in \Omega$, diferenciam-se analiticamente os núcleos em relação a $(\xi_1, \xi_2)$ para obter os fluxos internos de Darcy $q_l(\boldsymbol{\xi}) = -\kappa \partial p/\partial \xi_l$, o gradiente $\partial u_k/\partial \xi_l$ e o tensor de tensões totais $\sigma_{ij}(\boldsymbol{\xi})$.

---

## 2. Estrutura do Repositório

| Arquivo | Função no Projeto |
| :--- | :--- |
| `porostatic.f90` | Solver didático do MEC poroelastoestático 2D em Fortran 2008 (`real64` + OpenMP + LAPACK `DGESV`). |
| `Makefile` | Automação multiplataforma de compilação, execução e limpeza (Windows/MSYS2, Linux, macOS e Colab). |
| `cilindro.geo` | Geometria 2D padrão (cilindro espesso vazado / poço circular $a \le r \le b$) no Gmsh. |
| `input_data.py` | **Arquivo central de entrada do problema** (propriedades drenadas/hidráulicas, `iplane`, CCs e pontos internos). |
| `gen_mesh.py` | Gera automaticamente a malha `.msh` via API Python do Gmsh a partir do `.geo`. |
| `preproc.py` | Lê o `.msh`, orienta automaticamente as normais externas (inclusive em poços/cavidades), gera `malha_cc.png` e grava `porostatic2d.dat`. |
| `posproc.py` | Lê `bound_results.dat` e `intern_results.dat`, avalia a solução analítica exata de Darcy–Biot–Lamé e gera `campos_poroelasticos.png` e `validacao_cilindro_2d.png`. |
| `flowchart.py` | Gera o fluxograma didático da arquitetura do solver (`diagrama_graphviz.png`). |
| `RunCodes.ipynb` | Caderno Jupyter interativo integrando geometria, pré-processamento, compilação, execução e pós-processamento. |
| `requirements.txt` | Dependências Python (`numpy`, `matplotlib`, `meshio`, `gmsh`, `graphviz`, `ipykernel`, `nbclient`, `nbformat`). |

---

## 3. Arquitetura Modular do Código Fortran (`porostatic.f90`)

O código `porostatic.f90` está organizado em **5 módulos independentes** e um programa principal enxuto:

1. **`poro_kinds_mod`**: Precisão dupla (`dp = real64`), unidades padrão de entrada/saída e constantes geométricas ($\pi, 2\pi, 4\pi, 8\pi$).
2. **`poro_types_mod`**: Tipos derivados `poro_material_t` (parâmetros de entrada $G, \nu, \kappa, \alpha_{\mathrm{biot}}$, flag `iplane` e constantes efetivas $E, \nu_{\mathrm{eff}}, \lambda_{\mathrm{eff}}, \alpha_{\mathrm{eff}}, \eta_{\mathrm{eff}}, \beta_{\mathrm{eff}}$) e `poro_problem_t` (pontos extremos, matriz explícita `conec(2, ne)`, nós médios, normais externas, comprimentos, vetores `kode` e `bc`, escala `l_scale` e pontos internos).
3. **`poro_solver_mod`**:
   - `solve_real_system`: equilibração bilateral de linhas e colunas por norma infinito seguida de fatoração LU com pivoteamento parcial via `DGESV` (LAPACK);
   - `solve_poroelastic_system`: identifica automaticamente modos livres de corpo rígido (em problemas de tração prescrita em todo $\Gamma$) e/ou modo hidrostático livre (quando $q_n$ é prescrito em todo $\Gamma$), impondo ortogonalidade integral via multiplicadores de Lagrange em chamada única ao `DGESV`.
4. **`poro_bem_mod`**:
   - `init_material_constants` e `compute_boundary_geometry`;
   - `fundamental_kernels_2d` e `internal_gradient_kernels_2d`: soluções fundamentais 2D de Kelvin, Laplace/Darcy e Biot/Rizzo–Shippy e suas derivadas analíticas exatas em relação a $\boldsymbol{\xi}$;
   - `integrate_off_diagonal_element`: quadratura de Gauss–Legendre de 8 pontos com subdivisão adaptativa (1, 4 ou 8 sub-segmentos no contorno; 2, 6 ou 12 nos pontos internos);
   - `integrate_singular_element`: integração analítica fechada exata sobre o elemento singular ($i = j$);
   - `assemble_gh_matrices`, `apply_boundary_conditions` e `recover_boundary_and_internal`: montagem e avaliação paralelas com OpenMP.
5. **`poro_io_mod`**: Leitura/eco formatado de `porostatic2d.dat`, gravação do relatório completo em `saidaPoroEstatica.dat` (com checagens globais $\int_{\Gamma} t_i\thinspace d\Gamma$, momento resultante e conservação hidráulica $\int_{\Gamma} q_n\thinspace d\Gamma$) e exportação tabular em `bound_results.dat` e `intern_results.dat`.
6. **`program porostatic`**: Coordena o fluxo de ponta a ponta e aceita caminhos customizados por argumentos de linha de comando.

---

## 4. Pré-requisitos e Configuração do Ambiente

### 4.1 Compilador Fortran e Ferramentas Nativas
- **`gfortran`** (suporte a Fortran 2008 e OpenMP)
- **Bibliotecas `LAPACK` e `BLAS`**
- **GNU Make** (`mingw32-make` no Windows / `make` no Linux e macOS)
- **Graphviz** (`dot`, utilizado por `flowchart.py`)

**No Windows (MSYS2 UCRT64):**
```bash
pacman -S mingw-w64-ucrt-x86_64-gcc-fortran mingw-w64-ucrt-x86_64-lapack mingw-w64-ucrt-x86_64-make mingw-w64-ucrt-x86_64-graphviz
```

**No Ubuntu / Debian / Google Colab:**
```bash
sudo apt-get update && sudo apt-get install -y gfortran liblapack-dev libblas-dev make graphviz
```

### 4.2 Ambiente Virtual Python (`.venv`)

**Windows (PowerShell):**
```powershell
py -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

**Linux / macOS:**
```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

---

## 5. Como Criar Novos Exemplos Numéricos

A filosofia do projeto separa dados geométricos/físicos da lógica numérica: para simular qualquer novo problema poroelastoestático 2D, basta editar **apenas dois arquivos**:
1. `<nome>.geo` (geometria 2D e curvas físicas `Physical Curve` no Gmsh);
2. `input_data.py` (propriedades do meio poroso, `iplane`, condições de contorno e pontos internos).

### Passo 5.1 — Geometria no Gmsh (ex.: Placa Porosa com Poço / Galeria Circular)

Defina sempre `Plane Surface` e `Physical Surface` no `.geo`. O `preproc.py` usa os triângulos adjacentes da malha 2D para orientar automaticamente todos os elementos de contorno com normal externa apontando para **fora** do sólido poroso (sentido anti-horário no contorno externo e sentido horário nos furos, poços ou galerias internas):

```geo
ref_ext  = 0.25;
ref_poco = 0.10;
L = 4.0;
R = 0.4;

// Contorno quadrado externo do reservatorio / macico
Point(1) = {0, 0, 0, ref_ext};
Point(2) = {L, 0, 0, ref_ext};
Point(3) = {L, L, 0, ref_ext};
Point(4) = {0, L, 0, ref_ext};
Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};
Line Loop(1) = {1, 2, 3, 4};

// Poco circular interno
Point(5) = {L/2,     L/2,     0, ref_poco};
Point(6) = {L/2 + R, L/2,     0, ref_poco};
Point(7) = {L/2,     L/2 + R, 0, ref_poco};
Point(8) = {L/2 - R, L/2,     0, ref_poco};
Point(9) = {L/2,     L/2 - R, 0, ref_poco};
Circle(5) = {6, 5, 7};
Circle(6) = {7, 5, 8};
Circle(7) = {8, 5, 9};
Circle(8) = {9, 5, 6};
Line Loop(2) = {5, 6, 7, 8};

Plane Surface(1) = {1, 2};

Physical Curve("bottom")   = {1};
Physical Curve("right")    = {2};
Physical Curve("top")      = {3};
Physical Curve("left")     = {4};
Physical Curve("wellbore") = {5, 6, 7, 8};
Physical Surface("surf1")  = {1};
```

### Passo 5.2 — Condições de Contorno Mecânicas, Hidráulicas e Estados Planos em `input_data.py`

Cada grupo `Physical Curve` do `.geo` deve constar no dicionário `bound_cond` com seus 3 graus de liberdade:

| Grau de Liberdade | Chave do Tipo | Código `0` (Primária Prescrita) | Código `1` (Secundária Prescrita) | Chave do Valor |
| :--- | :--- | :--- | :--- | :--- |
| **Mecânico $x_1$** | `'type_x'` | Deslocamento $u_1$ prescrito | Tração poroelástica total $t_1$ prescrita | `'value_x': float` |
| **Mecânico $x_2$** | `'type_y'` | Deslocamento $u_2$ prescrito | Tração poroelástica total $t_2$ prescrita | `'value_y': float` |
| **Hidráulico (Darcy)** | `'type_p'` | Poropressão $p$ prescrita (`0.0` = contorno drenado) | Fluxo normal externo $q_n = -\kappa \partial p/\partial n$ prescrito (`0.0` = contorno impermeável) | `'value_p': float` |

Exemplos práticos de modelagem física em geomecânica e meios porosos:
- **Contorno livre e drenado** (ex.: superfície permeável exposta à pressão atmosférica): `'type_x': 1, 'value_x': 0.0, 'type_y': 1, 'value_y': 0.0, 'type_p': 0, 'value_p': 0.0`.
- **Contorno impermeável / não-drenado** (ex.: selo rochoso ou revestimento metálico de poço): `'type_p': 1, 'value_p': 0.0`.
- **Parede de poço pressurizado sem revestimento (open-hole)** submetida à pressão de fluido $p_w$ que atua tanto nos poros quanto como compressão normal total sobre a parede ($\mathbf{t} = -p_w \mathbf{n}$): em uma face plana, prescreva $t_i = -p_w n_i$ e `'type_p': 0, 'value_p': p_w`; em um ensaio com tela permeável desacoplada mecanicamente (permeâmetro radial), use $t_1 = t_2 = 0$ e `'type_p': 0, 'value_p': p_w`.
- **Sinal do fluxo normal $q_n$:** como $\mathbf{n}$ aponta sempre para **fora** do meio poroso, $q_n > 0$ representa fluido **saindo** do domínio sólido (exfiltração / produção para dentro de uma cavidade) e $q_n < 0$ representa fluido **entrando** no domínio sólido (injeção).
- **Estado Plano de Deformação vs. Tensão:** selecione `iplane = 1` para estruturas longas na direção $x_3$ (poços profundos, túneis, barragens de terra/concreto) ou `iplane = 2` para lâminas/discos porosos finos com faces laterais livres ($\sigma_{33} = 0$).
- **Caso limite desacoplado:** definindo `alpha_biot = 0.0`, o sistema reduz-se exatamente à elastoestática clássica desacoplada da infiltração estacionária de Darcy.
- **Pontos internos (`int_points`):** posicione os pontos internos a uma distância $d \gtrsim L_{\mathrm{elem}}$ do contorno para evitar oscilações de quase-singularidade na avaliação das tensões. Para geometrias gerais sem solução analítica de cilindro, ajuste `compare_analytical = False`.

### Passo 5.3 — Formato do Arquivo Gerado (`porostatic2d.dat`)

Ao executar `python preproc.py`, geram-se `malha_cc.png` e `porostatic2d.dat` com 8 blocos reais sequenciais:
1. `TITLE` — título descritivo do problema (até 80 caracteres);
2. `NP  NE  LN  IPLANE` — nº de pontos extremos, nº de elementos constantes, nº de pontos internos e flag plana (`1` ou `2`);
3. `G  NU  KAPPA  ALPHA_BIOT` — 4 propriedades físicas drenadas/hidráulicas;
4. `X(I)  Y(I)` ($I = 1 \dots NP$) — coordenadas dos pontos extremos;
5. `N1(J)  N2(J)` ($J = 1 \dots NE$) — conectividade explícita 1-based;
6. `KODE_X  BC_X  KODE_Y  BC_Y` ($J = 1 \dots NE$) — condições de contorno mecânicas (`0` = $u_i$, `1` = $t_i$);
7. `KODE_P  BC_P` ($J = 1 \dots NE$) — condições de contorno hidráulicas (`0` = $p$, `1` = $q_n$);
8. `CX(K)  CY(K)` ($K = 1 \dots LN$, se `LN > 0`) — coordenadas dos pontos internos.

---

## 6. Como Compilar e Executar o Solver Fortran

**No Windows (PowerShell):**
```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
mingw32-make info    # Exibe sistema detectado, compilador, flags e bibliotecas
mingw32-make         # Compila porostatic.exe com -O3 -fopenmp -Wall -Wextra -std=f2008
mingw32-make run     # Executa porostatic.exe usando porostatic2d.dat
```

**No Linux / macOS / Google Colab:**
```bash
make info
make
make run
```

Também é possível passar nomes personalizados de entrada e saída via linha de comando e controlar o número de threads OpenMP:
```powershell
$env:OMP_NUM_THREADS = 4
.\porostatic.exe poco_placa.dat saida_poco.dat bound_poco.dat intern_poco.dat
```

---

## 7. Validação Analítica 2D (Cilindro / Poço Vazado) e Análise dos Resultados

### 7.1 Solução Analítica Exata de Darcy–Biot–Lamé ($a \le r \le b$)

No exemplo padrão (`cilindro.geo`, $a = 1{,}0\thinspace \mathrm{m}$, $b = 2{,}0\thinspace \mathrm{m}$, `iplane = 1`, $128$ elementos constantes: $48$ internos e $80$ externos), modela-se um cilindro espesso vazado de rocha porosa (propriedades típicas do arenito de Berea: $G = 6000\thinspace \mathrm{MPa}$, $\nu = 0{,}20$, $\kappa = 1{,}0 \times 10^{-4}\thinspace \mathrm{m^2/(MPa\cdot s)}$, $\alpha_{\mathrm{biot}} = 0{,}80$, resultando em $\eta_{\mathrm{eff}} = 0{,}30$) livre de trações totais em $r = a$ e $r = b$, submetido a $p(a) = p_a = 10\thinspace \mathrm{MPa}$ e face externa drenada $p(b) = p_b = 0\thinspace \mathrm{MPa}$ ($\Delta p = p_a - p_b$).

A integração exata das equações axissimétricas de Darcy e Navier–Biot fornece a solução analítica fechada válida tanto para `iplane = 1` quanto para `iplane = 2`:

$$
p(r) = p_b + \Delta p \frac{\mathrm{ln}(b / r)}{\mathrm{ln}(b / a)}, \qquad q_r(r) = -\kappa\frac{dp}{dr} = \frac{\kappa \Delta p}{r\thinspace \mathrm{ln}(b / a)}
$$

$$
u_r(r) = \beta_{\mathrm{eff}}\left[ \frac{1}{r} I_p(r) + \frac{(1 - 2\nu_{\mathrm{eff}})r + a^2 / r}{b^2 - a^2} I_p(b) \right], \qquad I_p(r) = \int_a^r p(\rho) \rho\thinspace d\rho
$$

$$
\sigma_{rr}(r) = -\eta_{\mathrm{eff}} \Delta p\left[ \frac{\mathrm{ln}(b / r)}{\mathrm{ln}(b / a)} - \frac{a^2}{b^2 - a^2}\left(\frac{b^2}{r^2} - 1\right) \right]
$$

$$
\sigma_{\theta\theta}(r) = -\eta_{\mathrm{eff}} \Delta p\left[ \frac{\mathrm{ln}(b / r) - 1}{\mathrm{ln}(b / a)} + \frac{a^2}{b^2 - a^2}\left(\frac{b^2}{r^2} + 1\right) \right]
$$

e tensões efetivas de Biot $\sigma_{rr}^{\prime}(r) = \sigma_{rr}(r) + \alpha_{\mathrm{eff}} p(r)$ e $\sigma_{\theta\theta}^{\prime}(r) = \sigma_{\theta\theta}(r) + \alpha_{\mathrm{eff}} p(r)$. Note o significado físico geomecânico clássico (**Detournay & Cheng, 1993**; **Cheng, 2016, Cap. 7**): embora a tensão circunferencial **total** na parede interna ($r = a$) seja compressiva ($\sigma_{\theta\theta}(a) = -3{,}65\thinspace \mathrm{MPa}$), a tensão circunferencial **efetiva** sentida pelo esqueleto sólido é fortemente trativa ($\sigma_{\theta\theta}^{\prime}(a) = +4{,}35\thinspace \mathrm{MPa}$), explicando a iniciação de fraturamento hidráulico por infiltração radial.

Com $128$ elementos constantes e $19$ pontos internos ao longo do raio oblíquo $\varphi = 30^\circ$, todos os erros relativos na norma $L_2$ entre o `POROSTATIC` e a solução analítica exata ficam abaixo de $0{,}85$%:
- $u_r(r)$ nos pontos internos: **$0{,}15$%** (e $0{,}66$% no contorno);
- $q_r(r)$ nos pontos internos: **$0{,}16$%** (e $0{,}28$% no contorno);
- $p(r)$ nos pontos internos: **$0{,}34$%**;
- $\sigma_{\theta\theta}(r)$ nos pontos internos: **$0{,}48$%**;
- $\sigma_{rr}(r)$ normalizado nos pontos internos: **$0{,}85$%**.

### 7.2 Arquivos Tabulares e Gráficos Gerados (`posproc.py`)

Ao executar `python posproc.py`, são salvas automaticamente figuras em alta resolução (`300 dpi`, backend não-interativo `Agg`):
1. **`campos_poroelasticos.png`** *(painel geral $2 \times 2$ válido para qualquer geometria)*: contorno indeformado vs. deformado colorido por $p$ com vetores internos de velocidade de filtração $\mathbf{q}$, componentes de deslocamento $(u_1, u_2, \lVert\mathbf{u}\rVert)$, poropressão $p$ e fluxo normal $q_n$ no contorno, e componentes cartesianas $(\sigma_{11}, \sigma_{22}, \sigma_{12})$ nos pontos internos.
2. **`validacao_cilindro_2d.png`** *(painel $2 \times 3$ quando `compare_analytical = True`)*: confronto direto entre o MEC 2D e as expressões exatas para $p(r)$, $q_r(r)$, $u_r(r)$, tensões polares totais $(\sigma_{rr}, \sigma_{\theta\theta})$ e efetiva $\sigma_{\theta\theta}^{\prime}$, componentes cartesianas $(\sigma_{11}, \sigma_{22}, \sigma_{12})$ em $\varphi = 30^\circ$ e simetria circunferencial de $u_r$ nos $128$ nós de contorno.

Os arquivos numéricos gerados pelo solver podem ser lidos diretamente com `numpy.loadtxt(..., comments='#')`:
- **`bound_results.dat`** ($12$ colunas): `elem  xm  ym  nx  ny  length  u1  u2  p  t1  t2  qn`
- **`intern_results.dat`** ($11$ colunas): `pt  x  y  u1  u2  p  q1  q2  sigma11  sigma22  sigma12`
- **`saidaPoroEstatica.dat`**: relatório textual completo com eco dos dados e parâmetros efetivos, tabelas de contorno/domínio e balanço integral global de forças, momento e fluxo líquido de fluido sobre $\Gamma$.

Para análises de plastificação ou ruptura de rochas e solos em pós-processamento, recupere primeiro o tensor de tensões efetivas de Biot nos pontos internos ($\sigma_{11}^{\prime} = \sigma_{11} + \alpha_{\mathrm{eff}} p$, $\sigma_{22}^{\prime} = \sigma_{22} + \alpha_{\mathrm{eff}} p$, $\sigma_{12}^{\prime} = \sigma_{12}$) e avalie as tensões efetivas principais no plano:

$$
\sigma_{1,2}^{\prime} = \frac{\sigma_{11}^{\prime} + \sigma_{22}^{\prime}}{2} \pm \sqrt{\left(\frac{\sigma_{11}^{\prime} - \sigma_{22}^{\prime}}{2}\right)^2 + \left(\sigma_{12}^{\prime}\right)^2}
$$

---

## 8. Uso Interativo pelo Jupyter Notebook (`RunCodes.ipynb`)

Abra `RunCodes.ipynb` no VS Code ou Jupyter Lab selecionando o interpretador Python do ambiente `.venv`:
1. A célula inicial configura e verifica automaticamente os pacotes do `.venv`;
2. Edite livremente as células `%%writefile cilindro.geo` e `%%writefile input_data.py` para explorar novas geometrias, razões de raios, estados planos (`iplane = 1, 2`) ou condições drenadas vs. impermeáveis;
3. Execute as células em sequência para gerar o fluxograma (`diagrama_graphviz.png`), a malha e condições de contorno (`malha_cc.png`), compilar e executar o `porostatic` e inspecionar `campos_poroelasticos.png` e `validacao_cilindro_2d.png`.

---

## 9. Referências Bibliográficas

1. **Biot, M. A.** (1941). General theory of three-dimensional consolidation. *Journal of Applied Physics*, 12(2), 155–164.
2. **Rice, J. R., & Cleary, M. P.** (1976). Some basic stress diffusion solutions for fluid-saturated elastic porous media with compressible constituents. *Reviews of Geophysics and Space Physics*, 14(2), 227–241.
3. **Detournay, E., & Cheng, A. H.-D.** (1993). Fundamentals of poroelasticity. In C. Fairhurst (Ed.), *Comprehensive Rock Engineering: Principles, Practice and Projects*, Vol. 2 (pp. 113–171). Pergamon Press, Oxford.
4. **Cheng, A. H.-D.** (2016). *Poroelasticity*. Theory and Applications of Transport in Porous Media, Vol. 27. Springer International Publishing.
5. **Cheng, A. H.-D., & Detournay, E.** (1988). A direct boundary element method for plane strain poroelasticity. *International Journal for Numerical and Analytical Methods in Geomechanics*, 12(5), 551–572.
6. **Cleary, M. P.** (1977). Fundamental solutions for a fluid-saturated porous solid. *International Journal of Solids and Structures*, 13(9), 785–806.
7. **Rizzo, F. J., & Shippy, D. J.** (1977). An advanced boundary integral equation method for three-dimensional thermoelasticity. *International Journal for Numerical Methods in Engineering*, 11(11), 1753–1768.
8. **Brebbia, C. A., Telles, J. C. F., & Wrobel, L. C.** (1984). *Boundary Element Techniques: Theory and Applications in Engineering*. Springer-Verlag, Berlin & New York.
9. **Yan, Y., & Sloan, I. H.** (1988). On integral equations of the first kind with logarithmic kernels. *Journal of Integral Equations and Applications*, 1(4), 549–579.
