# FFT: afinador digital em C

Programa de terminal que **escuta o microfone**, usa a **Transformada Rápida de Fourier (FFT)** para descobrir a frequência do som e mostra a **nota musical** correspondente e o **desvio de afinação** em *cents*.

O projeto tem dois objetivos: ser um afinador funcional e servir de material de estudo. O código é curto, a FFT é implementada do zero (sem biblioteca de FFT) e a matemática por trás dele está explicada neste documento.

```text
Ouvindo... (Ctrl+C para sair)
  446.40 Hz  ->  La  4  (+25 cents)
```

Leitura da saída: o som tem 446,40 Hz, que é a nota Lá da 4ª oitava, só que 25 cents mais aguda que o Lá 4 padrão (440 Hz).

## Sumário

- [Como usar](#como-usar)
- [Parte 1: O código](#parte-1-o-código)
- [Parte 2: A matemática da FFT](#parte-2-a-matemática-da-fft)
- [Testes realizados](#testes-realizados)
- [Referências](#referências)

## Como usar

### Requisitos

- Compilador C (`gcc` ou `clang`) e `make`
- [PortAudio](http://www.portaudio.com), biblioteca multiplataforma de áudio usada para ler o microfone
- Um microfone

### Instalação das dependências

**Linux (Ubuntu/Debian)**

```bash
sudo apt install build-essential portaudio19-dev
```

**macOS** (com [Homebrew](https://brew.sh) e as ferramentas de linha de comando do Xcode)

```bash
brew install portaudio
```

**Windows**: instale o [MSYS2](https://www.msys2.org), abra o terminal "UCRT64" e execute:

```bash
pacman -S make mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-portaudio
```

### Compilar e executar

```bash
make          # compila e gera o executável "afinador"
./afinador    # executa (ou: make run)
```

Sem o `make`, o comando direto é `gcc afinador.c -o afinador -lportaudio -lm` (no macOS, acrescente `$(pkg-config --cflags --libs portaudio-2.0)`). Para apagar o executável, use `make clean`.

Para testar, assobie ou toque um tom de 440 Hz (existem geradores de tom gratuitos na internet e em aplicativos): deve aparecer `La 4` com o desvio próximo de 0 cents. Em silêncio, a linha não é atualizada (a última nota continua na tela). Ctrl+C encerra.

### Como ler a saída

| Campo | Significado |
|---|---|
| `446.40 Hz` | frequência fundamental detectada |
| `La` | nota: Do, Do#, Re, Re#, Mi, Fa, Fa#, Sol, Sol#, La, La#, Si (`#` = sustenido; o programa escreve sem acentos) |
| `4` | oitava (La 4 = 440 Hz; cada oitava acima dobra a frequência) |
| `+25 cents` | desvio em relação à nota exata. 100 cents = 1 semitom. Positivo: som mais agudo que a nota; negativo: mais grave; perto de 0: afinado |

Outro exemplo: `432.44 Hz  ->  La  4  (-30 cents)` é um Lá 4 um pouco grave, 30 cents abaixo dos 440 Hz.

## Parte 1: O código

### 1.1 O caminho do som até a nota

```text
 microfone ─► blocos de 2048 amostras ─► janela deslizante de 8192 amostras
                                                      │
   ┌──────────────────────────────────────────────────┘
   ▼
 remove nível DC ─► é silêncio? ─► janela de Hann ─► FFT ─► módulo |X[k]|
                                                               │
   ┌───────────────────────────────────────────────────────────┘
   ▼
 pico entre 50 e 4000 Hz ─► correção de harmônicos ─► interpolação parabólica
                                                               │
                                                               ▼
                     frequência (Hz) ─► nota, oitava e cents ─► terminal
```

### 1.2 Parâmetros

Ficam no começo de `afinador.c` e determinam o comportamento do programa.

| Constante | Valor | Significado |
|---|---|---|
| `FS` | 44100 | taxa de amostragem: amostras de áudio por segundo (padrão de CD) |
| `N` | 8192 | amostras analisadas de cada vez (potência de 2, exigência da FFT usada) |
| `HOP` | 2048 | amostras novas lidas a cada análise |
| `FMIN`, `FMAX` | 50 e 4000 Hz | faixa em que se procura a nota |
| `LIMIAR` | 0,005 | nível RMS mínimo; abaixo disso o som é tratado como silêncio |

Consequências desses valores:

- Cada análise enxerga `N / FS` ≈ **0,186 s** de som.
- Uma nova análise acontece a cada `HOP / FS` ≈ **46 ms** (cerca de 21 por segundo), e análises consecutivas compartilham 75% das amostras.
- Duas posições vizinhas do espectro ficam separadas por `FS / N` ≈ **5,38 Hz**. A [seção 2.6](#26-resolução-e-tempo-um-compromisso) explica por que isso importa e a [seção 2.9](#29-do-espectro-à-nota) mostra como o programa consegue precisão muito melhor que esse valor. Como a janela de Hann alarga cada pico, dois tons só são distinguidos se estiverem separados por algumas posições (da ordem de 10 a 20 Hz).

### 1.3 `main()`: captura e janela deslizante

O programa abre o microfone padrão do sistema com 1 canal de entrada, amostras `float` entre −1 e 1, e lê o áudio em blocos de `HOP` amostras. A leitura é bloqueante: a chamada só retorna quando o bloco inteiro chegou.

Para analisar sempre as últimas `N` amostras, o vetor `janela` (um buffer deslizante, que não deve ser confundido com a janela de Hann da etapa 3) funciona como uma fila:

```c
/* descarta as HOP amostras mais antigas */
for (int i = 0; i < N - HOP; i++) janela[i] = janela[i + HOP];
/* anexa as HOP amostras novas no fim */
for (int i = 0; i < HOP; i++) janela[N - HOP + i] = novo[i];
```

Se o sistema entregar dados mais rápido do que o programa lê (`paInputOverflowed`), o programa segue em frente. Qualquer outro erro da PortAudio encerra a execução com uma mensagem e código de saída 1.

### 1.4 `detecta_freq()`: o coração do programa

Recebe as `N` amostras e devolve a frequência fundamental em Hz (ou 0 se não houver som). Os passos são:

1. **Remover o nível DC.** Subtrai a média das amostras, que é o nível DC (um valor constante somado ao sinal). Ele viraria energia em 0 Hz e atrapalharia a análise.
2. **Detectar silêncio.** Calcula o valor RMS (raiz da média dos quadrados das amostras, uma medida do volume); se ficar abaixo de `LIMIAR`, devolve 0 e nada é mostrado. Isso evita "inventar" notas a partir do ruído de fundo.
3. **Aplicar a janela de Hann.** Suaviza as bordas do trecho para reduzir o *vazamento espectral* ([seção 2.5](#25-janelamento-e-vazamento-espectral)).
4. **Calcular a FFT e o módulo.** Cada posição `k` do espectro (também chamada de *bin*) corresponde à frequência `k · FS / N`, e `mag[k]` é a intensidade dela. Só as `N/2` primeiras posições são usadas, porque a segunda metade é um espelho da primeira ([seção 2.3](#23-a-transformada-discreta-de-fourier-dft)).
5. **Achar o pico.** Procura o maior valor de `mag[k]` entre as posições 9 e 743, que correspondem aproximadamente a 50 Hz e 4000 Hz.
6. **Corrigir harmônicos.** Um instrumento gera, além da nota (fundamental), múltiplos dela (harmônicos), e às vezes um harmônico é mais forte que a fundamental. Por isso, para `d` = 5, 4, 3 e 2, o programa olha em torno da posição `pico / d`. Se houver ali um máximo local com pelo menos 20% da altura do pico principal, ele é adotado como a fundamental. Começar pelo maior divisor faz o programa preferir a candidata mais grave que passe nesse critério. Como só se testam divisores até 5, um pico dominante a partir do 6º harmônico não é corrigido.
7. **Interpolar.** O pico verdadeiro quase nunca cai exatamente sobre uma posição do espectro. Uma parábola ajustada ao pico e a seus dois vizinhos (em escala logarítmica) estima a posição fracionária `k + δ`, e a frequência final é `(k + δ) · FS / N`. A dedução está na [seção 2.9](#29-do-espectro-à-nota).

### 1.5 `fft()`: Cooley-Tukey iterativa

Implementa a FFT *radix-2* (tamanho potência de 2) **no próprio vetor**, sem memória extra, em duas etapas:

1. **Reordenação por inversão de bits**, que coloca as amostras na ordem em que a divisão recursiva em pares e ímpares as deixaria.
2. **Três laços aninhados de borboletas**: `len` escolhe o estágio (2, 4, 8, ..., N), `i` percorre os blocos desse tamanho e `k` aplica cada borboleta dentro do bloco.

A matemática e um exemplo passo a passo estão nas seções [2.7](#27-como-a-fft-acelera-o-cálculo) e [2.8](#28-a-fft-iterativa-do-código-com-exemplo). Por clareza, o código calcula `cos` e `sin` a cada borboleta; uma versão otimizada os guardaria em uma tabela pré-calculada.

### 1.6 `mostra_nota()`

Converte a frequência em número de nota (escala MIDI, a numeração de notas usada em música digital, em que Dó 4 = 60 e Lá 4 = 69), arredonda para a nota mais próxima e calcula o desvio em cents. O nome vem do resto da divisão do número da nota por 12, e a oitava é `n / 12 − 1`. As fórmulas estão na [seção 2.9](#29-do-espectro-à-nota). A linha é reescrita no mesmo lugar do terminal (`\r`), de modo que o display fique estável.

### 1.7 Limitações conhecidas

- **Uma nota por vez.** O programa foi feito para sons com uma única altura. Em acordes, ele escolhe um dos componentes.
- **Saltos de oitava.** Se a fundamental tiver menos de cerca de 20% da amplitude do harmônico dominante, a correção da etapa 6 não a aceita e o programa mostra a oitava acima. Voz e ruído forte também podem causar isso.
- **Notas graves.** A separação de 5,38 Hz entre posições do espectro equivale a cerca de 162 cents em 55 Hz, contra 21 cents em 440 Hz. A interpolação compensa quase tudo, mas o erro é maior nos graves (nos testes, da ordem de 2 a 3 cents).
- **Resposta não instantânea.** Cada análise usa 0,186 s de som, então o display leva um instante para acompanhar uma mudança de nota.
- **Referência fixa.** Lá 4 = 440 Hz, sem opção de calibrar.
- **Detalhes de exibição.** A saída não usa acentos (`La`, `Do`, `Re`) e, para desvios negativos minúsculos, pode aparecer `-0 cents`.

## Parte 2: A matemática da FFT

Esta parte explica a teoria na ordem em que ela é necessária para entender o código: primeiro o que a transformada faz (2.1 a 2.4), depois os cuidados práticos (2.5 e 2.6), depois como calculá-la rápido (2.7 e 2.8) e, por fim, como chegar à nota (2.9).

### 2.1 A ideia de Fourier

Joseph Fourier mostrou que um sinal pode ser decomposto em uma **soma de senoides**, cada uma com sua frequência, amplitude e fase. A transformada de Fourier faz esse caminho: leva o sinal do domínio do tempo para o domínio da frequência e responde à pergunta *quanto existe de cada frequência neste sinal?*

Uma analogia: o sinal do microfone é uma vitamina; as senoides são os ingredientes; a transformada recupera a receita. Uma corda tocando Lá não produz só 440 Hz, mas também 880, 1320 Hz e assim por diante (os **harmônicos**), e a mistura deles define o timbre do instrumento.

A mesma ideia é usada muito além do áudio, por exemplo na análise de ECG e EEG e na reconstrução de imagens de ressonância magnética.

### 2.2 Do som ao sinal digital

O microfone converte a variação de pressão do ar em tensão elétrica, e a placa de som mede essa tensão 44100 vezes por segundo (a taxa de amostragem, chamada `FS` no código e $F_s$ nas fórmulas). O resultado é uma sequência de números

$$x[n] = x\!\left(\frac{n}{F_s}\right), \qquad n = 0, 1, 2, \dots$$

Pelo teorema de Nyquist-Shannon, uma taxa $F_s$ só permite representar sem ambiguidade frequências até $F_s/2$ (aqui, 22.050 Hz). Frequências acima disso apareceriam disfarçadas de frequências mais baixas (*aliasing*), e por isso as placas de som filtram o sinal antes de digitalizá-lo.

### 2.3 A Transformada Discreta de Fourier (DFT)

Para um trecho de $N$ amostras, a DFT é

$$X[k] = \sum_{n=0}^{N-1} x[n]\, e^{-i\,2\pi kn/N}, \qquad k = 0, 1, \dots, N-1$$

Pela fórmula de Euler, $e^{-i\theta} = \cos\theta - i\sin\theta$, então

$$X[k] = \sum_{n=0}^{N-1} x[n]\cos\frac{2\pi kn}{N} \;-\; i \sum_{n=0}^{N-1} x[n]\sin\frac{2\pi kn}{N}$$

**Como interpretar.** Para cada $k$, o sinal é multiplicado, ponto a ponto, por um cosseno e por um seno que dão $k$ voltas completas dentro da janela, e os produtos são somados. Se o sinal contém essa frequência, ele acompanha o cosseno e/ou o seno de teste (conforme a fase), os produtos são quase sempre positivos e a soma cresce. Se não contém, aparecem produtos positivos e negativos que se cancelam.

**Por que cosseno e seno.** O som pode começar em qualquer ponto do seu ciclo. Comparado só com um cosseno, um seno de mesma frequência daria resultado zero. Usando os dois, o número complexo $X[k]$ guarda tudo:

- o **módulo** $\lvert X[k] \rvert = \sqrt{\mathrm{Re}^2 + \mathrm{Im}^2}$ é a intensidade daquela frequência (é o `mag[k]` do código);
- o **ângulo** $\arg X[k]$ é a fase, isto é, onde o ciclo começa. O afinador não precisa dela.

**A que frequência corresponde cada $k$.** A posição $k$ completa $k$ voltas em $N$ amostras, o que dá

$$f_k = k\,\frac{F_s}{N}, \qquad \Delta f = \frac{F_s}{N}$$

em que $\Delta f$ é o **espaçamento em frequência**: a distância entre duas posições vizinhas. A capacidade real de separar dois tons próximos (a resolução efetiva) depende também da janela usada, como mostram as seções 2.5 e 2.6.

**Espelho.** Para um sinal real (como o áudio), $X[N-k] = \overline{X[k]}$, o complexo conjugado. A segunda metade do espectro não traz informação nova, e por isso o código só usa a primeira metade, com $k$ de 0 a $N/2 - 1$.

### 2.4 Um exemplo à mão

Tome $N = 4$ amostras de um cosseno que completa um ciclo na janela: $x = [1,\, 0,\, -1,\, 0]$. Com $N = 4$, a base da exponencial é $e^{-i2\pi/4} = -i$, então os "pesos" de cada $k$ são potências de $-i$:

| $k$ | pesos ($n = 0, 1, 2, 3$) | soma de $x[n] \cdot$ peso | $X[k]$ |
|---|---|---|---|
| 0 | 1, 1, 1, 1 | 1 + 0 − 1 + 0 | 0 |
| 1 | 1, −i, −1, i | 1 + 0 + 1 + 0 | 2 |
| 2 | 1, −1, 1, −1 | 1 + 0 − 1 + 0 | 0 |
| 3 | 1, i, −1, −i | 1 + 0 + 1 + 0 | 2 |

O pico em $k = 1$ indica uma onda de um ciclo na janela. O $k = 3$ é o espelho dele (equivale a −1 ciclo), como previsto na seção anterior.

Note também que $\lvert X[1] \rvert = 2 = A\,N/2$, com $A = 1$ e $N = 4$: para uma senoide de amplitude $A$ que completa um número inteiro de ciclos na janela, o módulo do pico é $A\,N/2$. Se o sinal fosse um seno, $x = [0, 1, 0, -1]$, o resultado seria $X[1] = -2i$: mesmo módulo, mas com outra fase.

### 2.5 Janelamento e vazamento espectral

A DFT age como se o trecho analisado se repetisse indefinidamente. Se a senoide **não** completa um número inteiro de ciclos na janela, a emenda entre uma repetição e a seguinte tem um "degrau", e a energia de uma única frequência **vaza** para as posições vizinhas: o pico fica alargado e aparecem lóbulos laterais que podem esconder componentes fracos.

A solução é multiplicar o trecho por uma **janela** que vai suavemente a zero nas bordas. O programa usa a janela de Hann:

$$w[n] = \frac{1}{2}\left(1 - \cos\frac{2\pi n}{N-1}\right), \qquad n = 0, \dots, N-1$$

e calcula a DFT de $w[n]\,x[n]$. O preço é um pico um pouco mais largo (o lóbulo principal da janela de Hann se estende por ±2 posições), mas o primeiro lóbulo lateral fica em torno de −31 dB, bem abaixo do pico, o que compensa. A interpolação da seção 2.9 localiza o centro desse pico alargado com precisão bem melhor que 5,38 Hz.

### 2.6 Resolução e tempo: um compromisso

A janela dura $T = N/F_s$ e o espaçamento entre posições do espectro é $\Delta f = F_s/N = 1/T$. A resolução efetiva é pior que isso: com a janela de Hann, o pico de um tom ocupa cerca de 4 posições, e dois tons só se separam se estiverem a algumas posições de distância. Portanto, **janelas longas** separam melhor frequências próximas, mas respondem devagar e misturam o que aconteceu ao longo de todo o trecho. **Janelas curtas** acompanham mudanças rápidas, mas enxergam o espectro com menos detalhe.

Isso acontece porque o módulo $\lvert X[k] \rvert$ diz *quais* frequências existem no trecho, mas não *quando* cada uma ocorreu dentro dele. O programa ameniza esse limite analisando janelas curtas e sucessivas (de 0,186 s, renovadas a cada 46 ms), mas o compromisso continua valendo.

Com $N = 8192$ e $F_s = 44100$ Hz: $T \approx 0{,}186$ s e $\Delta f \approx 5{,}38$ Hz. Como as notas musicais são espaçadas em escala logarítmica, 5,38 Hz é pouco em 1000 Hz (cerca de 9 cents) e muito em 55 Hz (cerca de 162 cents). É por isso que a interpolação da seção 2.9 faz tanta diferença nas notas graves.

### 2.7 Como a FFT acelera o cálculo

Calcular a DFT pela definição exige $N$ somas de $N$ termos cada, ou seja, da ordem de $N^2$ operações. Para $N = 8192$, são 67.108.864.

A FFT de **Cooley e Tukey** (1965) faz o mesmo cálculo, com o mesmo resultado exato, em cerca de $N \log_2 N$ operações. A ideia é dividir para conquistar: separar as amostras de índice par e de índice ímpar, calcular a DFT de cada grupo (cada uma com metade do tamanho e cerca de um quarto do custo) e juntar os resultados com poucas operações. Seja $W_N = e^{-i2\pi/N}$ (o *fator de giro*, ou *twiddle factor*):

$$X[k] = \underbrace{\sum_{m=0}^{N/2-1} x[2m]\,W_{N/2}^{mk}}_{E[k]} \;+\; W_N^{k}\, \underbrace{\sum_{m=0}^{N/2-1} x[2m+1]\,W_{N/2}^{mk}}_{O[k]}$$

$E[k]$ e $O[k]$ são DFTs de tamanho $N/2$, uma das amostras pares e outra das ímpares. A troca de $W_N$ por $W_{N/2}$ vem de $W_N^{2mk} = e^{-i2\pi\,2mk/N} = e^{-i2\pi\,mk/(N/2)} = W_{N/2}^{mk}$, e o fator $W_N^k$ sai da soma ímpar porque $W_N^{(2m+1)k} = W_N^{k}\,W_N^{2mk}$. Duas propriedades fecham a conta:

- $E$ e $O$ se repetem com período $N/2$, ou seja, $E[k + N/2] = E[k]$ e $O[k + N/2] = O[k]$;
- meia volta inverte o sinal: $W_N^{k+N/2} = -W_N^{k}$.

Então, para $k = 0, 1, \dots, N/2 - 1$:

$$X[k] = E[k] + W_N^{k}\,O[k]$$

$$X[k + N/2] = E[k] - W_N^{k}\,O[k]$$

Essa combinação de dois números $a$ e $b$ em $a + Wb$ e $a - Wb$ chama-se **borboleta**, pelo desenho das linhas cruzadas. A economia está em calcular o produto $W b$ uma só vez e aproveitá-lo nas duas saídas:

```text
  a ──────────┬───────► a + W·b
              │ ╲ ╱
              │  ╳
              │ ╱ ╲
  b ──[× W]───┴───────► a − W·b
```

Cada metade (pares e ímpares) é dividida de novo, e assim por diante até sobrar uma amostra, o que dá $\log_2 N$ estágios com $N/2$ borboletas cada. Para $N = 8192$ são 13 estágios e 53.248 borboletas, cada uma com uma multiplicação e duas somas complexas. Em ordem de grandeza, são $N \log_2 N = 106.496$ operações contra $N^2 = 67.108.864$ da DFT direta: cerca de 630 vezes menos.

### 2.8 A FFT iterativa do código, com exemplo

Em vez de recursão, o código trabalha "de baixo para cima", em duas fases.

**Fase 1: inversão de bits.** Reordena as amostras na ordem em que a divisão sucessiva em pares e ímpares as deixaria. A nova posição de uma amostra é o seu índice com os bits escritos ao contrário. Para $N = 4$:

| índice | binário | invertido | nova posição |
|---|---|---|---|
| 0 | 00 | 00 | 0 |
| 1 | 01 | 10 | 2 |
| 2 | 10 | 01 | 1 |
| 3 | 11 | 11 | 3 |

**Fase 2: borboletas por estágio.** Para `len` = 2, 4, ..., N, o vetor é dividido em blocos de tamanho `len`. Em cada bloco, as duas metades já são DFTs de tamanho `len/2`, e as `len/2` borboletas as combinam usando $W = e^{-i2\pi k/\text{len}}$. No código, o coração é:

```c
double tr = re[b] * wr - im[b] * wi;   /* parte real de W*b      */
double ti = re[b] * wi + im[b] * wr;   /* parte imaginária de W*b */
re[b] = re[a] - tr;  im[b] = im[a] - ti;   /* a - W*b */
re[a] += tr;         im[a] += ti;          /* a + W*b */
```

A ordem importa: $W b$ é calculado primeiro, enquanto `a` ainda tem o valor antigo. Assim o resultado sobrescreve o próprio vetor, sem precisar de outro.

**Exemplo completo** com $x = [1, 2, 3, 4]$:

1. Inversão de bits: $[1, 2, 3, 4] \to [1, 3, 2, 4]$.
2. Estágio `len = 2` (com $W = 1$): as borboletas combinam os pares (1, 3) e (2, 4):
   - $(1 + 3,\; 1 - 3) = (4, -2)$ e $(2 + 4,\; 2 - 4) = (6, -2)$, o que deixa o vetor em $[4, -2, 6, -2]$.
3. Estágio `len = 4`, com $W_4^0 = 1$ e $W_4^1 = -i$:
   - $k = 0$: $X[0] = 4 + 6 = 10$ e $X[2] = 4 - 6 = -2$;
   - $k = 1$: $W_4^1 \cdot (-2) = (-i)(-2) = 2i$, então $X[1] = -2 + 2i$ e $X[3] = -2 - 2i$.

Resultado: $X = [10,\; -2 + 2i,\; -2,\; -2 - 2i]$, idêntico ao da definição. Por exemplo, $X[1] = 1 + 2(-i) + 3(-1) + 4(i) = -2 + 2i$.

### 2.9 Do espectro à nota

**Harmônicos e a fundamental.** Um som periódico com fundamental $f_0$ tem componentes em $f_0, 2f_0, 3f_0, \dots$. A altura que percebemos é $f_0$, mesmo quando um harmônico é mais forte. Se o pico mais alto está em $h f_0$, então $f_0$ aparece na posição `pico / h`, e é por isso que a etapa 6 da seção 1.4 procura ali.

**Interpolação parabólica.** Seja $k$ a posição de um máximo local e sejam $a$, $b$ e $c$ os logaritmos de $\lvert X \rvert$ em $k-1$, $k$ e $k+1$. A parábola que passa pelos pontos $(-1, a)$, $(0, b)$ e $(1, c)$ é $y = \alpha x^2 + \beta x + \gamma$, com $\alpha = (a - 2b + c)/2$ e $\beta = (c - a)/2$. O vértice dela fica em $x = -\beta/(2\alpha)$, ou seja,

$$\delta = \frac{1}{2}\cdot\frac{a - c}{a - 2b + c}, \qquad f \approx (k + \delta)\,\frac{F_s}{N}$$

com $-\tfrac{1}{2} \le \delta \le \tfrac{1}{2}$. Usa-se o logaritmo porque o lóbulo principal do espectro de uma senoide janelada tem formato aproximadamente gaussiano, e o logaritmo de uma gaussiana é exatamente uma parábola. Como o formato real do lóbulo só se parece com uma gaussiana, a estimativa é uma aproximação e deixa um pequeno erro residual.

**Frequência para nota.** No temperamento igual, cada oitava dobra a frequência e se divide em 12 semitons iguais, cada um com razão $2^{1/12}$. Numerando as notas pela escala MIDI (Lá 4 = 69, com 440 Hz):

$$m = 69 + 12\log_2\frac{f}{440}$$

A nota mais próxima é $n = \mathrm{round}(m)$. O desvio em **cents** (1 cent = 1/100 de semitom, razão $2^{1/1200}$) é

$$c = 100\,(m - n) = 1200\,\log_2\frac{f}{f_n}, \qquad f_n = 440 \cdot 2^{(n-69)/12}$$

O nome da nota vem do resto de $n$ dividido por 12 (0 = Dó, 1 = Dó♯, 2 = Ré, ..., 9 = Lá, 10 = Lá♯, 11 = Si), e a oitava é $\lfloor n/12 \rfloor - 1$.

**Exemplo.** Para $f = 446{,}40$ Hz: $m = 69 + 12\log_2(446{,}40/440) \approx 69{,}25$. Logo $n = 69$ (resto 9: Lá; oitava $\lfloor 69/12 \rfloor - 1 = 4$) e $c \approx +25$ cents, o que reproduz a saída `La  4  (+25 cents)` do início deste documento.

## Testes realizados

Os testes abaixo foram feitos durante o desenvolvimento, em Linux, com sinais sintéticos e com uma versão simulada da PortAudio (um "microfone falso" que entrega tons gerados por software). Os scripts de teste não fazem parte deste repositório.

| Teste | Resultado |
|---|---|
| Compilação com `-std=c99 -Wall -Wextra -pedantic` | sem avisos |
| Makefile: `make`, `make clean`, `make help` | funcionam; sem a PortAudio instalada, o `make` falha com a mensagem do compilador sobre `portaudio.h` |
| FFT contra a DFT pela definição (N de 2 a 8192) e o exemplo de 4 pontos da seção 2.4 | erro máximo de 1,3·10⁻¹², e o teorema de Parseval confere |
| Varredura de 55 Hz (Lá 1) a 2093 Hz (Dó 7), por semitom, com 3 desafinações e 3 timbres (192 casos cada) | erro máximo de 0,086 Hz (da ordem de 2 a 3 cents nos graves) e nenhum salto de oitava nos três timbres |
| Fundamental fraca (220 Hz) com 2º harmônico forte | fundamental detectada até 20% da amplitude do harmônico; abaixo disso, a oitava acima |
| Silêncio, nível DC e limiar de RMS | comportamento conforme o esperado |
| Tom de 440 Hz (amplitude 0,3) com ruído branco de amplitude de pico até 1,0 | detecção correta em todas as repetições (é ruído simulado; sons reais são mais difíceis) |
| Programa completo com o microfone simulado, incluindo falhas de inicialização | saída correta e mensagens de erro corretas |
| AddressSanitizer e UBSan (testes de unidade); Valgrind (programa completo) | nenhum erro de memória |

**Não testado:** captura com um microfone real e a PortAudio original, compilação no Windows e no macOS, e instrumentos ou voz reais.

## Referências

- J. W. Cooley e J. W. Tukey, "An algorithm for the machine calculation of complex Fourier series", *Mathematics of Computation*, v. 19, n. 90, 1965.
- F. J. Harris, "On the use of windows for harmonic analysis with the discrete Fourier transform", *Proceedings of the IEEE*, v. 66, n. 1, 1978.
- A. V. Oppenheim e R. W. Schafer, *Discrete-Time Signal Processing*, Pearson.
- J. O. Smith III, *Mathematics of the Discrete Fourier Transform (DFT)*, CCRMA, Universidade de Stanford.
