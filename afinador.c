/* afinador.c - microfone -> FFT -> frequencia e nota musical
 * Requer a biblioteca PortAudio.
 * Compilar: gcc afinador.c -o afinador -lportaudio -lm
 */
#include <math.h>
#include <stdio.h>
#include <portaudio.h>

#define FS      44100          /* taxa de amostragem (Hz) */
#define N       8192           /* tamanho da FFT (potencia de 2) */
#define HOP     2048           /* amostras novas a cada analise */
#define FMIN    50.0
#define FMAX    4000.0
#define LIMIAR  0.005          /* RMS minimo; abaixo disso e silencio */
#define PI      3.14159265358979323846

/* FFT radix-2 (Cooley-Tukey), iterativa, no proprio vetor */
static void fft(double *re, double *im, int n)
{
    /* 1) reordena por inversao de bits */
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            double t = re[i]; re[i] = re[j]; re[j] = t;
            t = im[i]; im[i] = im[j]; im[j] = t;
        }
    }
    /* 2) borboletas: junta DFTs de tamanho len/2 em DFTs de tamanho len */
    for (int len = 2; len <= n; len <<= 1) {
        double ang = -2.0 * PI / len;
        for (int i = 0; i < n; i += len) {
            for (int k = 0; k < len / 2; k++) {
                double wr = cos(ang * k), wi = sin(ang * k);
                int a = i + k, b = a + len / 2;
                double tr = re[b] * wr - im[b] * wi;
                double ti = re[b] * wi + im[b] * wr;
                re[b] = re[a] - tr;  im[b] = im[a] - ti;
                re[a] += tr;         im[a] += ti;
            }
        }
    }
}

/* Retorna a frequencia fundamental em Hz, ou 0 se nao houver som */
static double detecta_freq(const float *x)
{
    static double re[N], im[N], mag[N / 2];
    double media = 0, energia = 0;

    for (int i = 0; i < N; i++) media += x[i];
    media /= N;
    for (int i = 0; i < N; i++) {
        double v = x[i] - media;
        energia += v * v;
        /* janela de Hann: reduz o vazamento espectral */
        re[i] = v * 0.5 * (1.0 - cos(2.0 * PI * i / (N - 1)));
        im[i] = 0.0;
    }
    if (sqrt(energia / N) < LIMIAR) return 0.0;

    fft(re, im, N);
    for (int k = 0; k < N / 2; k++) mag[k] = hypot(re[k], im[k]);

    int kmin = (int)(FMIN * N / FS), kmax = (int)(FMAX * N / FS);
    int pico = kmin;
    for (int k = kmin; k <= kmax; k++)
        if (mag[k] > mag[pico]) pico = k;

    /* Um harmonico pode ser mais forte que a fundamental:
       procura um pico relevante em pico/5, /4, /3, /2 */
    for (int d = 5; d >= 2; d--) {
        int c = (int)lround((double)pico / d);
        if (c < kmin) continue;
        int m = c - 2;
        for (int k = c - 2; k <= c + 2; k++)
            if (mag[k] > mag[m]) m = k;
        if (mag[m] > 0.2 * mag[pico] &&
            mag[m] > mag[m - 1] && mag[m] > mag[m + 1]) {
            pico = m;
            break;
        }
    }

    /* interpolacao parabolica: estima o pico entre dois bins */
    double a = log(mag[pico - 1] + 1e-12);
    double b = log(mag[pico] + 1e-12);
    double c = log(mag[pico + 1] + 1e-12);
    double den = a - 2 * b + c;
    double delta = den != 0 ? 0.5 * (a - c) / den : 0.0;

    return (pico + delta) * FS / N;
}

/* Converte frequencia em nota (temperamento igual, La4 = 440 Hz) */
static void mostra_nota(double f)
{
    static const char *nomes[12] = {
        "Do", "Do#", "Re", "Re#", "Mi", "Fa",
        "Fa#", "Sol", "Sol#", "La", "La#", "Si"
    };
    double midi = 69.0 + 12.0 * log2(f / 440.0);
    int n = (int)lround(midi);
    double cents = 100.0 * (midi - n);

    printf("\r%8.2f Hz  ->  %-4s%d  (%+3.0f cents)     ",
           f, nomes[n % 12], n / 12 - 1, cents);
    fflush(stdout);
}

int main(void)
{
    static float janela[N], novo[HOP];
    PaStream *stream = NULL;

    PaError err = Pa_Initialize();
    if (err != paNoError) goto erro;

    /* 1 canal de entrada (microfone padrao), 0 de saida */
    err = Pa_OpenDefaultStream(&stream, 1, 0, paFloat32, FS, HOP, NULL, NULL);
    if (err != paNoError) goto fim;
    err = Pa_StartStream(stream);
    if (err != paNoError) goto fim;

    puts("Ouvindo... (Ctrl+C para sair)");
    for (;;) {
        err = Pa_ReadStream(stream, novo, HOP);
        if (err != paNoError && err != paInputOverflowed) break;
        err = paNoError;

        /* janela deslizante: descarta o antigo e anexa o novo */
        for (int i = 0; i < N - HOP; i++) janela[i] = janela[i + HOP];
        for (int i = 0; i < HOP; i++) janela[N - HOP + i] = novo[i];

        double f = detecta_freq(janela);
        if (f > 0) mostra_nota(f);
    }

fim:
    if (stream) Pa_CloseStream(stream);
    Pa_Terminate();
erro:
    if (err != paNoError) {
        fprintf(stderr, "\nErro PortAudio: %s\n", Pa_GetErrorText(err));
        return 1;
    }
    return 0;
}
