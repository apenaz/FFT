#!/usr/bin/env python3
"""
Afinador de guitarra por FFT + autocorrelacao (prototipo).

Estrategia (a mesma discutida na analise do repo FFT):
  1. Janela de Hann + FFT com zero-padding para espectro limpo.
  2. Espectro de produto harmonico (HPS) para reforcar a fundamental
     e suprimir harmonicos (o pico mais alto de uma corda solta
     raramente e a fundamental, principalmente no Mi grave).
  3. Autocorrelacao normalizada (estilo YIN simplificado) como
     estimativa principal de periodo, robusta para notas graves.
  4. Interpolacao parabolica do pico para precisao sub-bin.
  5. Conversao para nota mais proxima e desvio em cents.

Uso:
  python afinador.py --demo            # tons sinteticos de teste
  python afinador.py --arquivo nota.wav
  python afinador.py --mic             # microfone (requer sounddevice)
  python afinador.py --mic --corda E2  # foca numa corda especifica
"""

from __future__ import annotations

import argparse
import math
import sys
import wave
from dataclasses import dataclass

import numpy as np

# Afinacao padrao da guitarra (Hz)
CORDAS = {
    "E2": 82.41,   # Mi grave (6a)
    "A2": 110.00,  # La (5a)
    "D3": 146.83,  # Re (4a)
    "G3": 196.00,  # Sol (3a)
    "B3": 246.94,  # Si (2a)
    "E4": 329.63,  # Mi agudo (1a)
}

CORDAS_BAIXO5 = {
    "B0": 30.87,   # Si grave (5a corda)
    "E1": 41.20,   # Mi (4a)
    "A1": 55.00,   # La (3a)
    "D2": 73.42,   # Re (2a)
    "G2": 98.00,   # Sol (1a)
}

NOTAS = ["C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"]
A4 = 440.0


@dataclass
class Resultado:
    frequencia: float      # Hz estimado
    nota: str              # ex.: "E2"
    cents: float           # desvio da nota mais proxima (-50..+50)
    confianca: float       # 0..1 (pico de autocorrelacao normalizado)
    corda: str | None      # corda mais proxima, se dentro de +-100 cents


def freq_para_nota(freq: float) -> tuple[str, float]:
    """Retorna (nome da nota, desvio em cents) para uma frequencia."""
    midi = 69 + 12 * math.log2(freq / A4)
    midi_int = round(midi)
    cents = (midi - midi_int) * 100
    nome = f"{NOTAS[midi_int % 12]}{midi_int // 12 - 1}"
    return nome, cents


def _interpolacao_parabolica(y: np.ndarray, i: int) -> float:
    """Deslocamento fracionario do pico em torno do indice i."""
    if i <= 0 or i >= len(y) - 1:
        return 0.0
    alfa, beta, gama = y[i - 1], y[i], y[i + 1]
    denom = alfa - 2 * beta + gama
    if denom == 0:
        return 0.0
    return 0.5 * (alfa - gama) / denom


def espectro_hps(sinal: np.ndarray, sr: int, harmonicos: int = 4) -> tuple[np.ndarray, np.ndarray]:
    """Espectro de produto harmonico: multiplica versoes decimadas do espectro.

    A fundamental sobrevive (todos os harmonicos alinham nela);
    picos isolados de harmonicos sao atenuados.
    """
    janela = np.hanning(len(sinal))
    n_fft = 1 << int(np.ceil(np.log2(len(sinal) * 4)))  # zero-padding x4
    mag = np.abs(np.fft.rfft(sinal * janela, n_fft))
    freqs = np.fft.rfftfreq(n_fft, 1 / sr)

    hps = mag.copy()
    for h in range(2, harmonicos + 1):
        decimado = mag[::h]
        hps[: len(decimado)] *= decimado
        hps[len(decimado):] = 0
    return freqs, hps


def autocorrelacao_freq(sinal: np.ndarray, sr: int,
                        f_min: float = 25.0, f_max: float = 500.0) -> tuple[float, float]:
    """Estimativa de fundamental por autocorrelacao normalizada.

    Retorna (frequencia, confianca). Usa a diferenca quadratica media
    normalizada (nucleo do YIN) e escolhe o primeiro vale abaixo do
    limiar, o que evita erro de oitava.
    """
    sinal = sinal - np.mean(sinal)
    n = len(sinal)
    # Autocorrelacao via FFT (rapida mesmo com janela longa)
    fft = np.fft.rfft(sinal, 2 * n)
    ac = np.fft.irfft(fft * np.conj(fft))[:n]
    if ac[0] <= 0:
        return 0.0, 0.0
    # Diferenca quadratica: d(tau) = ac[0] + ac_tau - 2*ac[tau] aprox.
    energia = np.cumsum(sinal[::-1] ** 2)[::-1]
    d = energia[0] + energia - 2 * ac
    d[0] = 0.0
    # Normalizacao cumulativa (CMNDF do YIN)
    cmndf = np.ones(n)
    soma = np.cumsum(d[1:])
    cmndf[1:] = d[1:] * np.arange(1, n) / np.maximum(soma, 1e-12)

    tau_min = max(2, int(sr / f_max))
    tau_max = min(n - 2, int(sr / f_min))
    if tau_max <= tau_min:
        return 0.0, 0.0

    limiar = 0.15
    tau = tau_min
    # Primeiro vale abaixo do limiar (evita pular para sub-harmonico)
    while tau < tau_max:
        if cmndf[tau] < limiar:
            while tau + 1 < tau_max and cmndf[tau + 1] < cmndf[tau]:
                tau += 1
            break
        tau += 1
    else:
        tau = tau_min + int(np.argmin(cmndf[tau_min:tau_max]))

    desloc = _interpolacao_parabolica(-cmndf, tau)
    periodo = tau + desloc
    confianca = float(np.clip(1.0 - cmndf[tau], 0.0, 1.0))
    return sr / periodo, confianca


def analisar(sinal: np.ndarray, sr: int,
             f_min: float = 25.0, f_max: float = 500.0,
             cordas: dict | None = None) -> Resultado | None:
    """Analisa um trecho de audio e estima a nota tocada."""
    sinal = np.asarray(sinal, dtype=float)
    if len(sinal) < sr // 20:  # menos de 50 ms nao da para o Mi grave
        return None
    rms = float(np.sqrt(np.mean(sinal ** 2)))
    if rms < 1e-4:  # silencio
        return None

    freq_ac, confianca = autocorrelacao_freq(sinal, sr, f_min, f_max)
    if freq_ac <= 0:
        return None

    # Refinamento: pico do HPS perto da estimativa da autocorrelacao
    freqs, hps = espectro_hps(sinal, sr)
    faixa = (freqs >= freq_ac * 0.94) & (freqs <= freq_ac * 1.06)
    if np.any(faixa) and np.max(hps[faixa]) > 0:
        idx = np.flatnonzero(faixa)[np.argmax(hps[faixa])]
        desloc = _interpolacao_parabolica(np.log(hps + 1e-12), idx)
        df = freqs[1] - freqs[0]
        freq = float(freqs[idx] + desloc * df)
        # So aceita o refinamento se nao fugir da autocorrelacao
        if abs(1200 * math.log2(freq / freq_ac)) > 50:
            freq = freq_ac
    else:
        freq = freq_ac

    nota, cents = freq_para_nota(freq)
    cordas = cordas or CORDAS
    corda = min(cordas, key=lambda c: abs(1200 * math.log2(freq / cordas[c])))
    if abs(1200 * math.log2(freq / cordas[corda])) > 100:
        corda = None
    return Resultado(freq, nota, cents, confianca, corda)


def formatar(r: Resultado) -> str:
    if abs(r.cents) <= 5:
        estado = "AFINADO"
    elif r.cents < 0:
        estado = "grave  (aperte a tarraxa)"
    else:
        estado = "agudo  (afrouxe a tarraxa)"
    barra_pos = int(np.clip((r.cents + 50) / 100 * 20, 0, 20))
    barra = "-" * barra_pos + "|" + "-" * (20 - barra_pos)
    corda = f" corda {r.corda}" if r.corda else ""
    return (f"{r.nota:>3}{corda}  {r.frequencia:7.2f} Hz  {r.cents:+6.1f} cents  "
            f"[{barra}] {estado}  (confianca {r.confianca:.0%})")


# ---------------------------------------------------------------- entradas

def ler_wav(caminho: str) -> tuple[np.ndarray, int]:
    with wave.open(caminho, "rb") as w:
        sr, n, canais, largura = w.getframerate(), w.getnframes(), w.getnchannels(), w.getsampwidth()
        bruto = w.readframes(n)
    tipo = {1: np.int8, 2: np.int16, 4: np.int32}[largura]
    dados = np.frombuffer(bruto, dtype=tipo).astype(float)
    dados /= float(np.iinfo(tipo).max)
    if canais > 1:
        dados = dados.reshape(-1, canais).mean(axis=1)
    return dados, sr


def tom_sintetico(freq: float, sr: int = 44100, dur: float = 0.5,
                  harmonicos: int = 6, ruido: float = 0.01,
                  seed: int = 42) -> np.ndarray:
    """Corda dedilhada simulada: harmonicos decaindo como 1/k + ruido."""
    rng = np.random.default_rng(seed)
    t = np.arange(int(sr * dur)) / sr
    sinal = np.zeros_like(t)
    for k in range(1, harmonicos + 1):
        sinal += np.sin(2 * np.pi * freq * k * t) / k
    sinal *= np.exp(-2.5 * t)  # decaimento
    sinal += rng.normal(0, ruido, len(t))
    return sinal / np.max(np.abs(sinal))


def demo() -> None:
    print("Demo com cordas sinteticas (harmonicos + decaimento + ruido):\n")
    casos = [(nome, f) for nome, f in CORDAS.items()]
    casos += [("E2 -30 cents", CORDAS["E2"] * 2 ** (-30 / 1200)),
              ("A2 +18 cents", CORDAS["A2"] * 2 ** (18 / 1200)),
              ("E4 +45 cents", CORDAS["E4"] * 2 ** (45 / 1200))]
    for rotulo, f in casos:
        r = analisar(tom_sintetico(f), 44100)
        print(f"  {rotulo:>12} ({f:7.2f} Hz) -> {formatar(r) if r else 'sem deteccao'}")


def demo_baixo() -> None:
    print("Demo baixo de 5 cordas (tons sinteticos):\n")
    casos = [(nome, f) for nome, f in CORDAS_BAIXO5.items()]
    casos += [("B0 -25 cents", CORDAS_BAIXO5["B0"] * 2 ** (-25 / 1200)),
              ("E1 +15 cents", CORDAS_BAIXO5["E1"] * 2 ** (15 / 1200))]
    for rotulo, f in casos:
        r = analisar(tom_sintetico(f, dur=1.0), 44100, cordas=CORDAS_BAIXO5)
        print(f"  {rotulo:>12} ({f:7.2f} Hz) -> {formatar(r) if r else 'sem deteccao'}")


def microfone(corda: str | None, instrumento: str = "guitarra") -> None:
    try:
        import sounddevice as sd
    except ImportError:
        sys.exit("Instale o suporte a microfone: pip install sounddevice")
    cordas = CORDAS_BAIXO5 if instrumento == "baixo5" else CORDAS
    # Baixo: Si grave = 30,87 Hz (periodo de 32 ms). Janela de ~0,93 s
    # da dezenas de periodos e resolucao espectral de ~1 Hz.
    sr = 44100
    janela = 4096 * 10 if instrumento == "baixo5" else 4096 * 4
    f_min, f_max = (cordas[corda] * 0.85, cordas[corda] * 1.18) if corda else (25.0, 500.0)
    print("Toque uma corda solta... (Ctrl+C para sair)")
    try:
        with sd.InputStream(samplerate=sr, channels=1, blocksize=janela) as stream:
            while True:
                bloco, _ = stream.read(janela)
                r = analisar(bloco[:, 0], sr, f_min, f_max, cordas=cordas)
                if r and r.confianca > 0.7:
                    print("\r" + formatar(r) + "   ", end="", flush=True)
    except KeyboardInterrupt:
        print()


def main() -> None:
    p = argparse.ArgumentParser(description="Afinador de guitarra FFT/autocorrelacao")
    grupo = p.add_mutually_exclusive_group(required=True)
    grupo.add_argument("--demo", action="store_true", help="tons sinteticos")
    grupo.add_argument("--arquivo", metavar="WAV", help="analisar arquivo .wav")
    grupo.add_argument("--mic", action="store_true", help="microfone ao vivo")
    p.add_argument("--instrumento", choices=["guitarra", "baixo5"], default="guitarra")
    p.add_argument("--corda", help="focar numa corda (com --mic), ex.: B0, E1, E2")
    args = p.parse_args()

    if args.demo:
        demo_baixo() if args.instrumento == "baixo5" else demo()
    elif args.arquivo:
        sinal, sr = ler_wav(args.arquivo)
        # Analisa em janelas de 0,4 s e mostra a mediana das confiaveis
        passo = int(sr * 0.4)
        resultados = [analisar(sinal[i:i + passo], sr)
                      for i in range(0, max(1, len(sinal) - passo + 1), passo // 2)]
        bons = [r for r in resultados if r and r.confianca > 0.7]
        if not bons:
            sys.exit("Nenhuma nota confiavel detectada no arquivo.")
        mediana = sorted(bons, key=lambda r: r.frequencia)[len(bons) // 2]
        print(formatar(mediana))
    else:
        microfone(args.corda, args.instrumento)


if __name__ == "__main__":
    main()
