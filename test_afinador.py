"""Testes do afinador com tons sinteticos (sem hardware)."""
import math

import pytest

from afinador import CORDAS, analisar, freq_para_nota, tom_sintetico

SR = 44100


@pytest.mark.parametrize("corda,freq", CORDAS.items())
def test_cordas_soltas_afinadas(corda, freq):
    r = analisar(tom_sintetico(freq), SR)
    assert r is not None
    assert r.nota == corda
    assert abs(r.cents) < 5
    assert r.corda == corda
    assert r.confianca > 0.8


@pytest.mark.parametrize("corda,desvio", [("E2", -30), ("A2", 18), ("G3", -12), ("E4", 45)])
def test_desvio_em_cents(corda, desvio):
    freq = CORDAS[corda] * 2 ** (desvio / 1200)
    r = analisar(tom_sintetico(freq), SR)
    assert r is not None
    assert r.cents == pytest.approx(desvio, abs=4)


def test_sem_erro_de_oitava_no_mi_grave():
    # Harmonico 2 mais forte que a fundamental: armadilha classica da FFT pura
    import numpy as np
    t = np.arange(SR // 2) / SR
    sinal = (0.4 * np.sin(2 * np.pi * 82.41 * t)
             + 1.0 * np.sin(2 * np.pi * 164.82 * t)
             + 0.6 * np.sin(2 * np.pi * 247.23 * t))
    r = analisar(sinal, SR)
    assert r is not None
    assert r.nota == "E2"


def test_silencio_retorna_none():
    import numpy as np
    assert analisar(np.zeros(SR // 2), SR) is None


def test_freq_para_nota():
    assert freq_para_nota(440.0) == ("A4", pytest.approx(0.0))
    nota, cents = freq_para_nota(82.41)
    assert nota == "E2" and abs(cents) < 2
    # Um semitom acima de A4 = A#4
    nota, _ = freq_para_nota(440.0 * 2 ** (1 / 12))
    assert nota == "A#4"


# --- Baixo de 5 cordas ---
from afinador import CORDAS_BAIXO5


@pytest.mark.parametrize("corda,freq", CORDAS_BAIXO5.items())
def test_cordas_baixo5(corda, freq):
    r = analisar(tom_sintetico(freq, dur=1.0), SR, cordas=CORDAS_BAIXO5)
    assert r is not None
    assert r.nota == corda
    assert abs(r.cents) < 5
    assert r.corda == corda
