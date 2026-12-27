# Afinador FFT (protótipo em Python)

Afinador de guitarra que combina **FFT com janela de Hann e espectro de
produto harmônico (HPS)** com **autocorrelação normalizada (núcleo do YIN)**.

Por que não FFT pura? Numa corda solta, o pico mais alto do espectro
raramente é a fundamental — no Mi grave (82,41 Hz) o 2º harmônico costuma
dominar e um afinador ingênuo erra a oitava. A autocorrelação acha o
período fundamental de forma robusta; o HPS com interpolação parabólica
refina a frequência com precisão sub-bin. O desvio é mostrado em **cents**
(±5 cents = afinado).

## Uso

```bash
pip install numpy            # núcleo
pip install sounddevice      # só para o modo microfone

python afinador.py --demo              # cordas sintéticas de teste
python afinador.py --arquivo nota.wav  # analisar gravação
python afinador.py --mic               # microfone ao vivo
python afinador.py --mic --corda E2    # focar numa corda
python afinador.py --mic --instrumento baixo5            # baixo 5 cordas
python afinador.py --mic --instrumento baixo5 --corda B0 # Si grave
```

Saída de exemplo:

```
 E2 corda E2    80.99 Hz   -30.0 cents  [----|----------------] grave  (aperte a tarraxa)
```

## Testes

```bash
pip install pytest
pytest test_afinador.py
```

Cobrem as 6 cordas da guitarra, as 5 do baixo (B0–G2), desvios em cents, a armadilha de oitava
(harmônico mais forte que a fundamental) e silêncio.

## Próximos passos

- Suavização temporal da leitura no modo microfone (mediana móvel).
- Port para ESP32: captura via I2S, FFT com `esp-dsp`, mesmo algoritmo.
- Reaproveitar o núcleo espectral para análise de vibração (motores/bombas).
