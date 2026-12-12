# Makefile do afinador
#
#   make         compila o programa
#   make run     compila e executa
#   make clean   remove o executavel
#   make help    mostra esta ajuda
#
# Requer o compilador C (gcc ou clang), o make e a biblioteca PortAudio
# (veja o README.md para instalar em Linux, macOS e Windows).

TARGET := afinador
SRC    := afinador.c

# Pode ser sobrescrito: make CFLAGS="-O3"
CFLAGS ?= -O2 -Wall -Wextra -std=c99

# PortAudio: usa o pkg-config quando ele existe; senao, tenta -lportaudio direto.
PA_CFLAGS := $(shell pkg-config --cflags portaudio-2.0 2>/dev/null)
PA_LIBS   := $(shell pkg-config --libs portaudio-2.0 2>/dev/null || echo -lportaudio)

.PHONY: all run clean help

all: $(TARGET)

$(TARGET): $(SRC)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(PA_CFLAGS) $< -o $@ $(LDFLAGS) $(PA_LIBS) -lm

run: $(TARGET)
	./$(TARGET)

clean:
	$(RM) $(TARGET) $(TARGET).exe

help:
	@echo "make        compila o programa ($(TARGET))"
	@echo "make run    compila e executa"
	@echo "make clean  remove o executavel"
