# Caminhos
LINALG_DIR = /c/Users/joaop/OneDrive/Desktop/Drive_Sync/Iniciacao_Cientifica/Codigos/GitHub/codigos/krylov_subspace_methods/linalg
CC = gcc

# Flags
CFLAGS = -I$(LINALG_DIR)
LDFLAGS = -L$(LINALG_DIR) -llinalg

# Alvo final
TARGET = programa
SRC = main.c

# Regras
all: $(TARGET)

$(TARGET): $(SRC)
	$(CC) $(SRC) -o $(TARGET) $(CFLAGS) $(LDFLAGS)

clean:
	rm -f $(TARGET).exe

.PHONY: all clean
