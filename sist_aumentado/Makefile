# Makefile para compilar um executável com dependências de bibliotecas externas.

# --- 1. Configuração ---
# Altere as variáveis nesta seção para ajustar ao seu projeto.

# Compilador
CC = gcc

# Nome do seu executável final
EXEC = programa

# Arquivos-fonte (.c) do seu projeto principal
# Se tiver mais de um, separe com espaços (ex: main.c utils.c)
SRCS = main.c

# Converte a lista de fontes (.c) para objetos (.o)
OBJS = $(SRCS:.c=.o)


# --- Configuração das Bibliotecas ---
# !! IMPORTANTE: Altere os caminhos abaixo para os locais corretos no seu PC !!
LINALG_DIR = "/home/jpteixei/Área de trabalho/drive/Iniciacao_Cientifica/Codigos/GitHub/codigos/krylov_subspace_methods/linalg"
MMIO_DIR   = "/home/jpteixei/Área de trabalho/drive/Iniciacao_Cientifica/Codigos/GitHub/codigos/krylov_subspace_methods/mmio" # <-- Exemplo, ajuste se necessário


# --- Flags de Compilação e Linkagem ---

# Flags para o Compilador (usadas ao criar os arquivos .o)
# -Wall: Mostra todos os warnings (boa prática)
# -g:    Inclui informações de debug (para usar com gdb)
# -I:    Adiciona diretórios para busca de arquivos de cabeçalho (.h)
CFLAGS = -Wall -g -I$(LINALG_DIR) -I$(MMIO_DIR)

# Flags para o Linker (usadas ao criar o executável final)
# -L: Adiciona diretórios para busca de arquivos de biblioteca (.a ou .so)
LDFLAGS = -L$(LINALG_DIR) -L$(MMIO_DIR)

# Nomes das bibliotecas a serem linkadas
# -l<nome>: Procura por um arquivo lib<nome>.a ou lib<nome>.so
# A ordem importa: liste a biblioteca que depende (linalg) antes da dependência (mmio).
# Adicionada a biblioteca de matemática (-lm) no final da ordem de linkagem.
LIBS = -llinalg -lmmio -lm


# --- 2. Regras (Targets) ---
# O que o 'make' deve fazer.

# A regra 'all' é a padrão, executada quando você digita apenas 'make'
.PHONY: all
all: $(EXEC)

# Regra para linkar e criar o executável final
# Depende de todos os arquivos objeto (.o)
$(EXEC): $(OBJS)
	@echo "===> Linkando executável final: $@"
	$(CC) $(OBJS) -o $@ $(LDFLAGS) $(LIBS)
	@echo "===> Compilação concluída com sucesso!"

# Regra genérica para compilar qualquer arquivo .c em .o
# O comando só é executado se o .c for mais novo que o .o
%.o: %.c
	@echo "===> Compilando $< para $@"
	$(CC) $(CFLAGS) -c $< -o $@

# Regra para limpar os arquivos gerados pela compilação
.PHONY: clean
clean:
	@echo "===> Limpando arquivos gerados..."
	rm -f $(OBJS) $(EXEC)
	@echo "===> Limpeza concluída."