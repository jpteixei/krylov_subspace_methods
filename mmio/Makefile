CFLAGS = -Wall -Wextra -O0 -fPIC -Iinclude
LIBNAME = libmmio.a
CC = gcc

SRC = mmio.c
OBJ = $(SRC:.c=.o)

# Regra padrão
all: $(LIBNAME)

# Cria a biblioteca estática (.a)
$(LIBNAME): $(OBJ)
	ar rcs $@ $^

# Compila cada .c em .o
%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

# Limpa arquivos gerados
clean:
	rm -f $(OBJ) $(LIBNAME)