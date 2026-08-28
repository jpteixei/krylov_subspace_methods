import numpy as np
from scipy.sparse import random
from scipy import io

def gerar_exportar_visualizar():
    # 1. Configurações
    n_rows = 5
    n_cols = 5
    densidade = 0.30  # 30% preenchida
    semente = 42      # Garante os mesmos números sempre
    nome_arquivo = "matriz_teste.mtx"

    # 2. Gera a matriz esparsa
    # Usamos o formato COO pois é o nativo do Matrix Market
    matriz_esparsa = random(n_rows, n_cols, density=densidade, format='coo', random_state=semente)
    
    # Arredondando para facilitar a leitura (x10 para evitar muitos 0.00...)
    matriz_esparsa.data = np.round(matriz_esparsa.data * 10, 2)

    # 3. Exporta para arquivo .mtx
    io.mmwrite(nome_arquivo, matriz_esparsa)
    print(f"Arquivo '{nome_arquivo}' salvo com sucesso.\n")

    # 4. VISUALIZAÇÃO DA MATRIZ DENSA
    # O método .toarray() preenche os "buracos" vazios com 0.0
    matriz_densa = matriz_esparsa.toarray()

    print("--- Matriz Densa (Visualização Completa) ---")
    print(matriz_densa)
    print("--------------------------------------------\n")

    # 5. Mostra o conteúdo do arquivo MTX gerado (para comparação)
    print(f"--- Conteúdo do arquivo {nome_arquivo} ---")
    with open(nome_arquivo, 'r') as f:
        print(f.read())

if __name__ == "__main__":
    gerar_exportar_visualizar()