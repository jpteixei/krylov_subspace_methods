import numpy as np
import sympy as sp
from scipy.sparse import csr_matrix

def calcular_determinante_exato(nome_arquivo):
    valores = []
    row_ptrs = []
    col_indices = []
    
    try:
        # 1. Leitura dos dados no formato CSR exportado pelo C
        with open(nome_arquivo, 'r') as f:
            for linha in f:
                val_str = linha[0:14].strip()
                row_str = linha[14:24].strip()
                col_str = linha[24:36].strip()
                
                if val_str: valores.append(float(val_str))
                if row_str: row_ptrs.append(int(row_str))
                if col_str: col_indices.append(int(col_str))
                
        # 2. Monta a matriz com as ferramentas padrão (SciPy/NumPy)
        matriz_esparsa = csr_matrix((valores, col_indices, row_ptrs))
        matriz_densa = matriz_esparsa.toarray()
        
        # 3. CONVERSÃO PARA MATEMÁTICA EXATA (O Segredo!)
        # Como seus números são inteiros exatos (4, -1, -2), vamos forçar a matriz 
        # a ser de números inteiros puros (int) para remover qualquer '.000000e+00'
        matriz_inteira = np.array(np.round(matriz_densa), dtype=int)
        
        print(f"Calculando o determinante exato da matriz {matriz_inteira.shape}... (isso pode levar alguns segundos)")
        
        # Converte para uma matriz do SymPy (que não usa ponto flutuante)
        matriz_simbolica = sp.Matrix(matriz_inteira)
        
        # Calcula o determinante exato
        determinante = matriz_simbolica.det()
        
        return determinante
        
    except FileNotFoundError:
        print(f"Erro: O arquivo '{nome_arquivo}' não foi encontrado.")
        return None
    except Exception as e:
        print(f"Erro inesperado: {e}")
        return None

# ==========================================
# EXECUÇÃO DO PROGRAMA
# ==========================================
arquivo = 'matriz.txt'

det_exato = calcular_determinante_exato(arquivo)

if det_exato is not None:
    print("\n==============================")
    print("       RESULTADO FINAL        ")
    print("==============================")
    print(f"Determinante Exato: {det_exato}")
    print("==============================")