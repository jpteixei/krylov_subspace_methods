import numpy as np
import sympy as sp
from scipy.sparse import csr_matrix

def analisar_matriz(nome_arquivo):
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
                
        # 2. Monta a matriz esparsa e converte para densa
        matriz_esparsa = csr_matrix((valores, col_indices, row_ptrs))
        matriz_densa = matriz_esparsa.toarray()
        
        # Converte para inteiros puros (remove qualquer sujeira de ponto flutuante)
        matriz_inteira = np.array(np.round(matriz_densa), dtype=int)
        
        # =======================================================
        # 3. VERIFICAÇÃO DE SIMETRIA
        # Uma matriz é simétrica se A == A.T (Matriz == Matriz Transposta)
        # =======================================================
        is_simetrica = np.array_equal(matriz_inteira, matriz_inteira.T)
        
        print(f"Lida matriz {matriz_inteira.shape}.")
        print("Calculando o determinante exato... (isso pode levar alguns segundos)")
        
        # 4. Cálculo do Determinante Exato (SymPy)
        matriz_simbolica = sp.Matrix(matriz_inteira)
        determinante = matriz_simbolica.det()
        
        return determinante, is_simetrica
        
    except FileNotFoundError:
        print(f"Erro: O arquivo '{nome_arquivo}' não foi encontrado.")
        return None, None
    except Exception as e:
        print(f"Erro inesperado: {e}")
        return None, None

# ==========================================
# EXECUÇÃO DO PROGRAMA
# ==========================================
arquivo = 'matriz.txt'

resultado = analisar_matriz(arquivo)

if resultado[0] is not None:
    det_exato, simetrica = resultado
    
    print("\n==============================")
    print("       RESULTADO FINAL        ")
    print("==============================")
    
    # Exibe se a matriz é simétrica ou não
    if simetrica:
        print("A matriz É SIMÉTRICA.")
    else:
        print("A matriz NÃO É SIMÉTRICA.")
        
    print(f"Determinante Exato: {det_exato}")
    print("==============================")