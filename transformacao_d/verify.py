import numpy as np
import matplotlib.pyplot as plt
from scipy.sparse import csr_matrix

def main():
    print("=== Solver de Poisson (Neumann) em Python ===")
    
    # 1. Carregar os arquivos
    try:
        # Vetores gerados pelo export_vector_in_txt (1 valor por linha) são lidos nativamente
        b = np.loadtxt('rhs.txt')
        u_ana = np.loadtxt('analitica.txt')
        
        # Leitor de Largura Fixa para a Matriz CSR
        values = []
        row_ptrs = []
        col_index = []
        
        with open('matriz.txt', 'r') as f:
            for line in f:
                # Remove quebras de linha invisíveis do Windows (\r\n) e 
                # garante que a linha tenha pelo menos 36 espaços para não dar erro de fatiamento
                line = line.rstrip('\r\n').ljust(36)
                
                # Fatiando a string exatamente nas larguras do seu fprintf no C
                # %-14.6e (14 caracteres) | %10zu (10 caracteres) | %12zu (12 caracteres)
                val_str = line[0:14].strip()
                ptr_str = line[14:24].strip()
                col_str = line[24:36].strip()
                
                # Só adiciona na lista se a fatia não for um espaço em branco
                if val_str: values.append(float(val_str))
                if ptr_str: row_ptrs.append(int(ptr_str))
                if col_str: col_index.append(int(col_str))
                    
        # Converte para arrays do NumPy
        values = np.array(values)
        row_ptrs = np.array(row_ptrs)
        col_index = np.array(col_index)
        
        # Reconstrói a matriz CSR
        A_sparse = csr_matrix((values, col_index, row_ptrs))
        A = A_sparse.toarray() # Converte para densa para usar no solver
        
        print("Arquivos carregados com sucesso!")
        print(f"Dimensão da Matriz A: {A.shape} ({A_sparse.nnz} elementos não-nulos)")
        print(f"Tamanho do vetor b: {b.shape}")
        
    except FileNotFoundError as e:
        print(f"Erro ao encontrar o arquivo: {e}")
        return
    except Exception as e:
        print(f"Erro inesperado ao ler os arquivos: {e}")
        return

    # 2. Resolver o Sistema Linear (Ax = b)
    print("\nResolvendo o sistema linear (Mínimos Quadrados para Matriz Singular)...")
    u_num, residuals, rank, s = np.linalg.lstsq(A, b, rcond=None)
    
    # 3. Tratamento de Compatibilidade (Projeção de Média Zero)
    media_num = np.mean(u_num)
    media_ana = np.mean(u_ana)
    
    u_num_fixed = u_num - media_num
    u_ana_fixed = u_ana - media_ana

    # 4. Cálculo de Erros (Normas)
    erro_vetor = u_num_fixed - u_ana_fixed
    
    l2_norm = np.linalg.norm(erro_vetor)
    inf_norm = np.max(np.abs(erro_vetor))
    
    print("\n=== Resultados das Normas Vetoriais ===")
    print(f"Norma L2:  {l2_norm:.6e}")
    print(f"Norma Inf: {inf_norm:.6e}")

    # 5. Visualização 3D
    num_nos_totais = len(u_num)
    n_pontos_1d = int(np.sqrt(num_nos_totais))
    
    if n_pontos_1d * n_pontos_1d == num_nos_totais:
        print(f"\nGerando gráfico para malha {n_pontos_1d}x{n_pontos_1d}...")
        
        U_NUM_2D = u_num_fixed.reshape((n_pontos_1d, n_pontos_1d))
        U_ANA_2D = u_ana_fixed.reshape((n_pontos_1d, n_pontos_1d))
        
        x = np.linspace(0, 1, n_pontos_1d)
        y = np.linspace(0, 1, n_pontos_1d)
        X, Y = np.meshgrid(x, y)
        
        fig = plt.figure(figsize=(12, 5))
        
        ax1 = fig.add_subplot(121, projection='3d')
        ax1.plot_surface(X, Y, U_NUM_2D, cmap='viridis', edgecolor='none')
        ax1.set_title('Solução Numérica (Python)')
        
        ax2 = fig.add_subplot(122, projection='3d')
        ax2.plot_surface(X, Y, U_ANA_2D, cmap='plasma', edgecolor='none')
        ax2.set_title('Solução Analítica Exata')
        
        plt.tight_layout()
        plt.show()
    else:
        print("\nA malha não é um quadrado perfeito, pulando a visualização gráfica.")

if __name__ == "__main__":
    main()