import numpy as np
import matplotlib.pyplot as plt
import os

# Caminho para o arquivo
base_dir = "/home/jpteixei/Área de trabalho/drive/Iniciacao_Cientifica/Codigos/GitHub/codigos/krylov_subspace_methods/neumann_problem"
file_path = os.path.join(base_dir, 'analitica.txt')

# Carregar os dados
data = np.loadtxt(file_path)

# Descobrir o tamanho do grid (se for 2D, será um quadrado perfeito, como 65x65 = 4225)
n = int(np.sqrt(len(data)))

plt.figure(figsize=(8, 6))

if n * n == len(data):
    # É um grid 2D
    Z = data.reshape((n, n))
    plt.imshow(Z, cmap='viridis', origin='lower', extent=[0, 1, 0, 1])
    plt.colorbar(label='Valor')
    plt.title('Solução Analítica (Problema de Neumann)')
    plt.xlabel('x')
    plt.ylabel('y')
else:
    # É um grid 1D ou tamanho arbitrário
    plt.plot(data, color='blue', linewidth=1.5)
    plt.title('Solução Analítica (Problema de Neumann)')
    plt.xlabel('Índice')
    plt.ylabel('Valor')
    plt.grid(True, linestyle='--', alpha=0.7)

# Salvar
out_path = os.path.join(base_dir, 'solucao_analitica.png')
plt.savefig(out_path, dpi=300, bbox_inches='tight')
print(f"Plot salvo com sucesso em: {out_path}")
