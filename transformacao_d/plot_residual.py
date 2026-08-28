import numpy as np
import matplotlib.pyplot as plt
import os

base_dir = "/home/jpteixei/Área de trabalho/drive/Iniciacao_Cientifica/Codigos/GitHub/codigos/krylov_subspace_methods/neumann_problem/transformacao_d"
file_path = os.path.join(base_dir, 'residual_results.txt')

if not os.path.exists(file_path):
    print(f"Arquivo não encontrado: {file_path}")
    exit(1)

# Carrega os dados: coluna 0 é a iteração, coluna 1 é o valor do resíduo
data = np.loadtxt(file_path)

if data.ndim == 1:
    # Se houver apenas uma linha de dados
    iterations = [data[0]]
    residuals = [data[1]]
else:
    iterations = data[:, 0]
    residuals = data[:, 1]

plt.figure(figsize=(10, 6))

# Plot usando escala logarítmica no eixo Y
plt.semilogy(iterations, residuals, marker='o', markersize=2, linewidth=0.5, linestyle='-', color='b', label='Resíduo do BiCGSTAB')

plt.title('')
plt.xlabel('Iteração')
plt.ylabel('Norma Infinita do Resíduo')
plt.grid(True, which="both", ls="--", alpha=0.6)
plt.legend()

out_path = os.path.join(base_dir, 'residual_plot.png')
plt.savefig(out_path, dpi=300, bbox_inches='tight')
print(f"Plot salvo com sucesso em: {out_path}")
