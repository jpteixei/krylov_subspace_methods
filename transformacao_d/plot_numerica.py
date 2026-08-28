import numpy as np
import matplotlib.pyplot as plt
import os

base_dir = "/home/jpteixei/Área de trabalho/drive/Iniciacao_Cientifica/Codigos/GitHub/codigos/krylov_subspace_methods/neumann_problem"
file_path = os.path.join(base_dir, 'numerica.txt')

if not os.path.exists(file_path):
    print(f"Arquivo não encontrado: {file_path}")
    exit(1)

data = np.loadtxt(file_path)
n = int(np.sqrt(len(data)))

if n * n == len(data):
    Z = data.reshape((n, n))
    
    x = np.linspace(0, 1, n)
    y = np.linspace(0, 1, n)
    X, Y = np.meshgrid(x, y)
    
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='3d')
    
    surf = ax.plot_surface(X, Y, Z, cmap='viridis', edgecolor='none')
    fig.colorbar(surf, ax=ax, shrink=0.5, aspect=10, label='')
    
    ax.set_title('')
    ax.set_xlabel('x')
    ax.set_ylabel('y')
    ax.set_zlabel('')
    
    # Ajustar ângulo de visão para melhorar a visualização 3D
    ax.view_init(elev=30, azim=-45)
    
    out_path = os.path.join(base_dir, 'solucao_numerica.png')
    plt.savefig(out_path, dpi=300, bbox_inches='tight')
    print(f"Plot da solução numérica salvo com sucesso em: {out_path}")
else:
    print(f"Os dados ({len(data)} elementos) não formam um grid quadrado perfeito.")
