import numpy as np
import matplotlib.pyplot as plt
import os

base_dir = "/home/jpteixei/Área de trabalho/drive/Iniciacao_Cientifica/Codigos/GitHub/codigos/krylov_subspace_methods/neumann_problem"
file_path = os.path.join(base_dir, 'analitica.txt')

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
    
    #ax.set_title('Solução Analítica 3D (Problema de Neumann)')
    ax.set_xlabel('x')
    ax.set_ylabel('y')
    #ax.set_zlabel('Solução')
    
    # Ajustar ângulo de visão para melhorar a visualização 3D
    ax.view_init(elev=30, azim=-45)
    
    out_path = os.path.join(base_dir, 'solucao_analitica_3d.png')
    plt.savefig(out_path, dpi=300, bbox_inches='tight')
    print(f"Plot 3D salvo com sucesso em: {out_path}")
else:
    print("Os dados não formam um grid quadrado (não é possível gerar plot 3D).")
