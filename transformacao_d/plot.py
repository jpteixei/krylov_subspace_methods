import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import sys

def main():
    print("=== Visualizador de Soluções: Poisson-Neumann ===")
    
    # 1. Carregar os arquivos gerados pelo seu código em C
    try:
        u_num = np.loadtxt('numerica.txt')
        u_ana = np.loadtxt('analitica.txt')
        print("Arquivos carregados com sucesso!")
    except FileNotFoundError as e:
        print(f"Erro: Não foi possível encontrar o arquivo. Detalhes: {e}")
        sys.exit(1)

    # 2. Verificar se os vetores têm o mesmo tamanho
    if len(u_num) != len(u_ana):
        print("Erro: Os vetores numérico e analítico têm tamanhos diferentes!")
        sys.exit(1)

    # 3. Descobrir as dimensões da malha (Assumindo malha quadrada nx = ny)
    N_total = len(u_num)
    n_pontos = int(np.round(np.sqrt(N_total)))
    
    if n_pontos * n_pontos != N_total:
        print(f"Erro: O vetor tem {N_total} elementos, o que não forma um quadrado perfeito.")
        print("Se a sua malha for retangular (ex: nx=10, ny=5), você precisará alterar o reshape no código.")
        sys.exit(1)
        
    print(f"Malha detectada: {n_pontos}x{n_pontos} nós (nx = {n_pontos-1}, ny = {n_pontos-1})")

    # 4. Redimensionar os vetores 1D para matrizes 2D para o plot
    # O reshape do numpy preenche linha por linha, o que bate com a indexação (j * cols + i) do seu C
    U_NUM = u_num.reshape((n_pontos, n_pontos))
    U_ANA = u_ana.reshape((n_pontos, n_pontos))
    
    # Matriz de erro absoluto
    U_ERRO = np.abs(U_NUM - U_ANA)

    # 5. Criar as coordenadas espaciais X e Y (assumindo domínio [0,1] x [0,1])
    x = np.linspace(0, 1, n_pontos)
    y = np.linspace(0, 1, n_pontos)
    X, Y = np.meshgrid(x, y)

	# 6. Configurar a figura e os gráficos 3D
    fig = plt.figure(figsize=(18, 6))
    fig.suptitle('Comparação: Solução Numérica vs Analítica', fontsize=16)

    # Gráfico 1: Solução Numérica
    ax1 = fig.add_subplot(131, projection='3d')
    surf1 = ax1.plot_surface(X, Y, U_NUM, cmap='viridis', edgecolor='none', linewidth=0, alpha=0.9)
    ax1.set_title('Solução Numérica (BiCGStab)')
    ax1.set_xlabel('Eixo X')
    ax1.set_ylabel('Eixo Y')
    fig.colorbar(surf1, ax=ax1, shrink=0.5, aspect=10) # CORRIGIDO AQUI (ax=ax1)

    # Gráfico 2: Solução Analítica
    ax2 = fig.add_subplot(132, projection='3d')
    surf2 = ax2.plot_surface(X, Y, U_ANA, cmap='plasma', edgecolor='none', linewidth=0, alpha=0.9)
    ax2.set_title('Solução Analítica Exata')
    ax2.set_xlabel('Eixo X')
    ax2.set_ylabel('Eixo Y')
    fig.colorbar(surf2, ax=ax2, shrink=0.5, aspect=10) # CORRIGIDO AQUI (ax=ax2)

    # Gráfico 3: Distribuição do Erro
    ax3 = fig.add_subplot(133, projection='3d')
    surf3 = ax3.plot_surface(X, Y, U_ERRO, cmap='coolwarm', edgecolor='none', linewidth=0, alpha=0.9)
    ax3.set_title('Erro Absoluto |Num - Ana|')
    ax3.set_xlabel('Eixo X')
    ax3.set_ylabel('Eixo Y')
    fig.colorbar(surf3, ax=ax3, shrink=0.5, aspect=10) # CORRIGIDO AQUI (ax=ax3)

    # Ajustar layout para não sobrepor os títulos
    plt.tight_layout()
    
    # Exibir a janela interativa
    plt.show()
    
	# ... código do plt.show()
    plt.show()

# ESTAS DUAS LINHAS PRECISAM ESTAR NO FINAL DO ARQUIVO, ENCOSTADAS NA ESQUERDA:
if __name__ == "__main__":
    main()