import matplotlib.pyplot as plt
import numpy as np

# Ler os dados do primeiro arquivo (dados_u.txt)
dados_1 = np.loadtxt('sol_numerica.txt')
x1, y1, z1 = dados_1[:, 0], dados_1[:, 1], dados_1[:, 2]

# Ler os dados do segundo arquivo (dados_u_Sol_Anal.txt)
dados_2 = np.loadtxt('sol_analitica.txt')
x2, y2, z2 = dados_2[:, 0], dados_2[:, 1], dados_2[:, 2]

# Ler os dados do terceiro arquivo (erro.txt) - com 3 colunas
erro = np.loadtxt('error.txt')
x_erro = erro[:, 0]  # Primeira coluna (eixo X)
y_erro = erro[:, 1]  # Segunda coluna (eixo Y)
z_erro = erro[:, 2]  # Terceira coluna (erro associado ou outra variável)

# Criar uma figura com três subgráficos
fig = plt.figure(figsize=(18, 6))

# Subgráfico 1: Gráfico 3D para o primeiro arquivo (dados_u.txt)
ax1 = fig.add_subplot(131, projection='3d')
ax1.scatter(x1, y1, z1, c='b', marker='o')
ax1.set_xlabel('X')
ax1.set_ylabel('Y')
ax1.set_zlabel('Z')
ax1.set_title('Gráfico 3D - dados_u.txt')

# Subgráfico 2: Gráfico 3D para o segundo arquivo (dados_u_Sol_Anal.txt)
ax2 = fig.add_subplot(132, projection='3d')
ax2.scatter(x2, y2, z2, c='g', marker='^')
ax2.set_xlabel('X')
ax2.set_ylabel('Y')
ax2.set_zlabel('Z')
ax2.set_title('Gráfico 3D - dados_u_Sol_Anal.txt')

# Subgráfico 3: Gráfico 3D para o erro (erro.txt) - com 3 colunas
ax3 = fig.add_subplot(133, projection='3d')
ax3.scatter(x_erro, y_erro, z_erro, c='r', marker='x')
ax3.set_xlabel('X')
ax3.set_ylabel('Y')
ax3.set_zlabel('Erro')
ax3.set_title('Gráfico 3D do Erro - erro.txt')

# Exibir os gráficos
plt.tight_layout()  # Ajusta o layout para não sobrepor os gráficos
plt.show()