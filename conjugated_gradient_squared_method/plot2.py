import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import griddata

# Ler os dados do primeiro arquivo (dados_u.txt)
dados_1 = np.loadtxt('sol_numerica.txt')
x1, y1, z1 = dados_1[:, 0], dados_1[:, 1], dados_1[:, 2]

# Ler os dados do segundo arquivo (dados_u_Sol_Anal.txt)
dados_2 = np.loadtxt('sol_analitica.txt')
x2, y2, z2 = dados_2[:, 0], dados_2[:, 1], dados_2[:, 2]

# Definir a grade (grid) para interpolação
grid_x, grid_y = np.mgrid[min(x1.min(), x2.min()):max(x1.max(), x2.max()):500j, 
                           min(y1.min(), y2.min()):max(y1.max(), y2.max()):500j]

# Interpolando os dados para uma grade regular para o heatmap
grid_z1 = griddata((x1, y1), z1, (grid_x, grid_y), method='cubic')
grid_z2 = griddata((x2, y2), z2, (grid_x, grid_y), method='cubic')

# Plotando o primeiro heatmap (dados_u.txt)
plt.figure()
plt.imshow(grid_z1, extent=[grid_x.min(), grid_x.max(), grid_y.min(), grid_y.max()], origin='lower', cmap='viridis')
plt.colorbar(label='Solução Numérica')
plt.title('Distribuição de dados_u.txt')

# Plotando o segundo heatmap (dados_u_Sol_Anal.txt)
plt.figure()
plt.imshow(grid_z2, extent=[grid_x.min(), grid_x.max(), grid_y.min(), grid_y.max()], origin='lower', cmap='viridis')
plt.colorbar(label='Solução Analítica')
plt.title('Distribuição de dados_u_Sol_Anal.txt')

# Exibir os gráficos
plt.show()
