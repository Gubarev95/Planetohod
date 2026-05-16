
#Графики колебаний на экспоненциально затухающем синусоидальном рельефе

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import rcParams

# шрифты
rcParams['font.family'] = 'serif'
rcParams['font.serif'] = ['Times New Roman', 'DejaVu Serif']
rcParams['axes.unicode_minus'] = False
rcParams['axes.labelsize'] = 12
rcParams['xtick.labelsize'] = 10
rcParams['ytick.labelsize'] = 10
rcParams['legend.fontsize'] = 10

# Параметры рельефа (для огибающей)
H0 = 0.05
gamma = 0.4
V = 0.025

# Чтение данных
print("Чтение данных section5_results.dat...")
try:
    data = np.loadtxt('section5_results.dat', skiprows=1)
    t = data[:, 0]
    z = data[:, 2]       # м
    phi = data[:, 3]     # рад
    vz = data[:, 4]      # м/с
    vphi = data[:, 5]    # рад/с
    print(f"Загружено {len(t)} точек.")
except Exception as e:
    print(f"Ошибка: {e}")
    exit()

# Преобр-е единиц
z_cm = z * 100.0
phi_mrad = phi * 1000.0

# Теор огибающая возбуждения (§5.2)
envelope = H0 * 100.0 * np.exp(-gamma * V * t)  # в см

fig = plt.figure(figsize=(14, 10))
fig.suptitle('Колебания планетохода на затухающем синусоидальном рельефе\n(общий случай, a ≠ b, c > 0)',
             fontsize=14, fontweight='bold')

# (а) Вертикальные колебания
ax1 = fig.add_subplot(2, 2, 1)
ax1.plot(t, z_cm, 'b-', linewidth=1.5, label='$z(t)$')
ax1.plot(t, envelope, 'k--', linewidth=1.0, alpha=0.6, label='Огибающая $H_0 e^{-\\gamma V t}$')
ax1.plot(t, -envelope, 'k--', linewidth=1.0, alpha=0.6)
ax1.set_xlabel('Время $t$, с')
ax1.set_ylabel('Вертикальное смещение $z$, см')
ax1.set_title('(а) Вертикальные колебания', fontsize=12, fontweight='bold')
ax1.grid(True, linestyle='--', alpha=0.7)
ax1.legend(loc='upper right')
ax1.axhline(0, color='k', linewidth=0.5)

# (б) Угловые колебания
ax2 = fig.add_subplot(2, 2, 2)
ax2.plot(t, phi_mrad, 'r-', linewidth=1.5, label='$\\varphi(t)$')
ax2.set_xlabel('Время $t$, с')
ax2.set_ylabel('Угол тангажа $\\varphi$, мрад')
ax2.set_title('(б) Угловые колебания (тангаж)', fontsize=12, fontweight='bold')
ax2.grid(True, linestyle='--', alpha=0.7)
ax2.legend(loc='upper right')
ax2.axhline(0, color='k', linewidth=0.5)

# (в) Фазовый портрет вертикальных колебаний
ax3 = fig.add_subplot(2, 2, 3)
ax3.plot(z_cm, vz, 'g-', linewidth=1.0, alpha=0.7)
ax3.set_xlabel('Вертикальное смещение $z$, см')
ax3.set_ylabel('Вертикальная скорость $\\dot{z}$, м/с')
ax3.set_title('(в) Фазовый портрет вертикальных колебаний', fontsize=12, fontweight='bold')
ax3.grid(True, linestyle='--', alpha=0.7)
ax3.axhline(0, color='k', linewidth=0.5)
ax3.axvline(0, color='k', linewidth=0.5)

# (г) Фазовый портрет угловых колебаний
ax4 = fig.add_subplot(2, 2, 4)
ax4.plot(phi_mrad, vphi, 'm-', linewidth=1.0, alpha=0.7)
ax4.set_xlabel('Угол тангажа $\\varphi$, мрад')
ax4.set_ylabel('Угловая скорость $\\dot{\\varphi}$, рад/с')
ax4.set_title('(г) Фазовый портрет угловых колебаний', fontsize=12, fontweight='bold')
ax4.grid(True, linestyle='--', alpha=0.7)
ax4.axhline(0, color='k', linewidth=0.5)
ax4.axvline(0, color='k', linewidth=0.5)

plt.tight_layout(rect=[0, 0, 1, 0.96])

# Сохранение
out_file = 'section5_plots.png'
plt.savefig(out_file, dpi=300, bbox_inches='tight')

# Анализ (§5.5)
print("\n АНАЛИЗ РЕЗУЛЬТАТОВ (§5.5)")
max_z = np.max(np.abs(z_cm))
max_phi = np.max(np.abs(phi_mrad))
print(f"Максимальная амплитуда z: {max_z:.2f} см")
print(f"Максимальная амплитуда φ: {max_phi:.2f} мрад")
print("1) Отсутствие установившегося режима: амплитуды экспоненциально затухают.")
print("2) Фазовые портреты: траектории спиралеобразно сходятся к (0,0).")
print("3) Резонанс возможен только кратковременно на начальном участке (t < 1/γV).")

plt.show()