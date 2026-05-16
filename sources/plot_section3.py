
# графики вынужденных колебаний на синусоидальном рельефе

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

# Параметры системы (для справки)
V = 3.0
lambda_m = 2.0
Omega = 2 * np.pi * V / lambda_m

# Чтение данных
print("Чтение данных section3_results.dat...")
try:
    data = np.loadtxt('section3_results.dat', skiprows=1)
    t = data[:, 0]
    z = data[:, 2]  # метры
    phi = data[:, 3]  # радианы
    vz = data[:, 4]  # м/с
    vphi = data[:, 5]  # рад/с

    print(f"Загружено {len(t)} точек.")
except Exception as e:
    print(f"Ошибка чтения файла: {e}")
    exit()

# Преобразование единиц
z_cm = z * 100.0  # см
phi_mrad = phi * 1000.0  # мрад

fig = plt.figure(figsize=(14, 10))
fig.suptitle('Вынужденные колебания планетохода на синусоидальном рельефе\n(общий случай, a ≠ b)',
             fontsize=14, fontweight='bold')

# График 1: Вертикальное смещение z(t)
ax1 = fig.add_subplot(2, 2, 1)
ax1.plot(t, z_cm, 'b-', linewidth=1.5, label='z(t)')
ax1.set_xlabel('Время $t$, с', fontsize=11)
ax1.set_ylabel('Вертикальное смещение $z$, см', fontsize=11)
ax1.set_title('(а) Вертикальные колебания', fontsize=12, fontweight='bold')
ax1.grid(True, linestyle='--', alpha=0.7)
ax1.legend(loc='upper right', fontsize=10)
ax1.axhline(y=0, color='k', linestyle='-', linewidth=0.5)

# График 2: Угол тангажа φ(t)
ax2 = fig.add_subplot(2, 2, 2)
ax2.plot(t, phi_mrad, 'r-', linewidth=1.5, label='$\\varphi$(t)')
ax2.set_xlabel('Время $t$, с', fontsize=11)
ax2.set_ylabel('Угол тангажа $\\varphi$, мрад', fontsize=11)
ax2.set_title('(б) Угловые колебания (тангаж)', fontsize=12, fontweight='bold')
ax2.grid(True, linestyle='--', alpha=0.7)
ax2.legend(loc='upper right', fontsize=10)
ax2.axhline(y=0, color='k', linestyle='-', linewidth=0.5)

# График 3: Фазовый портрет (z, vz)
ax3 = fig.add_subplot(2, 2, 3)
ax3.plot(z_cm, vz, 'g-', linewidth=1.0, alpha=0.7)
ax3.set_xlabel('Вертикальное смещение $z$, см', fontsize=11)
ax3.set_ylabel('Вертикальная скорость $\\dot{z}$, м/с', fontsize=11)
ax3.set_title('(в) Фазовый портрет вертикальных колебаний', fontsize=12, fontweight='bold')
ax3.grid(True, linestyle='--', alpha=0.7)
ax3.axhline(y=0, color='k', linestyle='-', linewidth=0.5)
ax3.axvline(x=0, color='k', linestyle='-', linewidth=0.5)

# График 4: Фазовый портрет (φ, vφ)
ax4 = fig.add_subplot(2, 2, 4)
ax4.plot(phi_mrad, vphi, 'm-', linewidth=1.0, alpha=0.7)
ax4.set_xlabel('Угол тангажа $\\varphi$, мрад', fontsize=11)
ax4.set_ylabel('Угловая скорость $\\dot{\\varphi}$, рад/с', fontsize=11)
ax4.set_title('(г) Фазовый портрет угловых колебаний', fontsize=12, fontweight='bold')
ax4.grid(True, linestyle='--', alpha=0.7)
ax4.axhline(y=0, color='k', linestyle='-', linewidth=0.5)
ax4.axvline(x=0, color='k', linestyle='-', linewidth=0.5)

plt.tight_layout(rect=[0, 0, 1, 0.96])

# Сохранение
output_file = 'section3_plots.png'
plt.savefig(output_file, dpi=300, bbox_inches='tight')

# Анализ результатов
print("\n АНАЛИЗ РЕЗУЛЬТАТОВ ")
steady_mask = t > 3.0  # отбрасываем переходный процесс
if np.any(steady_mask):
    max_z = np.max(np.abs(z_cm[steady_mask]))
    max_phi = np.max(np.abs(phi_mrad[steady_mask]))
    print(f"Амплитуда вертикальных колебаний (установившийся режим): ~{max_z:.2f} см")
    print(f"Амплитуда угловых колебаний (установившийся режим): ~{max_phi:.2f} мрад")
else:
    print("Недостаточно данных для анализа установившегося режима.")

# фазовые портреты должны показывать предельные циклы (для вынужденных колебаний)
print("\n ИНТЕРПРЕТАЦИЯ ФАЗОВЫХ ПОРТРЕТОВ ")
print("1) Замкнутые траектории → установившиеся периодические колебания")
print("2) Спираль → затухающий переходный процесс")
print("3) Разомкнутая кривая → нестационарный режим или резонанс")

plt.show()