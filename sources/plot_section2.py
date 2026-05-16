
# графики свободных колебаний планетохода на ровной поверхности

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import rcParams

# шрифты
rcParams['font.family'] = 'DejaVu Sans'
rcParams['axes.unicode_minus'] = False

# Параметры планеохода
M = 500.0    # кг
Iy = 1200.0  # кг·м²
k = 25000.0  # Н/м
a = 1.3      # м
b = 1.2      # м
L = a + b    # м

# Расчет собственных частот (для симметричного случая)
omega0z = np.sqrt(4 * k / M)
omega0phi = L * np.sqrt(k / Iy)
T0z = 2 * np.pi / omega0z
T0phi = 2 * np.pi / omega0phi

print(" ПАРАМЕТРЫ СИСТЕМЫ ")
print(f"M = {M} кг")
print(f"Iy = {Iy} кг·м²")
print(f"k = {k} Н/м")
print(f"a = {a} м")
print(f"b = {b} м")
print(f"L = {L} м")
print()
print(" СОБСТВЕННЫЕ ЧАСТОТЫ (оценка) ")
print(f"omega0z = {omega0z:.4f} рад/с")
print(f"T0z = {T0z:.4f} с")
print(f"omega0phi = {omega0phi:.4f} рад/с")
print(f"T0phi = {T0phi:.4f} с")
print()

#  данные из файла
data = np.loadtxt('section2_results.dat', skiprows=1)

t = data[:, 0]      # время
h = data[:, 1]      # шаг интегрирования
z = data[:, 2]      # вертикальное смещение
phi = data[:, 3]    # угол тангажа
vz = data[:, 4]     # вертикальная скорость
vphi = data[:, 5]   # угловая скорость

print(f"Загружено {len(t)} точек")
print(f"Временной интервал: [{t[0]:.3f}, {t[-1]:.3f}] с")
print(f"Средний шаг интегрирования: {np.mean(h):.6f} с")
print()

# Создание графиков
fig = plt.figure(figsize=(14, 10))
fig.suptitle('Свободные колебания планетохода на ровной поверхности\n(консервативная система, a ≠ b)',
             fontsize=14, fontweight='bold')

# График 1: Вертикальное смещение z(t)
ax1 = fig.add_subplot(2, 2, 1)
ax1.plot(t, z * 100, 'b-', linewidth=1.5, label='z(t)')  # перевод в см
ax1.set_xlabel('Время $t$, с', fontsize=11)
ax1.set_ylabel('Вертикальное смещение $z$, см', fontsize=11)
ax1.set_title('(а) Вертикальные колебания', fontsize=12, fontweight='bold')
ax1.grid(True, linestyle='--', alpha=0.7)
ax1.legend(loc='upper right', fontsize=10)
ax1.axhline(y=0, color='k', linestyle='-', linewidth=0.5)

# График 2: Угол тангажа phi(t)
ax2 = fig.add_subplot(2, 2, 2)
ax2.plot(t, phi * 1000, 'r-', linewidth=1.5, label='$\\varphi$(t)')  # перевод в мрад
ax2.set_xlabel('Время $t$, с', fontsize=11)
ax2.set_ylabel('Угол тангажа $\\varphi$, мрад', fontsize=11)
ax2.set_title('(б) Угловые колебания (тангаж)', fontsize=12, fontweight='bold')
ax2.grid(True, linestyle='--', alpha=0.7)
ax2.legend(loc='upper right', fontsize=10)
ax2.axhline(y=0, color='k', linestyle='-', linewidth=0.5)

# График 3: Фазовый портрет (z, vz)
ax3 = fig.add_subplot(2, 2, 3)
ax3.plot(z * 100, vz, 'g-', linewidth=1.0, alpha=0.7)
ax3.set_xlabel('Вертикальное смещение $z$, см', fontsize=11)
ax3.set_ylabel('Вертикальная скорость $\\dot{z}$, м/с', fontsize=11)
ax3.set_title('(в) Фазовый портрет вертикальных колебаний', fontsize=12, fontweight='bold')
ax3.grid(True, linestyle='--', alpha=0.7)
ax3.axhline(y=0, color='k', linestyle='-', linewidth=0.5)
ax3.axvline(x=0, color='k', linestyle='-', linewidth=0.5)

# График 4: Фазовый портрет (phi, vphi)
ax4 = fig.add_subplot(2, 2, 4)
ax4.plot(phi * 1000, vphi, 'm-', linewidth=1.0, alpha=0.7)
ax4.set_xlabel('Угол тангажа $\\varphi$, мрад', fontsize=11)
ax4.set_ylabel('Угловая скорость $\\dot{\\varphi}$, рад/с', fontsize=11)
ax4.set_title('(г) Фазовый портрет угловых колебаний', fontsize=12, fontweight='bold')
ax4.grid(True, linestyle='--', alpha=0.7)
ax4.axhline(y=0, color='k', linestyle='-', linewidth=0.5)
ax4.axvline(x=0, color='k', linestyle='-', linewidth=0.5)

plt.tight_layout(rect=[0, 0, 1, 0.96])

# Сохранение графика
output_file = 'section2_plots.png'
plt.savefig(output_file, dpi=300, bbox_inches='tight')

# Доп инфа
print("\n АНАЛИЗ РЕЗУЛЬТАТОВ ")
print(f"Максимальное отклонение z: {np.max(np.abs(z))*100:.4f} см")
print(f"Максимальный угол phi: {np.max(np.abs(phi))*1000:.4f} мрад")
print(f"Максимальная скорость vz: {np.max(np.abs(vz)):.4f} м/с")
print(f"Максимальная угловая скорость vphi: {np.max(np.abs(vphi)):.4f} рад/с")

# Проверка сохранения энергии (для консервативной системы)
# E = T + U = 0.5*M*vz² + 0.5*Iy*vphi² + k*(z+a*phi)² + k*(z-b*phi)²
T = 0.5 * M * vz**2 + 0.5 * Iy * vphi**2
U = k * (z + a * phi)**2 + k * (z - b * phi)**2
E = T + U

E_initial = E[0]
E_relative_error = np.abs(E - E_initial) / np.abs(E_initial) * 100

print(f"Начальная энергия: {E_initial:.6f} Дж")
print(f"Конечная энергия: {E[-1]:.6f} Дж")
print(f"Максимальная относительная погрешность энергии: {np.max(E_relative_error):.6e} %")
print(f"Средняя относительная погрешность энергии: {np.mean(E_relative_error):.6e} %")

plt.show()