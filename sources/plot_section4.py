
# Графики затухающих колебаний планетохода с учётом демпфирования

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import rcParams
from scipy.signal import find_peaks

# шрифты
rcParams['font.family'] = 'serif'
rcParams['font.serif'] = ['Times New Roman', 'DejaVu Serif']
rcParams['axes.unicode_minus'] = False
rcParams['axes.labelsize'] = 12
rcParams['xtick.labelsize'] = 10
rcParams['ytick.labelsize'] = 10
rcParams['legend.fontsize'] = 10

# Параметры системы (для проверки)
M = 500.0
Iy = 1200.0
k = 25000.0
a = 1.3
b = 1.2
c = 0.1 * np.sqrt(M * k)  # 10% от крит

# пар-ы демпфирования (верт мода)
omega0z = np.sqrt(4 * k / M)
zeta_z = c / np.sqrt(M * k)  # отн демпфирование
omega_dz = omega0z * np.sqrt(1 - zeta_z ** 2)  # частота затухающих колеб

print("ПАРАМЕТРЫ ДЕМПФИРОВАНИЯ ")
print(f"Коэффициент демпфирования c = {c:.2f} Н·с/м")
print(f"Критическое демпфирование c_crit = {np.sqrt(M * k):.2f} Н·с/м")
print(f"Относительное демпфирование ζ = {zeta_z * 100:.1f}%")
print(f"Собственная частота ω₀ = {omega0z:.3f} рад/с")
print(f"Частота затухающих колебаний ωd = {omega_dz:.3f} рад/с")
print()

#     данные с файла
print("Чтение данных section4_results.dat...")
try:
    data = np.loadtxt('section4_results.dat', skiprows=1)
    t = data[:, 0]
    z = data[:, 2]  # метры
    phi = data[:, 3]  # радианы
    vz = data[:, 4]  # м/с
    vphi = data[:, 5]  # рад/с

    print(f"Загружено {len(t)} точек.")
    print(f"Временной интервал: [{t[0]:.3f}, {t[-1]:.3f}] с")
except Exception as e:
    print(f"Ошибка чтения файла: {e}")
    exit()

# Преобр-е единиц
z_cm = z * 100.0  # см
phi_mrad = phi * 1000.0  # мрад

fig = plt.figure(figsize=(14, 10))
fig.suptitle('Затухающие колебания планетохода с учётом демпфирования\n(общий случай, a ≠ b, c > 0)',
             fontsize=14, fontweight='bold')

# График 1: Вертикальное смещение z(t)
ax1 = fig.add_subplot(2, 2, 1)
ax1.plot(t, z_cm, 'b-', linewidth=1.5, label='z(t)')
#  экспоненциальная огибающая
envelope = 5.0 * np.exp(-zeta_z * omega0z * t)  # нач амплитуда 5 см
ax1.plot(t, envelope, 'b--', linewidth=0.8, alpha=0.5, label='огибающая')
ax1.plot(t, -envelope, 'b--', linewidth=0.8, alpha=0.5)
ax1.set_xlabel('Время $t$, с', fontsize=11)
ax1.set_ylabel('Вертикальное смещение $z$, см', fontsize=11)
ax1.set_title('(а) Затухающие вертикальные колебания', fontsize=12, fontweight='bold')
ax1.grid(True, linestyle='--', alpha=0.7)
ax1.legend(loc='upper right', fontsize=10)
ax1.axhline(y=0, color='k', linestyle='-', linewidth=0.5)

# График 2: Угол тангажа φ(t)
ax2 = fig.add_subplot(2, 2, 2)
ax2.plot(t, phi_mrad, 'r-', linewidth=1.5, label='$\\varphi$(t)')
ax2.set_xlabel('Время $t$, с', fontsize=11)
ax2.set_ylabel('Угол тангажа $\\varphi$, мрад', fontsize=11)
ax2.set_title('(б) Затухающие угловые колебания (тангаж)', fontsize=12, fontweight='bold')
ax2.grid(True, linestyle='--', alpha=0.7)
ax2.legend(loc='upper right', fontsize=10)
ax2.axhline(y=0, color='k', linestyle='-', linewidth=0.5)

# График 3: Фазовый портрет (z, vz)
ax3 = fig.add_subplot(2, 2, 3)
ax3.plot(z_cm, vz, 'g-', linewidth=1.0, alpha=0.7)
ax3.set_xlabel('Вертикальное смещение $z$, см', fontsize=11)
ax3.set_ylabel('Вертикальная скорость $\\dot{z}$, м/с', fontsize=11)
ax3.set_title('(в) Фазовый портрет (спираль затухания)', fontsize=12, fontweight='bold')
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
output_file = 'section4_plots.png'
plt.savefig(output_file, dpi=300, bbox_inches='tight')
print(f"График сохранен: {output_file}")

# Анализ затухания
print("\n АНАЛИЗ ЗАТУХАНИЯ ")
# пики для оценки декремента затухания
peaks, _ = find_peaks(np.abs(z_cm), distance=20)
if len(peaks) >= 2:
    A1 = z_cm[peaks[0]]
    A2 = z_cm[peaks[1]]
    T_measured = t[peaks[1]] - t[peaks[0]]
    delta = np.log(A1 / A2)  # логар декр
    zeta_measured = delta / np.sqrt(4 * np.pi ** 2 + delta ** 2)

    print(f"Период затухающих колебаний: {T_measured:.3f} с")
    print(f"Логарифмический декремент: δ = {delta:.3f}")
    print(f"Измеренное относительное демпфирование: ζ = {zeta_measured * 100:.2f}%")
    print(f"Теоретическое ζ = {zeta_z * 100:.2f}%")
else:
    print("Недостаточно пиков для анализа декремента.")

# Проверка диссипации энергии
E_kin = 0.5 * M * vz ** 2 + 0.5 * Iy * vphi ** 2
E_pot = k * (z + a * phi) ** 2 + k * (z - b * phi) ** 2
E_total = E_kin + E_pot

print(f"Начальная энергия: {E_total[0]:.4f} Дж")
print(f"Конечная энергия: {E_total[-1]:.4f} Дж")


plt.show()