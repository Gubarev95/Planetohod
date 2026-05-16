// Свободные колебания планетохода на ровной поверхности (консервативная система)
// Раздел 2 проекта
 
#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>


#include "../include/rkf78.hpp"

using namespace std;


// Параметры системы (глобальные для доступа из RHS функций)
namespace Params {
    long double M;   // масса платформы, кг
    long double Iy;  // момент инерции, кг·м²
    long double k;   // жесткость пружины, Н/м
    long double a;   // расстояние от ЦМ до передней оси, м
    long double b;   // расстояние от ЦМ до задней оси, м
}

// Правая часть системы ОДУ
// y[0] = z (вертикальное смещение)
// y[1] = phi (угол тангажа)
// y[2] = dz/dt (вертикальная скорость)
// y[3] = dphi/dt (угловая скорость)

template<class T>
T f0(T t, T y[4]) {
    return y[2];  // dz/dt = vz
}

template<class T>
T f1(T t, T y[4]) {
    return y[3];  // dphi/dt = vphi
}

template<class T>
T f2(T t, T y[4]) {
    // M*z'' + 4k*z + 2k*(a-b)*phi = 0
    // z'' = -(4k*z + 2k*(a-b)*phi) / M
    return -(4.0L * Params::k * y[0] + 2.0L * Params::k * (Params::a - Params::b) * y[1]) / Params::M;
}

template<class T>
T f3(T t, T y[4]) {
    // Iy*phi'' + 2k*(a²+b²)*phi + 2k*(a-b)*z = 0
    // phi'' = -(2k*(a²+b²)*phi + 2k*(a-b)*z) / Iy
    return -(2.0L * Params::k * (Params::a * Params::a + Params::b * Params::b) * y[1] + 
             2.0L * Params::k * (Params::a - Params::b) * y[0]) / Params::Iy;
}

int main() {
    // Параметры планетохода 
    Params::M = 500.0L;   // масса, кг
    Params::Iy = 1200.0L; // момент инерции, кг·м²
    Params::k = 25000.0L; // жесткость пружины, Н/м
    Params::a = 1.3L;     // расстояние до передней оси, м (несимметричный случай)
    Params::b = 1.2L;     // расстояние до задней оси, м
    
    // Расчет собственных частот для симметричного случая
    long double L = Params::a + Params::b;
    long double omega0z = sqrtl(4.0L * Params::k / Params::M);
    long double omega0phi = L * sqrtl(Params::k / Params::Iy);
    long double T0z = 2.0L * acosl(-1.0L) / omega0z;
    long double T0phi = 2.0L * acosl(-1.0L) / omega0phi;
    
    cout << " ПАРАМЕТРЫ СИСТЕМЫ " << endl;
    cout << "M = " << Params::M << " кг" << endl;
    cout << "Iy = " << Params::Iy << " кг·м²" << endl;
    cout << "k = " << Params::k << " Н/м" << endl;
    cout << "a = " << Params::a << " м" << endl;
    cout << "b = " << Params::b << " м" << endl;
    cout << "L = " << L << " м" << endl;
    cout << "a-b = " << (Params::a - Params::b) << " м (связь мод)" << endl;
    cout << endl;
    cout << " СОБСТВЕННЫЕ ЧАСТОТЫ (оценка) " << endl;
    cout << "omega0z = " << omega0z << " рад/с" << endl;
    cout << "f0z = " << omega0z / (2.0L * acosl(-1.0L)) << " Гц" << endl;
    cout << "T0z = " << T0z << " с" << endl;
    cout << "omega0phi = " << omega0phi << " рад/с" << endl;
    cout << "f0phi = " << omega0phi / (2.0L * acosl(-1.0L)) << " Гц" << endl;
    cout << "T0phi = " << T0phi << " с" << endl;
    cout << endl;
    
    // Инициализация RKF78 
    const char *datafile = "../sources/section2_results.dat";
    RKF78<long double, 4> RKF;
    
    RKF.f[0] = &f0<long double>;
    RKF.f[1] = &f1<long double>;
    RKF.f[2] = &f2<long double>;
    RKF.f[3] = &f3<long double>;
    
    // Начальные условия: z(0) = 0.05 м, phi(0) = 0.02 рад, скорости = 0
    long double y[4] = {0.05L, 0.02L, 0.0L, 0.0L};
    
    // Параметры интегрирования
    long double hinit = 0.001L;  // начальный шаг, с
    long double hmin = 1e-8L;    // минимальный шаг
    long double TOL = 1e-10L;    // точность
    long double t0 = 0.0L;
    long double t_end = 10.0L;   // время моделирования (несколько периодов)
    
    cout << "ПАРАМЕТРЫ ИНТЕГРИРОВАНИЯ" << endl;
    cout << "Начальный шаг h = " << hinit << " с" << endl;
    cout << "Минимальный шаг hmin = " << hmin << " с" << endl;
    cout << "Точность TOL = " << TOL << endl;
    cout << "Время моделирования: [" << t0 << ", " << t_end << "] с" << endl;
    cout << "Начальные условия:" << endl;
    cout << "  z(0) = " << y[0] << " м" << endl;
    cout << "  phi(0) = " << y[1] << " рад" << endl;
    cout << "  z'(0) = " << y[2] << " м/с" << endl;
    cout << "  phi'(0) = " << y[3] << " рад/с" << endl;
    cout << endl;
    
    try {
        cout << "Запуск численного интегрирования..." << endl;
        RKF.solve(hinit, hmin, y, TOL, t0, t_end, datafile);
        cout << "Интегрирование завершено успешно!" << endl;
        cout << "Результаты сохранены в: " << datafile << endl;
    } catch (const invalid_argument& e) {
        cerr << "Ошибка интегрирования: " << e.what() << endl;
        return 1;
    }
    
    return 0;
}