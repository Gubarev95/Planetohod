// Свободные колебания планетохода с учётом демпфирования (консервативная + диссипация)
// Раздел 4 проекта
 

#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include "../include/rkf78.hpp"

using namespace std;

// Параметры системы
namespace Params {
    long double M;   // масса платформы, кг
    long double Iy;  // момент инерции, кг·м²
    long double k;   // жесткость пружины, Н/м
    long double c;   // коэффициент демпфирования, Н·с/м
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
    // M*z'' + 4c*z' + 2c*(a-b)*phi' + 4k*z + 2k*(a-b)*phi = 0
    // z'' = [ -4c*vz - 2c*(a-b)*vphi - 4k*z - 2k*(a-b)*phi ] / M
    
    T vz = y[2];
    T vphi = y[3];
    T z = y[0];
    T phi = y[1];
    
    T rhs = -4.0L * Params::c * vz 
            - 2.0L * Params::c * (Params::a - Params::b) * vphi 
            - 4.0L * Params::k * z 
            - 2.0L * Params::k * (Params::a - Params::b) * phi;
            
    return rhs / Params::M;
}

template<class T>
T f3(T t, T y[4]) {
    // Iy*phi'' + 2c*(a²+b²)*phi' + 2c*(a-b)*z' + 2k*(a²+b²)*phi + 2k*(a-b)*z = 0
    // phi'' = [ -2c*(a²+b²)*vphi - 2c*(a-b)*vz - 2k*(a²+b²)*phi - 2k*(a-b)*z ] / Iy
    
    T vz = y[2];
    T vphi = y[3];
    T z = y[0];
    T phi = y[1];
    
    T rhs = -2.0L * Params::c * (Params::a * Params::a + Params::b * Params::b) * vphi 
            - 2.0L * Params::c * (Params::a - Params::b) * vz 
            - 2.0L * Params::k * (Params::a * Params::a + Params::b * Params::b) * phi 
            - 2.0L * Params::k * (Params::a - Params::b) * z;
            
    return rhs / Params::Iy;
}

int main() {
    // Инициализация параметров  
    Params::M = 500.0L;   
    Params::Iy = 1200.0L; 
    Params::k = 25000.0L; 
    Params::a = 1.3L;     
    Params::b = 1.2L;     
    
    // параметр: коэффициент демпфирования
    // Выберем значение в области малого демпфирования (c < √(Mk))
    long double c_crit = sqrtl(Params::M * Params::k); // критическое демпфирование
    Params::c = 0.1L * c_crit; // 10% от критического - затухающие колебания
    
    cout << " парметры системы (с демпфированием) " << endl;
    cout << "M = " << Params::M << " кг" << endl;
    cout << "Iy = " << Params::Iy << " кг·м²" << endl;
    cout << "k = " << Params::k << " Н/м" << endl;
    cout << "a = " << Params::a << " м, b = " << Params::b << " м" << endl;
    cout << "c = " << Params::c << " Н·с/м" << endl;
    cout << "c_crit = " << c_crit << " Н·с/м (крит демпфирование)" << endl;
    cout << "c/c_crit = " << Params::c / c_crit * 100.0L << "%" << endl;
    cout << endl;
    
    // Расчет собственных частот (без демпфирования)
    long double L = Params::a + Params::b;
    long double omega0z = sqrtl(4.0L * Params::k / Params::M);
    long double omega0phi = L * sqrtl(Params::k / Params::Iy);
    cout << " собств частоты (без демпфирования) " << endl;
    cout << "omega0z = " << omega0z << " рад/с" << endl;
    cout << "f0z = " << omega0z / (2.0L * acosl(-1.0L)) << " Гц" << endl;
    cout << "omega0phi = " << omega0phi << " рад/с" << endl;
    cout << "f0phi = " << omega0phi / (2.0L * acosl(-1.0L)) << " Гц" << endl;
    cout << endl;
    
    // подключение RKF78 
    const char *datafile = "../sources/section4_results.dat";
    RKF78<long double, 4> RKF;
    
    RKF.f[0] = &f0<long double>;
    RKF.f[1] = &f1<long double>;
    RKF.f[2] = &f2<long double>;
    RKF.f[3] = &f3<long double>;
    
    // нач усл
    long double y[4] = {0.05L, 0.02L, 0.0L, 0.0L}; // z(0)=5см, phi(0)=0.02рад
    
    // Пар-ы интегр-я
    long double hinit = 0.001L;  
    long double hmin = 1e-8L;    
    long double TOL = 1e-10L;    
    long double t0 = 0.0L;
    long double t_end = 15.0L;   // увеличим время, чтоб увидеть затухание
    
    cout << "Запуск интегрирования..." << endl;
    
    try {
        RKF.solve(hinit, hmin, y, TOL, t0, t_end, datafile);
        cout << "Успешно! Результаты в: " << datafile << endl;
    } catch (const invalid_argument& e) {
        cerr << "Ошибка: " << e.what() << endl;
        return 1;
    }
    
    return 0;
}