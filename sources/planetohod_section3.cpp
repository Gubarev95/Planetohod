// Колебания планетохода на синусоидальном рельефе 
// Раздел 3 проекта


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
    long double a;   // расстояние от ЦМ до передней оси, м
    long double b;   // расстояние от ЦМ до задней оси, м
    
    // Параметры рельефа и движения
    long double H;      // амплитуда неровности, м
    long double lambda; // длина волны, м
    long double V;      // скорость движения, м/с
    
    // Вычисляемые параметры
    long double Omega; // частота возмущения, рад/с
    long double delta; // фазовый сдвиг, рад
    long double L;     // колесная база, м
}

// Правая часть системы ОДУ
// y[0] = z (вертикальное смещение)
// y[1] = phi (угол тангажа)
// y[2] = dz/dt (вертикальная скорость)
// y[3] = dphi/dt (угловая скорость)

template<class T>
T f0(T t, T y[4]) {
    return y[2];  // dz/dt
}

template<class T>
T f1(T t, T y[4]) {
    return y[3];  // dphi/dt
}

template<class T>
T f2(T t, T y[4]) {
    // M*z'' + 4k*z + 2k*(a-b)*phi = 2k*(hp + hz)
    // z'' = [ 2k*(hp + hz) - 4k*z - 2k*(a-b)*phi ] / M
    
    T hp = Params::H * std::sin(Params::Omega * t);
    T hz = Params::H * std::sin(Params::Omega * t - Params::delta);
    
    T rhs = 2.0L * Params::k * (hp + hz) 
            - 4.0L * Params::k * y[0] 
            - 2.0L * Params::k * (Params::a - Params::b) * y[1];
            
    return rhs / Params::M;
}

template<class T>
T f3(T t, T y[4]) {
    // Iy*phi'' + 2k*(a²+b²)*phi + 2k*(a-b)*z = 2k*(a*hp - b*hz)
    // phi'' = [ 2k*(a*hp - b*hz) - 2k*(a²+b²)*phi - 2k*(a-b)*z ] / Iy
    
    T hp = Params::H * std::sin(Params::Omega * t);
    T hz = Params::H * std::sin(Params::Omega * t - Params::delta);
    
    T rhs = 2.0L * Params::k * (Params::a * hp - Params::b * hz) 
            - 2.0L * Params::k * (Params::a * Params::a + Params::b * Params::b) * y[1] 
            - 2.0L * Params::k * (Params::a - Params::b) * y[0];
            
    return rhs / Params::Iy;
}

int main() {
    //  инициализация параметров 
    Params::M = 500.0L;   
    Params::Iy = 1200.0L; 
    Params::k = 25000.0L; 
    Params::a = 1.3L;     
    Params::b = 1.2L;     
    
    // параметры для синусоидального рельефа
    Params::H = 0.05L;      // 5 см амплитуда неровности
    Params::lambda = 2.0L;  // 2 метра длина волны
    Params::V = 3.0L;       // 3 м/с скорость движения
    
    // Расчет производных параметров
    Params::L = Params::a + Params::b;
    Params::Omega = 2.0L * acosl(-1.0L) * Params::V / Params::lambda;
    Params::delta = 2.0L * acosl(-1.0L) * Params::L / Params::lambda;
    
    cout << " параметры системы (рельеф синус) " << endl;
    cout << "M = " << Params::M << " кг" << endl;
    cout << "k = " << Params::k << " Н/м" << endl;
    cout << "a = " << Params::a << " м, b = " << Params::b << " м" << endl;
    cout << "Скорость V = " << Params::V << " м/с" << endl;
    cout << "Амплитуда рельефа H = " << Params::H << " м" << endl;
    cout << "Длина волны lambda = " << Params::lambda << " м" << endl;
    cout << "Частота возмущения Omega = " << Params::Omega << " рад/с" << endl;
    cout << "Фазовый сдвиг delta = " << Params::delta << " рад" << endl;
    cout << endl;
    
    // подключение RKF78 
    const char *datafile = "../sources/section3_results.dat";
    RKF78<long double, 4> RKF;
    
    RKF.f[0] = &f0<long double>;
    RKF.f[1] = &f1<long double>;
    RKF.f[2] = &f2<long double>;
    RKF.f[3] = &f3<long double>;
    
    // Начальные условия: покой (z=0, phi=0, v=0)
    long double y[4] = {0.0L, 0.0L, 0.0L, 0.0L};
    
    // Параметры интегрирования
    long double hinit = 0.001L;  
    long double hmin = 1e-8L;    
    long double TOL = 1e-10L;    
    long double t0 = 0.0L;
    long double t_end = 15.0L;   // моделируем 15 секунд
    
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