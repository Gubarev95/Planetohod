// Несимметричная платформа на экспоненциально затухающем синусоидальном рельефе
// Раздел 5 проекта


#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include "../include/rkf78.hpp"

using namespace std;

// Константа pi для long double
const long double PI = acosl(-1.0L);

namespace Params {
    // Параметры планетохода
    long double M;   // масса, кг
    long double Iy;  // момент инерции, кг·м²
    long double k;   // жесткость пружины, Н/м
    long double c;   // коэф демпфирования, Н·с/м
    long double a;   // расст до передней оси, м
    long double b;   // расст до задней оси, м
    long double L;   // колёсная база, м
    
    // Параметры рельефа 
    long double H0;     // нач ампл неровностей, м
    long double gamma;  // коэф пространственного затухания, м⁻¹
    long double omega;  // пространств частота, рад/м
    long double V;      // ск-сть движения, м/с
    
    // Вычисляемые кинемат параметры
    long double Omega;  // частота возбуждения, рад/с
    long double delta;  // фазовый сдвиг, рад
}

// Правая часть системы ОДУ
// y[0] = z, y[1] = phi, y[2] = vz, y[3] = vphi

template<class T> T f0(T t, T y[4]) { return y[2]; }
template<class T> T f1(T t, T y[4]) { return y[3]; }

template<class T>
T f2(T t, T y[4]) {
    // Кинематика возбуждения
    T exp_decay = std::exp(-Params::gamma * Params::V * t);
    T e_gamma_L = std::exp(Params::gamma * Params::L);
    
    T sin_Ot      = std::sin(Params::Omega * t);
    T cos_Ot      = std::cos(Params::Omega * t);
    T sin_Ot_del  = std::sin(Params::Omega * t - Params::delta);
    T cos_Ot_del  = std::cos(Params::Omega * t - Params::delta);
    
    T hp  = Params::H0 * exp_decay * sin_Ot;
    T hz  = Params::H0 * exp_decay * e_gamma_L * sin_Ot_del;
    T hp_d = Params::H0 * exp_decay * (-Params::gamma * Params::V * sin_Ot + Params::Omega * cos_Ot);
    T hz_d = Params::H0 * exp_decay * e_gamma_L * (-Params::gamma * Params::V * sin_Ot_del + Params::Omega * cos_Ot_del);
    
    // Правые части уравнений
    T Fz = 2.0L * Params::c * (hp_d + hz_d) + 2.0L * Params::k * (hp + hz);
    
    // Уравнение для z
    // M*z'' + 4c*vz + 2c*(a-b)*vphi + 4k*z + 2k*(a-b)*phi = Fz
    T rhs = Fz 
            - 4.0L * Params::c * y[2] 
            - 2.0L * Params::c * (Params::a - Params::b) * y[3] 
            - 4.0L * Params::k * y[0] 
            - 2.0L * Params::k * (Params::a - Params::b) * y[1];
            
    return rhs / Params::M;
}

template<class T>
T f3(T t, T y[4]) {
    T exp_decay = std::exp(-Params::gamma * Params::V * t);
    T e_gamma_L = std::exp(Params::gamma * Params::L);
    
    T sin_Ot      = std::sin(Params::Omega * t);
    T cos_Ot      = std::cos(Params::Omega * t);
    T sin_Ot_del  = std::sin(Params::Omega * t - Params::delta);
    T cos_Ot_del  = std::cos(Params::Omega * t - Params::delta);
    
    T hp  = Params::H0 * exp_decay * sin_Ot;
    T hz  = Params::H0 * exp_decay * e_gamma_L * sin_Ot_del;
    T hp_d = Params::H0 * exp_decay * (-Params::gamma * Params::V * sin_Ot + Params::Omega * cos_Ot);
    T hz_d = Params::H0 * exp_decay * e_gamma_L * (-Params::gamma * Params::V * sin_Ot_del + Params::Omega * cos_Ot_del);
    
    // §5.3: Правая часть для угла
    T Fphi = 2.0L * Params::c * (Params::a * hp_d - Params::b * hz_d) 
             + 2.0L * Params::k * (Params::a * hp - Params::b * hz);
             
    // Уравнение для phi
    // Iy*phi'' + 2c*(a²+b²)*vphi + 2c*(a-b)*vz + 2k*(a²+b²)*phi + 2k*(a-b)*z = Fphi
    T rhs = Fphi 
            - 2.0L * Params::c * (Params::a*Params::a + Params::b*Params::b) * y[3] 
            - 2.0L * Params::c * (Params::a - Params::b) * y[2] 
            - 2.0L * Params::k * (Params::a*Params::a + Params::b*Params::b) * y[1] 
            - 2.0L * Params::k * (Params::a - Params::b) * y[0];
            
    return rhs / Params::Iy;
}

int main() {
    // Параметры планетохода
    Params::M = 500.0L;   
    Params::Iy = 1200.0L; 
    Params::k = 25000.0L; 
    Params::a = 1.3L;     
    Params::b = 1.2L;     
    Params::L = Params::a + Params::b;
    Params::c = 0.1L * sqrtl(Params::M * Params::k); // малое демпфирование
    
    // Пар-ы рельефа 
    Params::H0 = 0.05L;     // 5 см
    Params::gamma = 0.4L;   // м⁻¹ (затухание амплитуды по пути)
    Params::omega = 3.0L;   // рад/м
    Params::V = 0.025L;       // м/с
    
    // Производные параметры 
    Params::Omega = Params::omega * Params::V;
    Params::delta = Params::omega * Params::L;
    
    cout << " парметры сист " << endl;
    cout << "Параметры планетохода: M=" << Params::M << "кг, k=" << Params::k << "Н/м, a≠b" << endl;
    cout << "Рельеф: h(x)=H0*exp(-γx)*sin(ωx)" << endl;
    cout << "H0=" << Params::H0 << "м, γ=" << Params::gamma << "м⁻¹, ω=" << Params::omega << "рад/м" << endl;
    cout << "V=" << Params::V << "м/с => Ω=" << Params::Omega << "рад/с, δ=" << Params::delta << "рад" << endl;
    cout << endl;
    
    // подключение RKF78
    const char *datafile = "../sources/section5_results.dat";
    RKF78<long double, 4> RKF;
    
    RKF.f[0] = &f0<long double>;
    RKF.f[1] = &f1<long double>;
    RKF.f[2] = &f2<long double>;
    RKF.f[3] = &f3<long double>;
    
    // Нач усл (покой с малым возмущением)
    long double y[4] = {0.05L, 0.02L, 0.0L, 0.0L};
    
    // Параметры интегрирования
    long double hinit = 0.001L;  
    long double hmin = 1e-8L;    
    long double TOL = 1e-10L;    
    long double t0 = 0.0L;
    long double t_end = 20.0L;   // достаточно для полного затухания возбуждения
    
    cout << "Запуск численного интегрирования..." << endl;
    try {
        RKF.solve(hinit, hmin, y, TOL, t0, t_end, datafile);
        cout << "Готово! Результаты: " << datafile << endl;
    } catch (const invalid_argument& e) {
        cerr << "Ошибка: " << e.what() << endl;
        return 1;
    }
    return 0;
}