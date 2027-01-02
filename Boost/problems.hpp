// The 101 test problems of C#/Root.Benchmark/BenchmarkProblems.cs in C++.
//
// Each function is written once, as a generic lambda. With double it does the same operations
// as the C# lambda. With Jet it also gives f' and f'', which the Newton, Halley and Schroder
// iterations of Boost need.
#pragma once

#include <cmath>
#include <vector>

namespace bench {

inline constexpr double PI = 3.14159265358979323846;
inline constexpr double E = 2.71828182845904523536;

// ---------------------------------------------------------------------------
// Forward-mode automatic differentiation to second order
// ---------------------------------------------------------------------------
struct Jet {
    double v, d, dd; // f, f', f''
    Jet(double v = 0.0, double d = 0.0, double dd = 0.0) : v(v), d(d), dd(dd) {}
};

inline Jet operator-(Jet a) { return {-a.v, -a.d, -a.dd}; }
inline Jet operator+(Jet a, Jet b) { return {a.v + b.v, a.d + b.d, a.dd + b.dd}; }
inline Jet operator-(Jet a, Jet b) { return {a.v - b.v, a.d - b.d, a.dd - b.dd}; }
inline Jet operator*(Jet a, Jet b) {
    return {a.v * b.v, a.d * b.v + a.v * b.d, a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd};
}
inline Jet operator/(Jet a, Jet b) {
    double q = a.v / b.v, dq = (a.d - q * b.d) / b.v;
    return {q, dq, (a.dd - 2.0 * dq * b.d - q * b.dd) / b.v};
}
inline bool operator<=(Jet a, double b) { return a.v <= b; }
inline bool operator<(Jet a, double b) { return a.v < b; }
inline bool operator>(Jet a, double b) { return a.v > b; }
inline bool operator==(Jet a, double b) { return a.v == b; }
inline bool operator!=(Jet a, double b) { return a.v != b; }

using std::abs, std::atan, std::cbrt, std::ceil, std::cos, std::exp, std::floor, std::log,
      std::pow, std::sin, std::sqrt, std::tan;

// g(u) from g, g' and g'' at u.v
inline Jet chain(Jet u, double g, double g1, double g2) {
    return {g, g1 * u.d, g2 * u.d * u.d + g1 * u.dd};
}
inline Jet pow(Jet u, double p) {
    return chain(u, pow(u.v, p), p * pow(u.v, p - 1.0), p * (p - 1.0) * pow(u.v, p - 2.0));
}
inline Jet pow(double c, Jet u) {
    double g = pow(c, u.v), l = log(c);
    return chain(u, g, l * g, l * l * g);
}
inline Jet exp(Jet u) { double g = exp(u.v); return chain(u, g, g, g); }
inline Jet log(Jet u) { return chain(u, log(u.v), 1.0 / u.v, -1.0 / (u.v * u.v)); }
inline Jet sin(Jet u) { double s = sin(u.v); return chain(u, s, cos(u.v), -s); }
inline Jet cos(Jet u) { double c = cos(u.v); return chain(u, c, -sin(u.v), -c); }
inline Jet tan(Jet u) { double t = tan(u.v), g = 1.0 + t * t; return chain(u, t, g, 2.0 * t * g); }
inline Jet atan(Jet u) {
    double g = 1.0 / (1.0 + u.v * u.v);
    return chain(u, atan(u.v), g, -2.0 * u.v * g * g);
}
inline Jet sqrt(Jet u) { double s = sqrt(u.v); return chain(u, s, 0.5 / s, -0.25 / (s * u.v)); }
inline Jet cbrt(Jet u) {
    double c = cbrt(u.v);
    return chain(u, c, c / (3.0 * u.v), -2.0 * c / (9.0 * u.v * u.v));
}
inline Jet abs(Jet u) { return u.v < 0.0 ? -u : u; }
inline Jet ceil(Jet u) { return ceil(u.v); }
inline Jet floor(Jet u) { return floor(u.v); }

inline double sign(double x) { return x > 0.0 ? 1.0 : x < 0.0 ? -1.0 : x; }
inline Jet sign(Jet x) { return sign(x.v); }

// ---------------------------------------------------------------------------
// Problems
// ---------------------------------------------------------------------------
using Function = double (*)(double);
using JetFunction = Jet (*)(Jet);

struct Problem {
    const char *name;
    Function f;
    JetFunction jet;
    double a, b;
    std::vector<double> roots; // empty: f has no root, it only jumps through zero or has a pole
    bool dense = false;        // too many roots to list: accept a sign change within the tolerance
};

inline std::vector<Problem> make_problems() {
    std::vector<Problem> ps;
    auto add = [&ps](const char *name, double a, double b, std::vector<double> roots, auto f) {
        ps.push_back({name, f, f, a, b, std::move(roots)});
    };
#define F(...) [](auto x) -> decltype(x) { return __VA_ARGS__; }

    // The sawtooth functions f82 and f83 have the 101 roots (20*n + 1)/2020, n = -45...55
    std::vector<double> sawtooth;
    for (int n = -45; n <= 55; ++n)
        sawtooth.push_back((20 * n + 1) / 2020.0);

    // Sergio Galdino. A family of regula falsi root-finding methods
    add("f01", 0.5, 1.5, {1}, F(pow(x, 3) - 1));
    add("f02", 0.1, 1, {0.39942229171096819}, F(pow(x, 2)*(pow(x, 2)/3 + sqrt(2.0)*sin(x)) - sqrt(3.0)/18));
    add("f03", 0.1, 1, {pow(11, -1.0/11.0)}, F(11*pow(x, 11) - 1));
    add("f04", -1.8, 0, {-1}, F(pow(x, 3) + 1));
    add("f05", 2, 3, {2.09455148154232659}, F(pow(x, 3) - 2*x - 5));
    add("f06", 0, 1, {0.138257155056824076}, F(2*x*exp(-5.0) + 1 - 2*exp(-5*x)));
    add("f07", 0, 1, {0.069314088687023473}, F(2*x*exp(-10.0) + 1 - 2*exp(-10*x)));
    add("f08", 0, 1, {0.034657359020853851}, F(2*x*exp(-20.0) + 1 - 2*exp(-20*x)));
    add("f09", 0, 1, {(5 - sqrt(17.0))/8}, F((1 + pow(1 - 5, 2))*pow(x, 2) - pow(1 - 5*x, 2)));
    add("f10", 0, 1, {(10 - sqrt(82.0))/18}, F((1 + pow(1 - 10, 2))*pow(x, 2) - pow(1 - 10*x, 2)));
    add("f11", 0, 1, {(20 - sqrt(362.0))/38}, F((1 + pow(1 - 20, 2))*pow(x, 2) - pow(1 - 20*x, 2)));
    add("f12", 0, 1, {0.34595481584824202}, F(pow(x, 2) - pow(1 - x, 5)));
    add("f13", 0, 1, {0.24512233375330725}, F(pow(x, 2) - pow(1 - x, 10)));
    add("f14", 0, 1, {0.16492095727644096}, F(pow(x, 2) - pow(1 - x, 20)));
    add("f15", 0, 1, {0.0036171081789040634}, F((1 + pow(1 - 5, 4))*x - pow(1 - 5*x, 4)));
    add("f16", 0, 1, {0.0001514713347838914}, F((1 + pow(1 - 10, 4))*x - pow(1 - 10*x, 4)));
    add("f17", 0, 1, {7.668595122185337e-6}, F((1 + pow(1 - 20, 4))*x - pow(1 - 20*x, 4)));
    add("f18", 0, 1, {0.5161535187579336}, F(exp(-5*x)*(x - 1) + pow(x, 5)));
    add("f19", 0, 1, {0.5395222269084159}, F(exp(-10*x)*(x - 1) + pow(x, 10)));
    add("f20", 0, 1, {0.5527046666784878}, F(exp(-20*x)*(x - 1) + pow(x, 20)));
    add("f21", 0, 1, {0.40999201798913715}, F(pow(x, 2) + sin(x/5) - 1.0/4.0));
    add("f22", 0, 1, {0.4525091455776412}, F(pow(x, 2) + sin(x/10) - 1.0/4.0));
    add("f23", 0, 1, {0.4756268485960624}, F(pow(x, 2) + sin(x/20) - 1.0/4.0));
    add("f24", 2.6, 4.6, {3}, F((x + 2)*(x + 1)*pow(x - 3, 3)));
    add("f25", 3.6, 5.6, {4}, F(pow(x - 4, 5)*log(x)));
    add("f26", 2, 4, {2.4745767873698292}, F(pow(sin(x) - x/4, 3)));
    add("f27", 1, 3, {1.88889}, [](auto x) -> decltype(x) {
        auto p = x + 1.11111;
        return (81 - p*(108 - p*(54 - p*(12 - p))))*sign(p - 3);
    });
    add("f28", 7, 8, {7.143}, F(sin(pow(x - 7.143, 3))));
    add("f29", 2.6, 4.6, {3}, F(exp(pow(x - 3, 5)) - 1));
    add("f30", 4, 5, {4.267168304542125}, F(exp(pow(x - 3, 5)) - exp(x - 1)));
    // Our functions
    add("f31", 0.05, 5, {1/PI}, F(PI - 1/x));
    add("f32", 0, 1.5, {atan(4.0)}, F(4 - tan(x)));
    // Steven A. Stage. Comments on An Improvement to the Brent's Method
    add("f33", 0, 4, {0.8654740331016144}, F(cos(x) - pow(x, 3)));
    add("f34", -11, 9, {0.7390851332151607}, F(cos(x) - x));
    add("f35", -11, 9, {2.0/3.0 - 0.01}, F(sqrt(abs(x - 2.0/3.0))*(x <= 2.0/3.0 ? 1 : -1) - 0.1));
    add("f36", -11, 9, {2.0/3.0}, F(pow(abs(x - 2.0/3.0), 0.2)*(x <= 2.0/3.0 ? 1 : -1)));
    add("f37", -11, 9, {7.0/9.0}, F(pow(x - 7.0/9.0, 3) + (x - 7.0/9.0)*1e-3));
    add("f38", -11, 9, {}, F(x <= 1.0/3.0 ? -0.5 : 0.5));
    add("f39", -11, 9, {}, F(x <= 1.0/3.0 ? -1e-3 : 1 - 1e-3));
    add("f40", -11, 9, {}, F(x == 0 ? decltype(x)(0.0) : 1/(x - 2.0/3.0)));
    // A. Swift and G.R. Lindfield. Comparison of a Continuation Method with Brents Method
    // for the Numerical Solution of a Single Nonlinear Equation
    add("f41", 0, 10, {0.13825715505682407}, F(2*x*exp(-5.0) - 2*exp(-5*x) + 1));
    add("f42", 0, PI, {1, 2, 3}, F((pow(x, 2) - x - 6)*(pow(x, 2) - 3*x + 2)));
    add("f43", -1, 1.5, {0}, F(pow(x, 3)));
    add("f44", -1, 1.5, {0}, F(pow(x, 5)));
    add("f45", -1, 1.5, {0}, F(pow(x, 7)));
    add("f46", 0.09, 0.7, {0.10162439229354954}, F((exp(-5*x) - x - 0.5)/pow(x, 5)));
    add("f47", 0.0005, 0.5, {0.007732523200612798}, F(1/sqrt(x) - 2*log(5e3*sqrt(x)) + 0.8));
    add("f48", 0.0005, 0.5, {0.0012763049457355643}, F(1/sqrt(x) - 2*log(5e7*sqrt(x)) + 0.8));
    add("f49", -1, 1, {-0.6823278038280193}, F(x <= 0 ? -pow(x, 3) - x - 1 : pow(x, 1.0/3.0) - x - 1));
    add("f50", -3, 2, {-2.1038034027355366}, F(pow(x, 3) - 2*x - x + 3));
    add("f51", 0.5, 5, {1}, F(log(x)));
    add("f52", 0.5, 8, {1.0000408355647268}, F((10 - x)*exp(-10*x) - pow(x, 10) + 1));
    add("f53", 1.0, 4, {1.6968123868097515}, F(exp(sin(x)) - x - 1));
    add("f54", 0.1, PI/3, {0.5235987755982989}, F(2*sin(x) - 1));
    add("f55", 0.0, 1.5, {1}, F((x - 1)*exp(-x)));
    add("f56", 1.5, 3, {2}, F(pow(x - 1, 3) - 1));
    add("f57", 2.6, 3.5, {3}, F(exp(pow(x, 2) + 7*x - 30) - 1));
    add("f58", 1.0, 8, {tan(1.0)}, F(atan(x) - 1));
    add("f59", 0.2, 3, {1.2564312086261697}, F(exp(x) - 2*x - 1));
    add("f60", 0.0, 2, {0.3544631043750253}, F(exp(-x) - x - sin(x)));
    add("f61", -1, 2, {1.4044916482153411}, F(pow(x, 2) - pow(sin(x), 2) - 1));
    add("f62", PI/2, PI, {1.895494267033981}, F(sin(x) - x/2));
    // Oliveira I. F. D., Takahashi R. H. C. An Enhancement of the Bisection Method Average
    // Performance Preserving Minmax Optimality
    add("f63", -1, 1, {0.5671432904097838}, F(x*exp(x) - 1));
    add("f64", -1, 1, {0.1}, F(tan(x - 1.0/10.0)));
    add("f65", -1, 1, {-PI/6}, F(sin(x) + 0.5));
    add("f66", -1, 1, {-0.8439145686492663}, F(4*pow(x, 5) + x*x + 1));
    add("f67", -1, 1, {0.835079042723559}, F(x + pow(x, 10) - 1));
    add("f68", -1, 1, {1/log(PI)}, F(pow(PI, x) - E));
    add("f69", -1, 1, {1.0/9.0}, F(log(abs(x - 10.0/9.0))));
    add("f70", -1, 1, {-0.03702012770786093}, F(1.0/3.0 + sign(x)*cbrt(abs(x)) + pow(x, 3)));
    add("f71", -1, 1, {-2.0/3.0}, F((x + 2.0/3.0)/(x + 101.0/100.0)));
    add("f72", -1, 1, {1e-6}, F(pow(x*1e6 - 1, 3)));
    add("f73", -1, 1, {1e-6}, F(exp(x)*pow(x*1e6 - 1, 3)));
    add("f74", -1, 1, {1.0/3.0}, F(pow(x - 1.0/3.0, 2)*atan(x - 1.0/3.0)));
    add("f75", -1, 1, {1.0/3.0}, F(sign(3*x - 1)*(1 - sqrt(1 - pow(3*x - 1, 2)/81))));
    add("f76", -1, 1, {}, F(x > (1 - 1e6)/1e6 ? (1 + 1e6)/1e6 : -1.0));
    add("f77", -1, 1, {}, F(x != 1.0/21.0 ? 1/(21*x - 1) : decltype(x)(0.0)));
    add("f78", -1, 1, {}, F(x*x/4 + ceil(x/2) - 0.5));
    add("f79", -1, 1, {}, F(ceil(10*x - 1) + 0.5));
    add("f80", -1, 0.9, {-0.001}, F(x + sin(x*1e6)/10 + 1e-3));
    ps.back().dense = true; // 63661 roots inside (-0.101, 0.099)
    add("f81", -1, 1, {}, F(x > -1 ? 1 + sin(1/(x + 1)) : decltype(x)(-1.0)));
    add("f82", -1, 1, sawtooth, F(202*x - 2*floor((2*x + 1e-2)/2e-2) - 0.1));
    add("f83", -1, 1, sawtooth, F(pow(202*x - 2*floor((2*x + 1e-2)/2e-2) - 0.1, 3)));
    // SciML Benchmarks test suite
    add("f84", 0.5, 5.5, {1.0020924414628258, 1.9917232770437472, 3.0125024427614666,
                          3.9916074829067334, 5.0020743558252265},
        F((x - 1)*(x - 2)*(x - 3)*(x - 4)*(x - 5) - 0.05));
    add("f85", -10, 10, {-2.207783144886932, 0.72245153809491, 1.352562882201154}, F(sin(x) - 0.5*x - 0.3));
    add("f86", -2, 2, {0.3028041572706959}, F(exp(x) - 1 - x - x*x/2 - 0.005));
    add("f87", 0.6, 2, {0.5 + 1/2.05}, F(1/(x - 0.5) - 2 - 0.05));
    add("f88", 0.1, 3, {0.16836217326253688}, F(log(x) - x + 2 - 0.05));
    add("f89", -4, 5, {
        -3.952899243704171, -3.745190306935815, -3.636939548751743, -3.4327892525880244,
        -3.3210133649214963, -3.120358291368688, -3.005116780945275, -2.8079008579419362,
        -2.6892463442983034, -2.4954200116274747, -2.3733989763275805, -2.182918503433951,
        -2.057571905059434, -1.870398829861522, -1.7417626112164155, -1.5578632766897285,
        -1.4259687842239264, -1.2453139551072887, -1.1101882858457803, -0.9327528319398148,
        -0.7944191196876997, -0.6201817553057012, -0.47865940523246825, -0.3076024767250692,
        -0.16290735537457432, 0.004983329514230639, 0.15283874335850106, 0.3175740490899948,
        0.4685805485527247, 0.6301681119510958, 0.784319678162274, 0.9427639777507327,
        1.1000577257332431, 1.2553601220207036, 1.4157962750034587, 1.5679550227365961,
        1.7315369142539843, 1.8805471469428237, 2.0472812507754727, 2.1931349371093125,
        2.3630309258182582, 2.5057167968786542, 2.678787630419438, 2.8182910758325614,
        2.9945531225451907, 3.130856052857107, 3.3103292460561895, 3.4434099176132276,
        3.626117952104279, 3.7559507495159505, 3.9419213237091664, 4.068476493483119,
        4.25774160445862, 4.380984931517933, 4.573581232545281, 4.693473648918655,
        4.889442881728638}, F(sin(20*x) + 0.1*x - 0.1));
    add("f90", -1, 2, {0.02637269541443003, 0.826031016050984, 1.147596288534586}, F(x*x*x - 2*x*x + x - 0.025));
    add("f91", 0.01, 1, {0.12077801181192625, 0.1389533072336297, 0.353913733550918}, F(x*sin(1/x) - 0.1 - 0.01));
    add("f92", -10, 10, {0.1}, F(x*x*x - 0.001));
    add("f93", -10, 10, {0.251188643150958}, F(pow(x, 5) - 0.001));
    add("f94", -10, 10, {0.372759372031494}, F(pow(x, 7) - 0.001));
    add("f95", -10, 10, {0.46415888336127786}, F(pow(x, 9) - 0.001));
    add("f96", -10, 10, {0.533669923120631}, F(pow(x, 11) - 0.001));
    add("f97", -10, 10, {0.5878016072274913}, F(pow(x, 13) - 0.001));
    add("f98", -10, 10, {0.6309573444801932}, F(pow(x, 15) - 0.001));
    add("f99", -10, 10, {0.6660846290809158}, F(pow(x, 17) - 0.001));
    add("f100", 0, E, {0.75}, F(cbrt((4*x - 3)/x)));
    add("f101", -PI, 1, {0}, F(x < 0.0 ? -x*x : 7*x*x));
#undef F
    return ps;
}

} // namespace bench
