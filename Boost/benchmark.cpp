// ModAB against the root finders of Boost.Math on the 101 test problems.
// Usage: benchmark [counts] [random] [time]      (no arguments: all three)
// The output is Markdown.

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <exception>
#include <functional>
#include <limits>
#include <random>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <boost/math/tools/roots.hpp>
#include <boost/math/tools/toms748_solve.hpp>
#include <boost/version.hpp>

#include "modab_2026.hpp"
#include "problems.hpp"

#if defined(__GNUC__) && !defined(__clang__)
#define COMPILER "GCC " __VERSION__ // Clang has its name in __VERSION__
#else
#define COMPILER __VERSION__
#endif

// RModAB is the shipped C code, ../C/src/ModAB.c, compiled unchanged
extern "C" double modAB_find_root(double (*f)(double), double x1, double x2,
                                  double aTol, double rTol, int maxIter);
extern "C" int get_evaluation_count(void);

using namespace bench;
namespace tools = boost::math::tools;

constexpr int MAX_ITER = 200; // Evaluations that a method may make
constexpr int MODAB_ITER = MAX_ITER - 2; // The limit of ModAB excludes the two at the ends
constexpr int FAILED = MAX_ITER + 2; // Evaluations charged for a failure, as in the C# benchmark
constexpr double NaN = std::numeric_limits<double>::quiet_NaN();

// The stopping criterion of all bracketing methods: |a - b| <= abs + rel*|x|. With abs = 0 and
// rel = 4*eps it is eps_tolerance<double>(), the tightest one of Boost.
struct Tolerance {
    double abs, rel;
    double at(double x) const { return abs + rel * std::fabs(x); }
    bool operator()(double a, double b) const {
        return std::fabs(a - b) <= abs + rel * std::min(std::fabs(a), std::fabs(b));
    }
};
constexpr Tolerance TOL{1e-14, 1e-14};
constexpr Tolerance BOOST_TOL{0.0, 4 * std::numeric_limits<double>::epsilon()};

enum Method { BISECT, TOMS748, MODAB, RMODAB, NEWTON, HALLEY, SCHRODER, METHODS };
constexpr int BRACKETING = NEWTON; // The first four need no derivatives
const char *const NAMES[METHODS] = {"Boost bisect", "Boost TOMS 748", "ModAB", "RModAB",
                                    "Boost Newton", "Boost Halley", "Boost Schröder"};

enum Status { OK, ERROR, MAXITER, WRONG, NO_ROOT };
const char *const STATUS[] = {"", "E", "M", "F", "-"};

struct Outcome {
    double x = NaN;
    int calls = 0; // Calls to the functor
    int evals = 0; // Values of f, f' and f'' computed: calls, 2*calls or 3*calls
    Status status = OK;
};

// ---------------------------------------------------------------------------
// Solvers. F is a plain function pointer or a counting wrapper around one.
// ---------------------------------------------------------------------------
template <class F>
std::pair<double, double> solve_bisect(F f, double a, double b, Tolerance tol) {
    std::uintmax_t n = MAX_ITER;
    return tools::bisect(f, a, b, tol, n);
}

template <class F>
std::pair<double, double> solve_toms748(F f, double a, double b, Tolerance tol) {
    std::uintmax_t n = MAX_ITER;
    return tools::toms748_solve(f, a, b, tol, n);
}

inline double middle(std::pair<double, double> r) { return 0.5 * r.first + 0.5 * r.second; }

// digits: the bits passed to the derivative-based iterations of Boost
Outcome run(Method m, const Problem &p, double a, double b, Tolerance tol, int digits) {
    Outcome r;
    auto f = [&](double x) { ++r.calls; return p.f(x); };
    auto f1 = [&](double x) {
        ++r.calls;
        Jet y = p.jet({x, 1.0, 0.0});
        return std::make_pair(y.v, y.d);
    };
    auto f2 = [&](double x) {
        ++r.calls;
        Jet y = p.jet({x, 1.0, 0.0});
        return std::make_tuple(y.v, y.d, y.dd);
    };
    const double guess = 0.5 * a + 0.5 * b;
    const int per_call = m == NEWTON ? 2 : m >= HALLEY ? 3 : 1;
    // The derivative-based methods get the same budget: 100 Newton or 66 Halley iterations
    const std::uintmax_t limit = MAX_ITER / per_call;
    std::uintmax_t n = limit;
    std::pair<double, double> bracket;
    try {
        switch (m) {
        case BISECT:
        case TOMS748:
            bracket = m == BISECT ? solve_bisect(f, a, b, tol) : solve_toms748(f, a, b, tol);
            r.x = middle(bracket);
            if (bracket.first != bracket.second && !tol(bracket.first, bracket.second))
                r.status = MAXITER;
            break;
        case MODAB:
            r.x = modab_2026(f, a, b, tol.abs, tol.rel, MODAB_ITER);
            break;
        case RMODAB:
            r.x = modAB_find_root(p.f, a, b, tol.abs, tol.rel, MODAB_ITER);
            r.calls = get_evaluation_count();
            break;
        case NEWTON: r.x = tools::newton_raphson_iterate(f1, guess, a, b, digits, n); break;
        case HALLEY: r.x = tools::halley_iterate(f2, guess, a, b, digits, n); break;
        case SCHRODER: r.x = tools::schroder_iterate(f2, guess, a, b, digits, n); break;
        default: break;
        }
    } catch (const std::exception &) {
        r.status = ERROR;
    }
    // ModAB returns NaN when it does not converge, the Boost iterations return the last point
    if (r.status == OK && (std::isnan(r.x) || (m >= BRACKETING && n >= limit)))
        r.status = r.calls >= int(limit) ? MAXITER : ERROR;
    r.evals = r.calls * per_call;
    return r;
}

// True if f is zero at x or changes sign within the tolerance
bool crosses_zero(const Problem &p, double x) {
    double h = TOL.at(x);
    double y1 = p.f(x - h), y2 = p.f(x + h);
    return p.f(x) == 0.0 || y1 == 0.0 || y2 == 0.0 || (y1 < 0.0) != (y2 < 0.0);
}

// The criterion of the C# benchmark: within aTol + rTol*|x| of a known root, or f(x) = 0
bool is_root(const Problem &p, double x) {
    for (double root : p.roots)
        if (std::fabs(x - root) <= TOL.at(x))
            return true;
    return p.f(x) == 0.0 || (p.dense && crosses_zero(p, x));
}

// ---------------------------------------------------------------------------
// Evaluation counts
// ---------------------------------------------------------------------------
void print_header(const std::vector<int> &methods, const char *first) {
    std::printf("| %-14s |", first);
    for (int m : methods) std::printf(" %s |", NAMES[m]);
    std::printf("\n| :------------- |");
    for (size_t j = 0; j < methods.size(); ++j) std::printf(" ---: |");
    std::printf("\n");
}

template <class Get>
void print_row(const char *label, const std::vector<int> &methods, const char *format, Get get) {
    std::printf("| %-14s |", label);
    for (int m : methods) {
        std::printf(" ");
        std::printf(format, get(m));
        std::printf(" |");
    }
    std::printf("\n");
}

struct Row {
    std::string name;
    std::vector<Outcome> outcome; // One per method
    const Outcome &operator[](int m) const { return outcome[m]; }
};

// The root is a multiple one (f ~ (x - r)^k, k = 2...7), so f is flat around it
bool multiple_root(const std::string &name) {
    static const std::vector<std::string> names = {"f24", "f25", "f26", "f27", "f28", "f29", "f43", "f44",
                                                   "f45", "f72", "f73", "f74", "f75", "f83", "f101"};
    return std::find(names.begin(), names.end(), name) != names.end();
}

std::vector<Row> count(const std::vector<Problem> &problems, Tolerance tol,
                       int newton_digits, int halley_digits) {
    std::vector<Row> rows;
    for (const Problem &p : problems) {
        Row row{p.name, {}};
        for (int m = 0; m < METHODS; ++m) {
            Outcome r = run(Method(m), p, p.a, p.b, tol, m == NEWTON ? newton_digits : halley_digits);
            if (p.roots.empty())
                r.status = NO_ROOT;
            else if (r.status == OK && !is_root(p, r.x))
                r.status = WRONG;
            row.outcome.push_back(r);
        }
        rows.push_back(row);
    }
    return rows;
}

int cost(const Outcome &r) { return r.status == OK || r.status == NO_ROOT ? r.evals : FAILED; }

void print_details(const std::vector<Problem> &problems, const std::vector<Row> &rows,
                   const std::vector<int> &methods) {
    print_header(methods, "Function");
    for (size_t i = 0; i < rows.size(); ++i) {
        std::printf("| %-14s |", problems[i].name);
        for (int m : methods)
            std::printf(" %s%s%d |", STATUS[rows[i][m].status], *STATUS[rows[i][m].status] ? " " : "",
                        rows[i][m].evals);
        std::printf("\n");
    }
}

void print_summary(const std::vector<Row> &rows, const std::vector<int> &methods) {
    auto sum = [&](int m, auto include, auto value) {
        double s = 0;
        for (const Row &row : rows)
            if (include(row)) s += value(row[m]);
        return s;
    };
    auto valid = [](const Row &row) { return row[0].status != NO_ROOT; };
    auto solved_by_all = [&](const Row &row) {
        return std::all_of(methods.begin(), methods.end(), [&](int m) { return row[m].status == OK; });
    };
    auto sorted = [&](int m) {
        std::vector<int> v;
        for (const Row &row : rows)
            if (valid(row)) v.push_back(cost(row[m]));
        std::sort(v.begin(), v.end());
        return v;
    };
    auto tally = [&](Status s) {
        return [&rows, s](int m) {
            return int(std::count_if(rows.begin(), rows.end(), [&](const Row &r) { return r[m].status == s; }));
        };
    };
    auto simple = [&](const Row &row) { return solved_by_all(row) && !multiple_root(row.name); };
    auto multiple = [&](const Row &row) { return solved_by_all(row) && multiple_root(row.name); };
    int n = int(std::count_if(rows.begin(), rows.end(), valid));
    print_header(methods, "Evaluations");
    print_row("SumAll", methods, "%.0f", [&](int m) { return sum(m, [](const Row &) { return true; }, cost); });
    print_row("Valid", methods, "%.0f", [&](int m) { return sum(m, valid, cost); });
    auto print_common = [&](const char *name, auto include) {
        char label[32];
        std::snprintf(label, sizeof label, "%s (%d)", name, int(std::count_if(rows.begin(), rows.end(), include)));
        print_row(label, methods, "%.0f", [&](int m) { return sum(m, include, cost); });
    };
    print_common("Common", solved_by_all);
    print_common("- simple", simple);
    print_common("- multiple", multiple);
    print_row("Ave", methods, "%.1f", [&](int m) { return sum(m, valid, cost) / n; });
    print_row("Mean", methods, "%.1f", [&](int m) {
        return std::exp(sum(m, valid, [](const Outcome &r) { return std::log(double(cost(r))); }) / n);
    });
    print_row("Median", methods, "%d", [&](int m) { return sorted(m)[n / 2]; }); // n = 93 is odd
    print_row("Max", methods, "%d", [&](int m) { return sorted(m).back(); });
    print_row("BestAt", methods, "%d", [&](int m) {
        return int(std::count_if(rows.begin(), rows.end(), [&](const Row &row) {
            return valid(row) && row[m].status == OK &&
                   std::all_of(methods.begin(), methods.end(), [&](int k) { return cost(row[m]) <= cost(row[k]); });
        }));
    });
    print_row("Solved", methods, "%d", tally(OK));
    print_row("Error (E)", methods, "%d", tally(ERROR));
    print_row("Max iter (M)", methods, "%d", tally(MAXITER));
    print_row("Inaccurate (F)", methods, "%d", tally(WRONG));
    std::printf("\n");
}

const std::vector<int> NO_DERIVATIVES = {BISECT, TOMS748, MODAB, RMODAB};
const std::vector<int> WITH_DERIVATIVES = {NEWTON, HALLEY, SCHRODER, RMODAB};

void counts(const std::vector<Problem> &problems) {
    // The bits that the Boost documentation recommends: 0.6 (Newton) and 0.4 (Halley and
    // Schroder) of the 53 of double, since the last step then doubles or triples them
    std::vector<Row> main_rows = count(problems, TOL, 31, 21);
    std::vector<Row> strict = count(problems, TOL, 48, 48); // 2^(1 - 48) = 7.1e-15
    std::vector<Row> tight = count(problems, BOOST_TOL, 53, 53);

    std::printf("## Evaluations without derivatives, tolerance 1e-14 + 1e-14·|x|\n\n");
    print_summary(main_rows, NO_DERIVATIVES);
    std::printf("## Evaluations without derivatives, tolerance 4ε·|x| (`eps_tolerance<double>()`)\n\n");
    print_summary(tight, NO_DERIVATIVES);
    std::printf("## With derivatives, recommended bits (Newton 31, Halley and Schröder 21)\n\n");
    print_summary(main_rows, WITH_DERIVATIVES);
    std::printf("## With derivatives, 48 bits\n\n");
    print_summary(strict, WITH_DERIVATIVES);
    std::printf("## Evaluations by problem, tolerance 1e-14 + 1e-14·|x|, recommended bits\n\n");
    print_details(problems, main_rows, {BISECT, TOMS748, MODAB, RMODAB, NEWTON, HALLEY, SCHRODER});
    std::printf("\n");
}

// ---------------------------------------------------------------------------
// Random brackets around the roots of the same functions
// ---------------------------------------------------------------------------
void random_brackets(const std::vector<Problem> &problems) {
    constexpr int BRACKETS = 1000;
    std::mt19937_64 rng(20261222);
    auto uniform = [&](double lo, double hi) { return lo + (hi - lo) * double(rng() >> 11) * 0x1p-53; };
    double sum[METHODS] = {}, common[METHODS] = {};
    long failed[METHODS] = {}, best[METHODS] = {};
    int most[METHODS] = {};
    long total = 0, all_solved = 0;
    int functions = 0;
    for (const Problem &p : problems) {
        // Around the quadruple root of f27 rounding errors change the sign of f many times
        if (p.roots.empty() || !std::strcmp(p.name, "f27")) continue;
        ++functions;
        for (int k = 0; k < BRACKETS;) {
            double root = p.roots[rng() % p.roots.size()];
            double a = uniform(p.a, root), b = uniform(root, p.b);
            double y = p.f(a) * p.f(b);
            if (!(a < b) || !(y < 0.0)) continue; // No sign change (another root in between)
            ++k;
            ++total;
            Outcome r[METHODS];
            bool ok[METHODS];
            bool solved = true;
            int least = FAILED;
            for (int m = 0; m < METHODS; ++m) {
                r[m] = run(Method(m), p, a, b, TOL, m == NEWTON ? 31 : 21);
                ok[m] = r[m].status == OK && crosses_zero(p, r[m].x);
                failed[m] += !ok[m];
                sum[m] += ok[m] ? r[m].evals : FAILED;
                if (ok[m]) most[m] = std::max(most[m], r[m].evals);
                if (m < BRACKETING) {
                    solved = solved && ok[m];
                    if (ok[m]) least = std::min(least, r[m].evals);
                }
            }
            for (int m = 0; m < BRACKETING; ++m) {
                if (solved) common[m] += r[m].evals;
                best[m] += ok[m] && r[m].evals == least;
            }
            all_solved += solved;
        }
    }
    std::printf("## Random brackets: %d for each of %d problems\n\n", BRACKETS, functions);
    std::vector<int> all = {BISECT, TOMS748, MODAB, RMODAB, NEWTON, HALLEY, SCHRODER};
    print_header(all, "");
    print_row("Ave", all, "%.2f", [&](int m) { return sum[m] / total; });
    print_row("Ave, common", all, "%s", [&](int m) {
        static std::string s;
        char buffer[32];
        std::snprintf(buffer, sizeof buffer, "%.2f", common[m] / all_solved);
        s = m < BRACKETING ? buffer : "";
        return s.c_str();
    });
    print_row("Max", all, "%d", [&](int m) { return most[m]; });
    print_row("Best, %", all, "%s", [&](int m) {
        static std::string s;
        char buffer[32];
        std::snprintf(buffer, sizeof buffer, "%.1f", 100.0 * best[m] / total);
        s = m < BRACKETING ? buffer : "";
        return s.c_str();
    });
    print_row("Failed", all, "%ld", [&](int m) { return failed[m]; });
    std::printf("\n%ld brackets, %ld solved by the four methods without derivatives (\"common\").\n\n",
                total, all_solved);
}

// ---------------------------------------------------------------------------
// Time
// ---------------------------------------------------------------------------
double solve_for_time(int m, const Problem &p) {
    switch (m) {
    case BISECT: return middle(solve_bisect(p.f, p.a, p.b, TOL));
    case TOMS748: return middle(solve_toms748(p.f, p.a, p.b, TOL));
    case MODAB: return modab_2026(p.f, p.a, p.b, TOL.abs, TOL.rel, MODAB_ITER);
    default: return modAB_find_root(p.f, p.a, p.b, TOL.abs, TOL.rel, MODAB_ITER);
    }
}

void timing(const std::vector<Problem> &problems, bool simple_only) {
    using clock = std::chrono::steady_clock;
    constexpr int ROUNDS = 300, PASSES = 40;

    // Only the problems that all four solve, so that nobody is timed on throwing exceptions
    std::vector<Problem> set;
    double evals[BRACKETING] = {};
    std::string excluded;
    for (const Problem &p : problems) {
        if (simple_only && (p.roots.empty() || multiple_root(p.name))) continue;
        Outcome r[BRACKETING];
        bool ok = true;
        for (int m = 0; m < BRACKETING; ++m) {
            r[m] = run(Method(m), p, p.a, p.b, TOL, 0);
            ok = ok && r[m].status == OK && (p.roots.empty() || is_root(p, r[m].x));
        }
        if (!ok) {
            excluded += std::string(excluded.empty() ? "" : ", ") + p.name;
            continue;
        }
        set.push_back(p);
        for (int m = 0; m < BRACKETING; ++m) evals[m] += r[m].evals;
    }

    std::vector<double> t[BRACKETING];
    volatile double sink = 0;
    for (int round = -10; round < ROUNDS; ++round) { // The first 10 only warm up
        for (int k = 0; k < BRACKETING; ++k) {
            int m = (k + round + 12) % BRACKETING; // Each method takes each place in turn
            auto start = clock::now();
            for (int pass = 0; pass < PASSES; ++pass)
                for (const Problem &p : set) sink = sink + solve_for_time(m, p);
            double us = std::chrono::duration<double, std::micro>(clock::now() - start).count();
            if (round >= 0) t[m].push_back(us / PASSES);
        }
    }
    for (auto &v : t) std::sort(v.begin(), v.end());
    auto median = [&](int m) { return 0.5 * (t[m][ROUNDS / 2 - 1] + t[m][ROUNDS / 2]); };

    std::printf("## Time to solve %zu problems once%s (not solved by all: %s)\n\n", set.size(),
                simple_only ? ", simple roots only" : "", excluded.empty() ? "none" : excluded.c_str());
    print_header(NO_DERIVATIVES, "");
    print_row("Median, us", NO_DERIVATIVES, "%.2f", median);
    print_row("Min, us", NO_DERIVATIVES, "%.2f", [&](int m) { return t[m][0]; });
    print_row("90 %, us", NO_DERIVATIVES, "%.2f", [&](int m) { return t[m][ROUNDS * 9 / 10]; });
    print_row("Relative", NO_DERIVATIVES, "%.2f", [&](int m) { return median(m) / median(RMODAB); });
    print_row("Evaluations", NO_DERIVATIVES, "%.0f", [&](int m) { return evals[m]; });
    print_row("ns/evaluation", NO_DERIVATIVES, "%.1f", [&](int m) { return 1000 * median(m) / evals[m]; });
    std::printf("\n%d rounds of %d passes, the methods in turn.\n\n", ROUNDS, PASSES);
}

int main(int argc, char **argv) {
    std::vector<Problem> problems = make_problems();
    auto wanted = [&](const char *mode) {
        return argc < 2 || std::any_of(argv + 1, argv + argc, [&](char *s) { return !std::strcmp(s, mode); });
    };
    std::printf("# ModAB and Boost.Math: benchmark output\n\nBoost %d.%d.%d, %s\n\n", BOOST_VERSION / 100000,
                BOOST_VERSION / 100 % 1000, BOOST_VERSION % 100, COMPILER);
    std::printf("A letter before a count: E = exception or NaN, M = budget of %d evaluations used up, "
                "F = result outside the tolerance, - = the problem has no root. "
                "E, M and F are charged %d evaluations in the sums.\n\n", MAX_ITER, FAILED);
    if (wanted("counts")) counts(problems);
    if (wanted("random")) random_brackets(problems);
    if (wanted("time")) {
        timing(problems, false);
        timing(problems, true);
    }
}
