#include "Equations.h"
#include "JitCompiler.h"
#include "NewtonSolver.h"

#include <FL/Fl.H>
#include <FL/Fl_Box.H>
#include <FL/Fl_Button.H>
#include <FL/Fl_Choice.H>
#include <FL/Fl_Double_Window.H>
#include <FL/Fl_Input.H>
#include <FL/Fl_Text_Display.H>
#include <FL/fl_ask.H>

#include <mpfr.h>

#include <cctype>
#include <charconv>
#include <cmath>
#include <iomanip>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {

std::vector<EquationDef> myEquations = getEquations();
JitCompiler* g_jitCompiler = nullptr;

Fl_Choice* choiceMode = nullptr;
Fl_Choice* choiceEq = nullptr;
Fl_Input* inpMit = nullptr;
Fl_Input* inpEps = nullptr;
Fl_Input* inpX0A = nullptr;
Fl_Input* inpX0B = nullptr;
Fl_Text_Buffer* textBuffer = nullptr;

Fl_Double_Window* jitWin = nullptr;
Fl_Input* inpJitName = nullptr;
Fl_Input* inpJitFr = nullptr;
Fl_Input* inpJitDfr = nullptr;
Fl_Input* inpJitFi = nullptr;
Fl_Input* inpJitDfi = nullptr;

std::string_view trim_ascii(std::string_view sv) noexcept {
    while (!sv.empty() && std::isspace(static_cast<unsigned char>(sv.front()))) {
        sv.remove_prefix(1);
    }
    while (!sv.empty() && std::isspace(static_cast<unsigned char>(sv.back()))) {
        sv.remove_suffix(1);
    }
    return sv;
}

int parse_int_strict(std::string_view text) {
    std::string_view trimmed = trim_ascii(text);
    if (trimmed.empty()) {
        throw std::invalid_argument("Puste pole liczby całkowitej.");
    }
    if (trimmed.front() == '+') {
        trimmed.remove_prefix(1);
        if (trimmed.empty() || trimmed.front() == '-') {
            throw std::invalid_argument("Niepoprawna liczba całkowita.");
        }
    }
    int val = 0;
    const char* begin = trimmed.data();
    const char* end = begin + trimmed.size();
    auto [ptr, ec] = std::from_chars(begin, end, val);
    if (ec != std::errc() || ptr != end) {
        throw std::invalid_argument("Niepoprawna liczba całkowita.");
    }
    return val;
}

long double parse_ld_strict(std::string_view text) {
    std::string_view trimmed = trim_ascii(text);
    if (!interval_arithmetic::detail::is_valid_decimal_literal(trimmed)) {
        throw std::invalid_argument("Niepoprawna liczba zmiennoprzecinkowa.");
    }
    std::string owned(trimmed);
    interval_arithmetic::detail::MpfrVar mv(256);
    char* endptr = nullptr;
    mpfr_strtofr(mv.v, owned.c_str(), &endptr, 10, MPFR_RNDN);
    long double res = mpfr_get_ld(mv.v, MPFR_RNDN);
    if (endptr != owned.c_str() + owned.size() || !std::isfinite(res)) {
        throw std::invalid_argument("Liczba poza zakresem long double.");
    }
    return (res == 0.0L) ? 0.0L : res;
}

std::string escape_fltk_label(std::string_view s) {
    std::string out;
    out.reserve(s.size() + 4);
    for (char ch : s) {
        if (ch == '/' || ch == '&' || ch == '_' || ch == '\\') {
            out.push_back('\\');
        }
        out.push_back(ch);
    }
    return out;
}

void mode_changed_cb(Fl_Widget*, void*) {
    if (!choiceMode || !inpX0A || !inpX0B) {
        return;
    }
    const int mode = choiceMode->value();
    if (mode == 2) {
        inpX0A->label("Lewy kraniec (a):");
        inpX0B->show();
        inpX0B->activate();
    } else {
        inpX0A->label("Punkt startowy (x0):");
        inpX0B->deactivate();
        inpX0B->hide();
    }
    if (inpX0A->parent()) {
        inpX0A->parent()->redraw();
    }
}

void compile_jit_cb(Fl_Widget*, void*) {
    if (!g_jitCompiler) {
        fl_alert("Kompilator JIT nie jest zainicjalizowany.");
        return;
    }

    auto res = g_jitCompiler->compile_and_load(
        inpJitName->value(),
        inpJitFr->value(),
        inpJitDfr->value(),
        inpJitFi->value(),
        inpJitDfi->value());

    if (!res.ok) {
        fl_alert("%s", res.error_message.c_str());
        return;
    }

    myEquations.push_back(std::move(res.equation));
    const std::string escaped = escape_fltk_label(myEquations.back().name);
    const int idx = choiceEq->add(escaped.c_str());
    choiceEq->value(idx);
    choiceEq->redraw();

    fl_message("Zrobione! Równanie zostało skompilowane i dodane.");
    jitWin->hide();
}

void open_jit_cb(Fl_Widget*, void*) {
    if (jitWin) {
        jitWin->show();
    }
}

void calc_cb(Fl_Widget*, void*) {
    try {
        const int mode = choiceMode->value();
        const int eq = choiceEq->value();
        if (eq < 0 || static_cast<std::size_t>(eq) >= myEquations.size()) {
            textBuffer->text("Błąd: wybierz poprawne równanie z listy.");
            return;
        }

        const int mit = parse_int_strict(inpMit->value());
        const long double eps = parse_ld_strict(inpEps->value());

        int it = 0;
        int st = -1;
        bool empty_intersection = false;
        std::ostringstream res;
        res.imbue(std::locale::classic());
        res << std::scientific << std::uppercase << std::setprecision(16);

        NewtonSolver::FuncReal f_r = myEquations[static_cast<std::size_t>(eq)].f_r;
        NewtonSolver::FuncReal df_r = myEquations[static_cast<std::size_t>(eq)].df_r;
        NewtonSolver::FuncInt f_i = myEquations[static_cast<std::size_t>(eq)].f_i;
        NewtonSolver::FuncInt df_i = myEquations[static_cast<std::size_t>(eq)].df_i;

        if (mode == 0) {
            const long double x0 = parse_ld_strict(inpX0A->value());
            long double x_out = 0.0L;
            long double fatx = 0.0L;
            NewtonSolver::Newton_Float(f_r, df_r, x0, mit, eps, x_out, fatx, it, st);
            if (st == 0 || st == 3) {
                res << "x = " << x_out << "\n\nf(x) = " << fatx;
            }
        } else if (mode == 1) {
            const interval_arithmetic::Interval<long double> x0_int =
                interval_arithmetic::IntRead<long double>(std::string(trim_ascii(inpX0A->value())));
            interval_arithmetic::Interval<long double> x_out, fatx;
            NewtonSolver::Newton_Interval_Real(f_i, df_i, x0_int, mit, eps, x_out, fatx, it, st);
            if (st == 0 || st == 3) {
                std::string lx, rx, lf, rf;
                x_out.IEndsToStrings(lx, rx);
                fatx.IEndsToStrings(lf, rf);
                res << "Wynik x:\n[" << lx << ",  " << rx << "]\nSzerokość: " << x_out.GetWidth() << "\n\n";
                res << "f(x):\n[" << lf << ",  " << rf << "]\nSzerokość: " << fatx.GetWidth();
            }
        } else if (mode == 2) {
            const long double a = interval_arithmetic::LeftRead<long double>(std::string(trim_ascii(inpX0A->value())));
            const long double b = interval_arithmetic::RightRead<long double>(std::string(trim_ascii(inpX0B->value())));
            if (a > b) {
                textBuffer->text("Błąd wprowadzania: lewy kraniec przedziału jest większy od prawego.");
                return;
            }
            const interval_arithmetic::Interval<long double> x0_int(a, b);
            interval_arithmetic::Interval<long double> x_out, fatx;
            NewtonSolver::Newton_Interval_Interval(
                f_i, df_i, x0_int, mit, eps, x_out, fatx, it, st, &empty_intersection);
            if (st == 0 || st == 3) {
                std::string lx, rx, lf, rf;
                x_out.IEndsToStrings(lx, rx);
                fatx.IEndsToStrings(lf, rf);
                res << "Wynik x:\n[" << lx << ",  " << rx << "]\nSzerokość: " << x_out.GetWidth() << "\n\n";
                res << "f(x):\n[" << lf << ",  " << rf << "]\nSzerokość: " << fatx.GetWidth();
            }
        } else {
            textBuffer->text("Błąd: nieznany tryb obliczeń.");
            return;
        }

        std::string statusMsg;
        switch (st) {
            case 0:
                statusMsg = "ST = 0: Sukces.";
                break;
            case 1:
                statusMsg = "ST = 1: Niepoprawne dane wejściowe (mit < 1, eps <= 0 lub błędny przedział).";
                break;
            case 2:
                statusMsg = "ST = 2: Podczas obliczeń f'(x) = 0 (lub przedział pochodnej zawiera 0).";
                break;
            case 3:
                statusMsg = empty_intersection
                    ? "ST = 3: Brak rozwiązania w zadanym przedziale startowym (przecięcie puste)."
                    : "ST = 3: W mit krokach iteracyjnych nie osiągnięto dokładności eps.";
                break;
            default:
                statusMsg = "ST = " + std::to_string(st) + ": Nieznany status.";
                break;
        }

        std::string finalOut = "Iteracje: " + std::to_string(it) + "\nStatus: " + statusMsg;
        if (st == 0 || st == 3) {
            finalOut += "\n\n" + res.str();
        }

        textBuffer->text(finalOut.c_str());
    } catch (const std::exception& e) {
        std::string msg = std::string("Błąd wprowadzania: ") + e.what();
        textBuffer->text(msg.c_str());
    }
}

}  // namespace

int main(int argc, char** argv) {
    interval_arithmetic::Interval<long double>::Initialize();
    JitCompiler jit_compiler;
    g_jitCompiler = &jit_compiler;

    Fl::scheme("gtk+");

    // --- OKNO DODAWANIA ROWNANIA ---
    jitWin = new Fl_Double_Window(1050, 480, "Dodaj równanie");
    jitWin->color(fl_rgb_color(240, 242, 245));

    new Fl_Box(10, 20, 110, 30, "Nazwa w menu:");
    inpJitName = new Fl_Input(130, 20, 520, 30);
    inpJitName->value("cos(x) - x = 0");

    Fl_Box* b1 = new Fl_Box(10, 70, 640, 20, "Zwykłe (Float)");
    b1->align(FL_ALIGN_LEFT | FL_ALIGN_INSIDE);
    b1->labelfont(FL_HELVETICA_BOLD);

    new Fl_Box(10, 100, 110, 30, "Funkcja f(x):");
    inpJitFr = new Fl_Input(130, 100, 520, 30);
    inpJitFr->value("cos(x) - x");

    new Fl_Box(10, 140, 110, 30, "Pochodna f'(x):");
    inpJitDfr = new Fl_Input(130, 140, 520, 30);
    inpJitDfr->value("-sin(x) - 1.0L");

    Fl_Box* b2 = new Fl_Box(10, 190, 640, 20, "Przedziały (Interval)");
    b2->align(FL_ALIGN_LEFT | FL_ALIGN_INSIDE);
    b2->labelfont(FL_HELVETICA_BOLD);

    new Fl_Box(10, 220, 110, 30, "Funkcja f(x):");
    inpJitFi = new Fl_Input(130, 220, 520, 30);
    inpJitFi->value("ICos(x) - x");

    new Fl_Box(10, 260, 110, 30, "Pochodna f'(x):");
    inpJitDfi = new Fl_Input(130, 260, 520, 30);
    inpJitDfi->value("-ISin(x) - I(1.0L, 1.0L)");

    Fl_Button* btnDoJit = new Fl_Button(250, 330, 160, 40, "DODAJ");
    btnDoJit->callback(compile_jit_cb);
    btnDoJit->color(fl_rgb_color(0, 150, 0));
    btnDoJit->labelcolor(FL_WHITE);
    btnDoJit->labelfont(FL_HELVETICA_BOLD);

    Fl_Box* cheatBox = new Fl_Box(680, 20, 350, 430,
        " --- Instrukcja ---\n\n"
        " Zwykłe:\n"
        " - z kropką: 2.0, 0.5, 1.0L\n"
        " - sin(x), cos(x), tan(x), exp(x)\n"
        " - log(x), sqrt(x), abs(x)\n"
        " - potęga: x * x lub pow(x, 3)\n\n"
        " Przedziały:\n"
        " - stałe: I(2.0) lub I(2.0, 2.0)\n"
        " - ISin(x), ICos(x), ITan(x), IExp(x)\n"
        " - ILn(x), ILog(x), ISqr(x), IPow(x, n)\n"
        " - IAbs(x), ISqrt(x)\n"
        " - działa jednoargumentowy minus: -ISin(x)");
    cheatBox->box(FL_BORDER_BOX);
    cheatBox->color(fl_rgb_color(255, 253, 230));
    cheatBox->align(FL_ALIGN_LEFT | FL_ALIGN_TOP | FL_ALIGN_INSIDE | FL_ALIGN_WRAP);
    cheatBox->labelsize(13);
    cheatBox->labelfont(FL_COURIER);

    jitWin->end();

    // --- GLOWNE OKNO ---
    Fl_Double_Window* win = new Fl_Double_Window(490, 560, "Metoda Newtona");
    win->color(fl_rgb_color(240, 242, 245));

    Fl_Box* header = new Fl_Box(20, 10, 450, 40, "Metoda Newtona");
    header->labelfont(FL_HELVETICA_BOLD);
    header->labelsize(18);
    header->labelcolor(fl_rgb_color(40, 44, 52));

    choiceMode = new Fl_Choice(190, 60, 270, 30, "Tryb obliczeń:");
    choiceMode->add("Zwykła (Float)");
    choiceMode->add("Przedziałowa (Real)");
    choiceMode->add("Przedziałowa (Interval)");
    choiceMode->value(0);
    choiceMode->callback(mode_changed_cb);

    choiceEq = new Fl_Choice(190, 100, 270, 30, "Równanie f(x):");
    for (const auto& eq : myEquations) {
        choiceEq->add(escape_fltk_label(eq.name).c_str());
    }
    choiceEq->value(0);

    Fl_Button* btnOpenJit = new Fl_Button(190, 135, 270, 25, "+ Wpisz własne (JIT)");
    btnOpenJit->callback(open_jit_cb);

    inpMit = new Fl_Input(190, 170, 110, 30, "Max iteracji (mit):");
    inpMit->value("100");
    inpEps = new Fl_Input(190, 210, 110, 30, "Dokładność (eps):");
    inpEps->value("1e-16");
    inpX0A = new Fl_Input(190, 250, 110, 30, "Punkt startowy (x0):");
    inpX0A->value("1.0");
    inpX0B = new Fl_Input(190, 290, 110, 30, "Prawy kraniec (b):");
    inpX0B->value("2.0");

    Fl_Button* btnCalc = new Fl_Button(190, 340, 120, 45, "OBLICZ");
    btnCalc->callback(calc_cb);
    btnCalc->box(FL_FLAT_BOX);
    btnCalc->color(fl_rgb_color(0, 122, 204));
    btnCalc->labelcolor(FL_WHITE);
    btnCalc->labelfont(FL_HELVETICA_BOLD);
    btnCalc->labelsize(14);

    Fl_Text_Display* disp = new Fl_Text_Display(20, 400, 450, 140, "Wynik:");
    disp->align(FL_ALIGN_TOP_LEFT);
    disp->labelfont(FL_HELVETICA_BOLD);
    disp->labelcolor(fl_rgb_color(80, 80, 80));
    disp->color(FL_WHITE);
    disp->textcolor(fl_rgb_color(10, 10, 20));
    disp->textfont(FL_COURIER);
    disp->textsize(13);

    textBuffer = new Fl_Text_Buffer();
    disp->buffer(textBuffer);

    mode_changed_cb(nullptr, nullptr);

    win->size_range(490, 560);
    win->resizable(disp);
    win->end();
    win->show(argc, argv);

    const int exit_code = Fl::run();

    disp->buffer(nullptr);
    delete textBuffer;
    textBuffer = nullptr;
    delete jitWin;
    jitWin = nullptr;
    delete win;
    win = nullptr;
    g_jitCompiler = nullptr;

    return exit_code;
}
