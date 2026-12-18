#ifndef JIT_COMPILER_H
#define JIT_COMPILER_H

#include "Equations.h"
#include "Interval.h"
#include "NewtonSolver.h"

#include <dlfcn.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

#include <cctype>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

class JitCompiler {
public:
    struct CompileResult {
        bool ok{false};
        EquationDef equation{};
        std::string error_message;
    };

    explicit JitCompiler(std::string include_dir = "") {
        std::error_code ec;
        temp_dir_ = std::filesystem::temp_directory_path(ec) /
                    ("newton_ean_jit_" + std::to_string(static_cast<long>(::getpid())));
        if (ec) {
            temp_dir_ = std::filesystem::path("/tmp") /
                        ("newton_ean_jit_" + std::to_string(static_cast<long>(::getpid())));
        }
        std::filesystem::create_directories(temp_dir_, ec);

        if (!include_dir.empty()) {
            include_dir_ = std::move(include_dir);
        } else {
            include_dir_ = detect_include_dir();
        }
    }

    ~JitCompiler() {
        for (void* handle : handles_) {
            if (handle != nullptr) {
                ::dlclose(handle);
            }
        }
        handles_.clear();
        if (!temp_dir_.empty()) {
            std::error_code ec;
            std::filesystem::remove_all(temp_dir_, ec);
        }
    }

    JitCompiler(const JitCompiler&) = delete;
    JitCompiler& operator=(const JitCompiler&) = delete;

    const std::filesystem::path& temp_dir() const noexcept { return temp_dir_; }

    CompileResult compile_and_load(
        std::string_view name,
        std::string_view fr,
        std::string_view dfr,
        std::string_view fi,
        std::string_view dfi) {
        CompileResult res;

        std::string trimmed_name = trim(name);
        std::string trimmed_fr = trim(fr);
        std::string trimmed_dfr = trim(dfr);
        std::string trimmed_fi = trim(fi);
        std::string trimmed_dfi = trim(dfi);

        if (trimmed_name.empty() || trimmed_fr.empty() || trimmed_dfr.empty() ||
            trimmed_fi.empty() || trimmed_dfi.empty()) {
            res.error_message = "Wypełnij wszystkie pola!";
            return res;
        }

        std::string validation_err;
        if (!validate_expr(trimmed_fr, "f(x) Float", validation_err) ||
            !validate_expr(trimmed_dfr, "f'(x) Float", validation_err) ||
            !validate_expr(trimmed_fi, "f(x) Interval", validation_err) ||
            !validate_expr(trimmed_dfi, "f'(x) Interval", validation_err)) {
            res.error_message = validation_err;
            return res;
        }

        if (include_dir_.empty() || !std::filesystem::exists(include_dir_ / "Interval.h")) {
            res.error_message = "Nie odnaleziono nagłówków Interval.h / mpreal.h do kompilacji JIT.";
            return res;
        }

        std::error_code ec;
        std::filesystem::create_directories(temp_dir_, ec);
        if (ec) {
            res.error_message = "Nie udało się utworzyć katalogu tymczasowego JIT: " + ec.message();
            return res;
        }

        ++counter_;
        const std::string stem = "jit_" + std::to_string(counter_);
        const std::filesystem::path cpp_path = temp_dir_ / (stem + ".cpp");
        const std::filesystem::path so_path = temp_dir_ / (stem + ".so");

        {
            std::ofstream out(cpp_path);
            if (!out) {
                res.error_message = "Nie udało się zapisać pliku źródłowego JIT.";
                return res;
            }
            out << "#include \"Interval.h\"\n"
                << "#include <cmath>\n"
                << "using std::sin;\n"
                << "using std::cos;\n"
                << "using std::tan;\n"
                << "using std::asin;\n"
                << "using std::acos;\n"
                << "using std::atan;\n"
                << "using std::sinh;\n"
                << "using std::cosh;\n"
                << "using std::tanh;\n"
                << "using std::exp;\n"
                << "using std::log;\n"
                << "using std::log10;\n"
                << "using std::sqrt;\n"
                << "using std::cbrt;\n"
                << "using std::abs;\n"
                << "using std::pow;\n"
                << "using interval_arithmetic::Interval;\n"
                << "using interval_arithmetic::ISin;\n"
                << "using interval_arithmetic::ICos;\n"
                << "using interval_arithmetic::ITan;\n"
                << "using interval_arithmetic::IExp;\n"
                << "using interval_arithmetic::ILn;\n"
                << "using interval_arithmetic::ILog;\n"
                << "using interval_arithmetic::ISqr;\n"
                << "using interval_arithmetic::ISqrt;\n"
                << "using interval_arithmetic::IPow;\n"
                << "using interval_arithmetic::IAbs;\n"
                << "typedef Interval<long double> I;\n"
                << "extern \"C\" {\n"
                << "  long double jit_f_r(long double x) { return static_cast<long double>(" << trimmed_fr << "); }\n"
                << "  long double jit_df_r(long double x) { return static_cast<long double>(" << trimmed_dfr << "); }\n"
                << "  Interval<long double> jit_f_i(const Interval<long double>& x) { return (" << trimmed_fi << "); }\n"
                << "  Interval<long double> jit_df_i(const Interval<long double>& x) { return (" << trimmed_dfi << "); }\n"
                << "}\n";
            if (!out.good()) {
                res.error_message = "Błąd zapisu pliku źródłowego JIT.";
                return res;
            }
        }

        std::string compiler_output;
        const int exit_code = run_gxx(cpp_path.string(), so_path.string(), include_dir_.string(), compiler_output);
        std::filesystem::remove(cpp_path, ec);

        if (exit_code != 0) {
            std::filesystem::remove(so_path, ec);
            res.error_message = "Błąd kompilacji JIT:\n" +
                (compiler_output.empty() ? std::string("g++ zakończył się kodem ") + std::to_string(exit_code)
                                         : compiler_output);
            return res;
        }

        void* handle = ::dlopen(so_path.c_str(), RTLD_NOW);
        if (handle == nullptr) {
            const char* err = ::dlerror();
            std::filesystem::remove(so_path, ec);
            res.error_message = std::string("Błąd ładowania biblioteki .so: ") + (err ? err : "nieznany błąd");
            return res;
        }

        auto ptr_fr = reinterpret_cast<NewtonSolver::FuncReal>(::dlsym(handle, "jit_f_r"));
        auto ptr_dfr = reinterpret_cast<NewtonSolver::FuncReal>(::dlsym(handle, "jit_df_r"));
        auto ptr_fi = reinterpret_cast<NewtonSolver::FuncInt>(::dlsym(handle, "jit_f_i"));
        auto ptr_dfi = reinterpret_cast<NewtonSolver::FuncInt>(::dlsym(handle, "jit_df_i"));

        if (!ptr_fr || !ptr_dfr || !ptr_fi || !ptr_dfi) {
            ::dlclose(handle);
            std::filesystem::remove(so_path, ec);
            res.error_message = "Błąd ładowania symboli z biblioteki .so.";
            return res;
        }

        handles_.push_back(handle);
        res.ok = true;
        res.equation.name = std::move(trimmed_name);
        res.equation.f_r = ptr_fr;
        res.equation.df_r = ptr_dfr;
        res.equation.f_i = ptr_fi;
        res.equation.df_i = ptr_dfi;
        return res;
    }

private:
    static std::string trim(std::string_view sv) {
        while (!sv.empty() && std::isspace(static_cast<unsigned char>(sv.front()))) {
            sv.remove_prefix(1);
        }
        while (!sv.empty() && std::isspace(static_cast<unsigned char>(sv.back()))) {
            sv.remove_suffix(1);
        }
        return std::string(sv);
    }

    static bool validate_expr(std::string_view expr, const char* label, std::string& error_out) {
        for (char ch : expr) {
            if (ch == '#' || ch == ';' || ch == '{' || ch == '}' ||
                ch == '"' || ch == '\'' || ch == '\\' || ch == '\n' || ch == '\r') {
                error_out = std::string("Niedozwolony znak '") + ch + "' w polu " + label + ".";
                return false;
            }
        }
        return true;
    }

    static std::filesystem::path detect_include_dir() {
        std::error_code ec;
        std::filesystem::path cwd = std::filesystem::current_path(ec);
        if (!ec && std::filesystem::exists(cwd / "Interval.h", ec) &&
            std::filesystem::exists(cwd / "mpreal.h", ec)) {
            return cwd;
        }

        char exe_buf[4096];
        ssize_t len = ::readlink("/proc/self/exe", exe_buf, sizeof(exe_buf) - 1);
        if (len > 0) {
            exe_buf[len] = '\0';
            std::filesystem::path exe_dir = std::filesystem::path(exe_buf).parent_path();
            if (std::filesystem::exists(exe_dir / "Interval.h", ec) &&
                std::filesystem::exists(exe_dir / "mpreal.h", ec)) {
                return exe_dir;
            }
            if (exe_dir.has_parent_path()) {
                std::filesystem::path parent = exe_dir.parent_path();
                if (std::filesystem::exists(parent / "Interval.h", ec) &&
                    std::filesystem::exists(parent / "mpreal.h", ec)) {
                    return parent;
                }
            }
        }
        return cwd;
    }

    static int run_gxx(
        const std::string& cpp_path,
        const std::string& so_path,
        const std::string& include_dir,
        std::string& output) {
        int pipefd[2];
        if (::pipe(pipefd) != 0) {
            output = "Nie udało się utworzyć potoku do uruchomienia g++.";
            return -1;
        }

        pid_t pid = ::fork();
        if (pid < 0) {
            ::close(pipefd[0]);
            ::close(pipefd[1]);
            output = "Nie udało się uruchomić procesu potomnego g++.";
            return -1;
        }

        if (pid == 0) {
            ::close(pipefd[0]);
            ::dup2(pipefd[1], STDOUT_FILENO);
            ::dup2(pipefd[1], STDERR_FILENO);
            ::close(pipefd[1]);

            std::string inc_flag = "-I" + include_dir;
            std::vector<std::string> args = {
                "g++",
                "-shared",
                "-fPIC",
                "-O2",
                "-frounding-math",
                "-std=c++17",
                "-DMPFR_USE_NO_MACRO",
                "-DMPFR_USE_INTMAX_T",
                inc_flag,
                cpp_path,
                "-o",
                so_path,
                "-lmpfr",
                "-lgmp"
            };
            std::vector<char*> argv;
            argv.reserve(args.size() + 1);
            for (auto& a : args) {
                argv.push_back(a.data());
            }
            argv.push_back(nullptr);

            ::execvp("g++", argv.data());
            _exit(127);
        }

        ::close(pipefd[1]);
        output.clear();
        char buf[1024];
        for (;;) {
            ssize_t n = ::read(pipefd[0], buf, sizeof(buf));
            if (n <= 0) {
                break;
            }
            output.append(buf, static_cast<std::size_t>(n));
            if (output.size() > 8192) {
                output.resize(8192);
                output += "\n...";
                break;
            }
        }
        ::close(pipefd[0]);

        int status = 0;
        if (::waitpid(pid, &status, 0) < 0) {
            return -1;
        }
        if (WIFEXITED(status)) {
            return WEXITSTATUS(status);
        }
        return -1;
    }

    std::filesystem::path temp_dir_;
    std::filesystem::path include_dir_;
    std::vector<void*> handles_;
    int counter_{0};
};

#endif // JIT_COMPILER_H
