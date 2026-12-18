#include "main_window.hpp"

#include "newton/formatting.hpp"
#include "newton/presets.hpp"

#include <QApplication>
#include <QClipboard>
#include <QFileDialog>
#include <QFontDatabase>
#include <QFormLayout>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QMenuBar>
#include <QMessageBox>
#include <QScrollArea>
#include <QSplitter>
#include <QStatusBar>
#include <QVBoxLayout>

#include <fstream>

namespace newton::gui {

MainWindow::MainWindow(QWidget* parent)
    : QMainWindow(parent) {
    setWindowTitle("ProjectEAN - Newton's Method & Interval Solver");
    resize(1160, 740);
    setMinimumSize(900, 600);

    build_menus();
    build_ui();

    // Load first preset cleanly on startup
    preset_combo_->setCurrentIndex(1);
    on_mode_changed(mode_combo_->currentIndex());
}

void MainWindow::build_menus() {
    QMenu* file_menu = menuBar()->addMenu("&File");
    file_menu->addAction("Export Iteration History (&CSV)...", this, &MainWindow::export_csv);
    file_menu->addAction("Export Full Result (&JSON)...", this, &MainWindow::export_json);
    file_menu->addAction("&Copy Summary", this, &MainWindow::copy_summary);
    file_menu->addSeparator();
    file_menu->addAction("&Quit", this, &QWidget::close);

    QMenu* view_menu = menuBar()->addMenu("&View");
    view_menu->addAction("&Reset Plot Zoom", [this]() {
        if (plot_widget_) {
            plot_widget_->reset_view();
        }
    });

    QMenu* help_menu = menuBar()->addMenu("&Help");
    help_menu->addAction("&Syntax & Functions Reference", this, &MainWindow::show_syntax_help);
    help_menu->addAction("&About ProjectEAN", this, &MainWindow::show_about);
}

void MainWindow::build_ui() {
    auto* central = new QWidget(this);
    auto* main_layout = new QHBoxLayout(central);
    main_layout->setContentsMargins(10, 10, 10, 10);

    auto* h_splitter = new QSplitter(Qt::Horizontal, central);
    main_layout->addWidget(h_splitter);

    // --- Left Control Panel ---
    auto* left_scroll = new QScrollArea(h_splitter);
    left_scroll->setWidgetResizable(true);
    left_scroll->setMinimumWidth(360);
    left_scroll->setMaximumWidth(460);
    left_scroll->setFrameShape(QFrame::NoFrame);

    auto* left_panel = new QWidget(left_scroll);
    auto* left_layout = new QVBoxLayout(left_panel);
    left_layout->setSpacing(10);
    left_layout->setContentsMargins(2, 2, 6, 2);

    // Equation Group
    auto* eq_group = new QGroupBox("Equation", left_panel);
    auto* eq_form = new QFormLayout(eq_group);
    eq_form->setSpacing(8);

    preset_combo_ = new QComboBox(eq_group);
    preset_combo_->setObjectName("presetCombo");
    preset_combo_->addItem("Custom Expression...");
    for (const auto& p : newton::builtin_presets()) {
        preset_combo_->addItem(QString::fromStdString(p.display_name));
    }
    eq_form->addRow("Preset:", preset_combo_);

    expr_edit_ = new QLineEdit(eq_group);
    expr_edit_->setObjectName("exprEdit");
    expr_edit_->setPlaceholderText("e.g. cos(x) - x  or  x^2 = 2");
    eq_form->addRow("f(x) =", expr_edit_);

    parse_status_label_ = new QLabel(eq_group);
    parse_status_label_->setObjectName("parseStatusLabel");
    parse_status_label_->setWordWrap(true);
    eq_form->addRow("", parse_status_label_);

    deriv_edit_ = new QLineEdit(eq_group);
    deriv_edit_->setObjectName("derivEdit");
    deriv_edit_->setReadOnly(true);
    eq_form->addRow("f'(x) =", deriv_edit_);

    custom_deriv_check_ = new QCheckBox("Override f'(x) manually", eq_group);
    custom_deriv_check_->setObjectName("customDerivCheck");
    eq_form->addRow("", custom_deriv_check_);

    left_layout->addWidget(eq_group);

    // Solver Config Group
    auto* cfg_group = new QGroupBox("Solver Settings", left_panel);
    auto* cfg_form = new QFormLayout(cfg_group);
    cfg_form->setSpacing(8);

    mode_combo_ = new QComboBox(cfg_group);
    mode_combo_->setObjectName("modeCombo");
    mode_combo_->addItem("Floating-Point", static_cast<int>(newton::SolverMode::FloatingPoint));
    mode_combo_->addItem("Interval Arithmetic (Point)", static_cast<int>(newton::SolverMode::IntervalPoint));
    mode_combo_->addItem("Interval Newton (Interval)", static_cast<int>(newton::SolverMode::IntervalNewton));
    cfg_form->addRow("Mode:", mode_combo_);

    x0_a_label_ = new QLabel("Starting point (x0):", cfg_group);
    x0_a_edit_ = new QLineEdit("1.0", cfg_group);
    x0_a_edit_->setObjectName("x0AEdit");
    cfg_form->addRow(x0_a_label_, x0_a_edit_);

    x0_b_label_ = new QLabel("Right endpoint (b):", cfg_group);
    x0_b_edit_ = new QLineEdit("2.0", cfg_group);
    x0_b_edit_->setObjectName("x0BEdit");
    cfg_form->addRow(x0_b_label_, x0_b_edit_);

    eps_edit_ = new QLineEdit("1e-16", cfg_group);
    eps_edit_->setObjectName("epsEdit");
    cfg_form->addRow("Tolerance (eps):", eps_edit_);

    mit_spin_ = new QSpinBox(cfg_group);
    mit_spin_->setObjectName("mitSpin");
    mit_spin_->setRange(1, 10000);
    mit_spin_->setValue(100);
    cfg_form->addRow("Max iterations (mit):", mit_spin_);

    auto* btn_row = new QHBoxLayout();
    solve_btn_ = new QPushButton("Solve", cfg_group);
    solve_btn_->setObjectName("solveBtn");
    solve_btn_->setDefault(true);
    solve_btn_->setStyleSheet(
        "QPushButton { background-color: #2563EB; color: white; font-weight: bold; "
        "padding: 7px 18px; border-radius: 5px; border: none; }"
        "QPushButton:hover { background-color: #1D4ED8; }"
        "QPushButton:pressed { background-color: #1E40AF; }");

    reset_btn_ = new QPushButton("Reset", cfg_group);
    reset_btn_->setObjectName("resetBtn");
    reset_btn_->setStyleSheet(
        "QPushButton { background-color: #E2E8F0; color: #1E293B; font-weight: 600; "
        "padding: 7px 14px; border-radius: 5px; border: none; }"
        "QPushButton:hover { background-color: #CBD5E1; }");

    btn_row->addWidget(solve_btn_, 2);
    btn_row->addWidget(reset_btn_, 1);
    cfg_form->addRow(btn_row);

    left_layout->addWidget(cfg_group);

    // Result Summary Group
    auto* res_group = new QGroupBox("Result Summary", left_panel);
    auto* res_layout = new QVBoxLayout(res_group);
    res_layout->setSpacing(6);

    status_badge_ = new QLabel("Ready", res_group);
    status_badge_->setObjectName("statusBadge");
    status_badge_->setWordWrap(true);
    set_badge_style(status_badge_, "Ready - Click Solve to run", "#F1F5F9", "#334155", "#CBD5E1");
    res_layout->addWidget(status_badge_);

    proof_badge_ = new QLabel(res_group);
    proof_badge_->setObjectName("proofBadge");
    proof_badge_->setWordWrap(true);
    proof_badge_->setVisible(false);
    res_layout->addWidget(proof_badge_);

    summary_text_ = new QTextEdit(res_group);
    summary_text_->setObjectName("summaryText");
    summary_text_->setReadOnly(true);
    summary_text_->setFont(QFontDatabase::systemFont(QFontDatabase::FixedFont));
    summary_text_->setMinimumHeight(140);
    res_layout->addWidget(summary_text_);

    left_layout->addWidget(res_group, 1);

    left_scroll->setWidget(left_panel);
    h_splitter->addWidget(left_scroll);

    // --- Right Plot & Table Panel ---
    auto* v_splitter = new QSplitter(Qt::Vertical, h_splitter);

    auto* plot_container = new QWidget(v_splitter);
    auto* plot_layout = new QVBoxLayout(plot_container);
    plot_layout->setContentsMargins(0, 0, 0, 0);
    plot_layout->setSpacing(4);

    auto* plot_header = new QHBoxLayout();
    auto* plot_title = new QLabel("Function & Iteration Plot", plot_container);
    plot_title->setStyleSheet("font-weight: bold; color: #1E293B;");
    auto* zoom_reset_btn = new QPushButton("Reset Zoom", plot_container);
    zoom_reset_btn->setMaximumWidth(100);
    plot_header->addWidget(plot_title);
    plot_header->addStretch(1);
    plot_header->addWidget(zoom_reset_btn);
    plot_layout->addLayout(plot_header);

    plot_widget_ = new PlotWidget(plot_container);
    plot_widget_->setObjectName("plotWidget");
    plot_layout->addWidget(plot_widget_, 1);

    v_splitter->addWidget(plot_container);

    history_table_ = new QTableWidget(v_splitter);
    history_table_->setObjectName("historyTable");
    history_table_->setEditTriggers(QAbstractItemView::NoEditTriggers);
    history_table_->setAlternatingRowColors(true);
    history_table_->setSelectionBehavior(QAbstractItemView::SelectRows);
    history_table_->setFont(QFontDatabase::systemFont(QFontDatabase::FixedFont));
    history_table_->horizontalHeader()->setStretchLastSection(true);
    v_splitter->addWidget(history_table_);

    v_splitter->setSizes({420, 260});
    h_splitter->addWidget(v_splitter);
    h_splitter->setSizes({400, 740});

    setCentralWidget(central);
    statusBar()->showMessage("Ready");

    // Signals
    connect(preset_combo_, QOverload<int>::of(&QComboBox::currentIndexChanged),
            this, &MainWindow::on_preset_changed);
    connect(mode_combo_, QOverload<int>::of(&QComboBox::currentIndexChanged),
            this, &MainWindow::on_mode_changed);
    connect(expr_edit_, &QLineEdit::textChanged, this, &MainWindow::on_expression_edited);
    connect(deriv_edit_, &QLineEdit::textChanged, this, [this]() {
        if (custom_deriv_check_->isChecked()) {
            update_live_parse();
        }
    });
    connect(custom_deriv_check_, &QCheckBox::toggled, this, &MainWindow::on_custom_deriv_toggled);
    connect(solve_btn_, &QPushButton::clicked, this, &MainWindow::solve);
    connect(reset_btn_, &QPushButton::clicked, this, &MainWindow::reset_all);
    connect(zoom_reset_btn, &QPushButton::clicked, plot_widget_, &PlotWidget::reset_view);
    connect(expr_edit_, &QLineEdit::returnPressed, this, &MainWindow::solve);
    connect(x0_a_edit_, &QLineEdit::returnPressed, this, &MainWindow::solve);
    connect(x0_b_edit_, &QLineEdit::returnPressed, this, &MainWindow::solve);
    connect(eps_edit_, &QLineEdit::returnPressed, this, &MainWindow::solve);
}

void MainWindow::set_badge_style(
    QLabel* label,
    const QString& text,
    const QString& bg,
    const QString& fg,
    const QString& border) {
    label->setText(text);
    label->setStyleSheet(QString(
        "QLabel { background-color: %1; color: %2; border: 1px solid %3; "
        "border-radius: 5px; padding: 6px 8px; font-weight: bold; }")
        .arg(bg, fg, border));
}

void MainWindow::on_preset_changed(int index) {
    if (index <= 0) {
        return;
    }
    const auto& presets = newton::builtin_presets();
    std::size_t p_idx = static_cast<std::size_t>(index - 1);
    if (p_idx >= presets.size()) {
        return;
    }
    const auto& preset = presets[p_idx];

    updating_preset_ = true;
    custom_deriv_check_->setChecked(false);
    expr_edit_->setText(QString::fromStdString(preset.expression));
    x0_a_edit_->setText(QString::fromStdString(preset.default_x0));
    x0_b_edit_->setText(QString::fromStdString(preset.default_b));
    if (static_cast<newton::SolverMode>(mode_combo_->currentData().toInt()) ==
        newton::SolverMode::IntervalNewton) {
        x0_a_edit_->setText(QString::fromStdString(preset.default_a));
    }
    updating_preset_ = false;

    update_live_parse();
    last_result_.reset();
    plot_widget_->set_data(current_expr_, std::nullopt);
    summary_text_->clear();
    history_table_->clear();
    history_table_->setRowCount(0);
    history_table_->setColumnCount(0);
    proof_badge_->setVisible(false);
    set_badge_style(status_badge_, "Preset loaded - Click Solve", "#F1F5F9", "#334155", "#CBD5E1");
    statusBar()->showMessage(QString("Loaded preset: %1").arg(QString::fromStdString(preset.display_name)));
}

void MainWindow::on_mode_changed(int /*index*/) {
    auto mode = static_cast<newton::SolverMode>(mode_combo_->currentData().toInt());
    const bool is_interval = (mode == newton::SolverMode::IntervalNewton);
    x0_a_label_->setText(is_interval ? "Left endpoint (a):" : "Starting point (x0):");
    x0_b_label_->setVisible(is_interval);
    x0_b_edit_->setVisible(is_interval);
    x0_b_edit_->setEnabled(is_interval);

    // Sync default endpoints if a preset is currently selected
    int p_combo_idx = preset_combo_->currentIndex();
    if (p_combo_idx > 0) {
        std::size_t p_idx = static_cast<std::size_t>(p_combo_idx - 1);
        const auto& presets = newton::builtin_presets();
        if (p_idx < presets.size()) {
            x0_a_edit_->setText(QString::fromStdString(
                is_interval ? presets[p_idx].default_a : presets[p_idx].default_x0));
            x0_b_edit_->setText(QString::fromStdString(presets[p_idx].default_b));
        }
    }
}

void MainWindow::on_expression_edited() {
    if (!updating_preset_ && preset_combo_->currentIndex() != 0) {
        preset_combo_->blockSignals(true);
        preset_combo_->setCurrentIndex(0);
        preset_combo_->blockSignals(false);
    }
    update_live_parse();
}

void MainWindow::on_custom_deriv_toggled(bool checked) {
    deriv_edit_->setReadOnly(!checked);
    update_live_parse();
}

void MainWindow::update_live_parse() {
    current_expr_.reset();
    current_deriv_.reset();

    const std::string expr_src = expr_edit_->text().toStdString();
    try {
        newton::Expression parsed = newton::Expression::parse(expr_src);
        current_expr_ = parsed;

        if (!custom_deriv_check_->isChecked()) {
            newton::Expression auto_df = parsed.derivative();
            current_deriv_ = auto_df;
            deriv_edit_->blockSignals(true);
            deriv_edit_->setText(QString::fromStdString(auto_df.to_string()));
            deriv_edit_->blockSignals(false);
        } else {
            newton::Expression manual_df = newton::Expression::parse(deriv_edit_->text().toStdString());
            current_deriv_ = manual_df;
        }

        parse_status_label_->setText("Valid expression");
        parse_status_label_->setStyleSheet("color: #059669; font-size: 11px;");
    } catch (const newton::SyntaxError& err) {
        parse_status_label_->setText(
            QString("Syntax error (col %1): %2")
                .arg(err.position)
                .arg(QString::fromStdString(err.what())));
        parse_status_label_->setStyleSheet("color: #DC2626; font-size: 11px;");
        if (!custom_deriv_check_->isChecked()) {
            deriv_edit_->blockSignals(true);
            deriv_edit_->clear();
            deriv_edit_->blockSignals(false);
        }
    } catch (const std::exception& err) {
        parse_status_label_->setText(QString("Error: %1").arg(QString::fromStdString(err.what())));
        parse_status_label_->setStyleSheet("color: #DC2626; font-size: 11px;");
    }
}

void MainWindow::solve() {
    update_live_parse();
    if (!current_expr_.has_value() || !current_deriv_.has_value()) {
        set_badge_style(status_badge_, "Input Error: Invalid f(x) or f'(x)", "#FEE2E2", "#991B1B", "#FCA5A5");
        summary_text_->setPlainText(parse_status_label_->text());
        statusBar()->showMessage("Cannot solve: fix expression syntax error");
        return;
    }

    const auto mode = static_cast<newton::SolverMode>(mode_combo_->currentData().toInt());
    newton::SolverConfig cfg;
    cfg.mode = mode;
    cfg.max_iterations = mit_spin_->value();
    cfg.record_history = true;

    try {
        cfg.tolerance = newton::parse_strict_long_double(eps_edit_->text().toStdString());
    } catch (const std::exception& err) {
        set_badge_style(status_badge_, "Input Error: Invalid tolerance", "#FEE2E2", "#991B1B", "#FCA5A5");
        summary_text_->setPlainText(QString::fromStdString(err.what()));
        return;
    }

    newton::SolverResult result;
    try {
        if (mode == newton::SolverMode::FloatingPoint) {
            long double x0 = newton::parse_strict_long_double(x0_a_edit_->text().toStdString());
            result = newton::NewtonSolver::solve_float(*current_expr_, *current_deriv_, x0, cfg);
        } else if (mode == newton::SolverMode::IntervalPoint) {
            newton::Interval x0 = newton::Interval::from_string(x0_a_edit_->text().toStdString());
            result = newton::NewtonSolver::solve_interval_point(*current_expr_, *current_deriv_, x0, cfg);
        } else {
            newton::Interval x0 = newton::Interval::from_endpoint_strings(
                x0_a_edit_->text().toStdString(),
                x0_b_edit_->text().toStdString());
            result = newton::NewtonSolver::solve_interval_newton(*current_expr_, *current_deriv_, x0, cfg);
        }
    } catch (const std::exception& err) {
        set_badge_style(status_badge_, "Input Error: Invalid starting point/interval", "#FEE2E2", "#991B1B", "#FCA5A5");
        summary_text_->setPlainText(QString::fromStdString(err.what()));
        statusBar()->showMessage("Invalid numeric input");
        return;
    }

    last_result_ = result;
    populate_result_ui(result);
    populate_history_table(result);
    plot_widget_->set_data(current_expr_, last_result_);
}

void MainWindow::populate_result_ui(const newton::SolverResult& res) {
    const auto status_sv = newton::status_to_string(res.status);
    const QString status_name = QString::fromUtf8(
        status_sv.data(),
        static_cast<qsizetype>(status_sv.size()));

    switch (res.status) {
        case newton::SolverStatus::Success:
            set_badge_style(status_badge_, "Status: " + status_name, "#DCFCE7", "#166534", "#86EFAC");
            break;
        case newton::SolverStatus::NoRootInInterval:
        case newton::SolverStatus::MaxIterationsReached:
            set_badge_style(status_badge_, "Status: " + status_name, "#FEF3C7", "#92400E", "#FCD34D");
            break;
        default:
            set_badge_style(status_badge_, "Status: " + status_name, "#FEE2E2", "#991B1B", "#FCA5A5");
            break;
    }

    if (res.mode == newton::SolverMode::IntervalNewton) {
        proof_badge_->setVisible(true);
        if (res.root_existence_proven) {
            set_badge_style(
                proof_badge_,
                "Proof: Unique root existence & uniqueness verified (N(X) <= X)",
                "#ECFDF5", "#065F46", "#6EE7B7");
        } else if (res.status == newton::SolverStatus::NoRootInInterval) {
            set_badge_style(
                proof_badge_,
                "Proof: Guaranteed no root in starting interval (N(X) & X disjoint)",
                "#FFFBEB", "#92400E", "#FCD34D");
        } else {
            set_badge_style(
                proof_badge_,
                "Proof: Root existence not proven over current interval",
                "#F8FAFC", "#475569", "#CBD5E1");
        }
    } else {
        proof_badge_->setVisible(false);
    }

    std::string text = newton::format_result_text(
        res,
        current_expr_->to_string(),
        current_deriv_->to_string(),
        false);
    summary_text_->setPlainText(QString::fromStdString(text));

    statusBar()->showMessage(
        QString("%1 (%2 iterations)").arg(status_name).arg(res.iterations));
}

void MainWindow::populate_history_table(const newton::SolverResult& res) {
    history_table_->clear();
    const int rows = static_cast<int>(res.history.size());
    history_table_->setRowCount(rows);

    if (res.mode == newton::SolverMode::FloatingPoint) {
        history_table_->setColumnCount(5);
        history_table_->setHorizontalHeaderLabels({"Step", "x", "f(x)", "f'(x)", "Step Size"});
        for (int r = 0; r < rows; ++r) {
            const auto& rec = res.history[static_cast<std::size_t>(r)];
            history_table_->setItem(r, 0, new QTableWidgetItem(QString::number(rec.step)));
            history_table_->setItem(r, 1, new QTableWidgetItem(QString::fromStdString(newton::format_real(rec.x, 17))));
            history_table_->setItem(r, 2, new QTableWidgetItem(QString::fromStdString(newton::format_real(rec.fx, 14))));
            history_table_->setItem(r, 3, new QTableWidgetItem(QString::fromStdString(newton::format_real(rec.dfx, 14))));
            history_table_->setItem(r, 4, new QTableWidgetItem(QString::fromStdString(newton::format_real(rec.step_size, 10))));
        }
    } else {
        history_table_->setColumnCount(6);
        history_table_->setHorizontalHeaderLabels({"Step", "X.lo", "X.hi", "Width", "|dMid|", "N(X) <= X"});
        for (int r = 0; r < rows; ++r) {
            const auto& rec = res.history[static_cast<std::size_t>(r)];
            auto [lo_s, hi_s] = rec.x_iv.to_strings(17);
            history_table_->setItem(r, 0, new QTableWidgetItem(QString::number(rec.step)));
            history_table_->setItem(r, 1, new QTableWidgetItem(QString::fromStdString(lo_s)));
            history_table_->setItem(r, 2, new QTableWidgetItem(QString::fromStdString(hi_s)));
            history_table_->setItem(r, 3, new QTableWidgetItem(QString::fromStdString(newton::format_real(rec.width, 8))));
            history_table_->setItem(r, 4, new QTableWidgetItem(QString::fromStdString(newton::format_real(rec.midpoint_step, 8))));
            history_table_->setItem(r, 5, new QTableWidgetItem(rec.subset_proven ? "Yes" : "No"));
        }
    }
    history_table_->resizeColumnsToContents();
}

void MainWindow::reset_all() {
    custom_deriv_check_->setChecked(false);
    eps_edit_->setText("1e-16");
    mit_spin_->setValue(100);
    if (preset_combo_->currentIndex() == 1) {
        on_preset_changed(1);
    } else {
        preset_combo_->setCurrentIndex(1);
    }
}

void MainWindow::export_csv() {
    if (!last_result_.has_value()) {
        QMessageBox::information(this, "Export CSV", "Run the solver first to generate iteration results.");
        return;
    }
    QString path = QFileDialog::getSaveFileName(this, "Export Iteration History (CSV)", "newton_history.csv", "CSV Files (*.csv)");
    if (path.isEmpty()) {
        return;
    }
    std::ofstream out(path.toStdString());
    if (!out) {
        QMessageBox::warning(this, "Export CSV", "Failed to open destination file for writing.");
        return;
    }
    out << newton::format_result_csv(*last_result_);
    statusBar()->showMessage("Exported CSV to " + path);
}

void MainWindow::export_json() {
    if (!last_result_.has_value() || !current_expr_.has_value() || !current_deriv_.has_value()) {
        QMessageBox::information(this, "Export JSON", "Run the solver first to generate results.");
        return;
    }
    QString path = QFileDialog::getSaveFileName(this, "Export Full Result (JSON)", "newton_result.json", "JSON Files (*.json)");
    if (path.isEmpty()) {
        return;
    }
    std::ofstream out(path.toStdString());
    if (!out) {
        QMessageBox::warning(this, "Export JSON", "Failed to open destination file for writing.");
        return;
    }
    out << newton::format_result_json(*last_result_, current_expr_->to_string(), current_deriv_->to_string());
    statusBar()->showMessage("Exported JSON to " + path);
}

void MainWindow::copy_summary() {
    if (summary_text_->toPlainText().isEmpty()) {
        return;
    }
    QApplication::clipboard()->setText(summary_text_->toPlainText());
    statusBar()->showMessage("Summary copied to clipboard");
}

void MainWindow::show_syntax_help() {
    QMessageBox::information(
        this,
        "Expression Syntax & Functions",
        "Supported variable:\n"
        "  x (case-insensitive)\n\n"
        "Supported constants:\n"
        "  pi, e\n\n"
        "Operators (standard precedence):\n"
        "  +, -, *, /, ^ (right-associative), = (lhs = rhs -> lhs - rhs)\n"
        "  Implicit multiplication: 2x, 3(x+1), 2sin(x), (x-1)(x+1)\n"
        "  Power shorthand: sin^2(x), cos^-1(x)\n\n"
        "Functions:\n"
        "  sin, cos, tan, asin, acos, atan\n"
        "  sinh, cosh, tanh\n"
        "  exp, ln, log (alias for ln), log10\n"
        "  sqrt, cbrt, abs, sgn");
}

void MainWindow::show_about() {
    QMessageBox::about(
        this,
        "About ProjectEAN",
        "ProjectEAN v1.0.0\n\n"
        "Root-finding solver implementing Floating-Point Newton,\n"
        "Point-Interval Newton, and Moore's Interval Newton Method\n"
        "with outward-rounded MPFR interval arithmetic and\n"
        "automatic symbolic differentiation.");
}

}  // namespace newton::gui
