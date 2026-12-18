#pragma once

#include "newton/expression.hpp"
#include "newton/solver.hpp"
#include "plot_widget.hpp"

#include <QCheckBox>
#include <QComboBox>
#include <QLabel>
#include <QLineEdit>
#include <QMainWindow>
#include <QPushButton>
#include <QSpinBox>
#include <QTableWidget>
#include <QTextEdit>

#include <optional>

namespace newton::gui {

class MainWindow : public QMainWindow {
    Q_OBJECT

public:
    explicit MainWindow(QWidget* parent = nullptr);

    QComboBox* preset_combo() const noexcept { return preset_combo_; }
    QComboBox* mode_combo() const noexcept { return mode_combo_; }
    QLineEdit* expr_edit() const noexcept { return expr_edit_; }
    QLineEdit* deriv_edit() const noexcept { return deriv_edit_; }
    QCheckBox* custom_deriv_check() const noexcept { return custom_deriv_check_; }
    QLineEdit* x0_a_edit() const noexcept { return x0_a_edit_; }
    QLineEdit* x0_b_edit() const noexcept { return x0_b_edit_; }
    QLineEdit* eps_edit() const noexcept { return eps_edit_; }
    QSpinBox* mit_spin() const noexcept { return mit_spin_; }
    QPushButton* solve_button() const noexcept { return solve_btn_; }
    QPushButton* reset_button() const noexcept { return reset_btn_; }
    QLabel* parse_status_label() const noexcept { return parse_status_label_; }
    QLabel* status_badge() const noexcept { return status_badge_; }
    QLabel* proof_badge() const noexcept { return proof_badge_; }
    QTextEdit* summary_text() const noexcept { return summary_text_; }
    QTableWidget* history_table() const noexcept { return history_table_; }
    PlotWidget* plot_widget() const noexcept { return plot_widget_; }
    const std::optional<newton::SolverResult>& last_result() const noexcept { return last_result_; }

public slots:
    void solve();
    void reset_all();

private slots:
    void on_preset_changed(int index);
    void on_mode_changed(int index);
    void on_expression_edited();
    void on_custom_deriv_toggled(bool checked);
    void export_csv();
    void export_json();
    void copy_summary();
    void show_syntax_help();
    void show_about();

private:
    void build_menus();
    void build_ui();
    void update_live_parse();
    void populate_result_ui(const newton::SolverResult& res);
    void populate_history_table(const newton::SolverResult& res);
    void set_badge_style(QLabel* label, const QString& text, const QString& bg, const QString& fg, const QString& border);

    QComboBox* preset_combo_{nullptr};
    QLineEdit* expr_edit_{nullptr};
    QLabel* parse_status_label_{nullptr};
    QLineEdit* deriv_edit_{nullptr};
    QCheckBox* custom_deriv_check_{nullptr};

    QComboBox* mode_combo_{nullptr};
    QLabel* x0_a_label_{nullptr};
    QLineEdit* x0_a_edit_{nullptr};
    QLabel* x0_b_label_{nullptr};
    QLineEdit* x0_b_edit_{nullptr};
    QLineEdit* eps_edit_{nullptr};
    QSpinBox* mit_spin_{nullptr};
    QPushButton* solve_btn_{nullptr};
    QPushButton* reset_btn_{nullptr};

    QLabel* status_badge_{nullptr};
    QLabel* proof_badge_{nullptr};
    QTextEdit* summary_text_{nullptr};

    PlotWidget* plot_widget_{nullptr};
    QTableWidget* history_table_{nullptr};

    std::optional<newton::Expression> current_expr_;
    std::optional<newton::Expression> current_deriv_;
    std::optional<newton::SolverResult> last_result_;
    bool updating_preset_{false};
};

}  // namespace newton::gui
