#include "main_window.hpp"

#include <QPixmap>
#include <QtTest/QtTest>

class TestGui : public QObject {
    Q_OBJECT

private slots:
    void test_presets_and_validation() {
        newton::gui::MainWindow win;
        win.show();
        QVERIFY(QTest::qWaitForWindowExposed(&win));

        // Initial preset 1 -> x^2 - 2
        QCOMPARE(win.expr_edit()->text(), QString("x^2 - 2"));
        QCOMPARE(win.deriv_edit()->text(), QString("2 * x"));
        QVERIFY(win.parse_status_label()->text().contains("Valid"));

        // Switch preset to Dottie number (cos(x) - x)
        int dottie_idx = win.preset_combo()->findText("cos(x) - x = 0");
        QVERIFY(dottie_idx > 0);
        win.preset_combo()->setCurrentIndex(dottie_idx);
        QCOMPARE(win.expr_edit()->text(), QString("cos(x) - x"));
        QCOMPARE(win.deriv_edit()->text(), QString("-sin(x) - 1"));

        // Live syntax error detection
        win.expr_edit()->setText("sin(");
        QVERIFY(win.parse_status_label()->text().contains("Syntax error"));
        QCOMPARE(win.deriv_edit()->text(), QString(""));

        // Restore valid custom expression
        win.expr_edit()->setText("x^2 - 2");
        QVERIFY(win.parse_status_label()->text().contains("Valid"));
    }

    void test_mode_switching_and_solving() {
        newton::gui::MainWindow win;
        win.show();
        QVERIFY(QTest::qWaitForWindowExposed(&win));

        // Mode 0: Floating-Point -> right endpoint hidden
        win.mode_combo()->setCurrentIndex(0);
        QVERIFY(!win.x0_b_edit()->isVisible());
        win.solve_button()->click();
        QVERIFY(win.last_result().has_value());
        QCOMPARE(win.last_result()->status, newton::SolverStatus::Success);
        QVERIFY(win.history_table()->rowCount() >= 2);
        QVERIFY(win.status_badge()->text().contains("Success"));
        QVERIFY(!win.proof_badge()->isVisible());

        // Mode 1: Interval Arithmetic (Point) -> right endpoint hidden
        win.mode_combo()->setCurrentIndex(1);
        QVERIFY(!win.x0_b_edit()->isVisible());
        win.solve_button()->click();
        QVERIFY(win.last_result().has_value());
        QCOMPARE(win.last_result()->status, newton::SolverStatus::Success);
        QCOMPARE(win.history_table()->columnCount(), 6);

        // Mode 2: Interval Newton (Interval) -> right endpoint visible & proof badge shown
        win.mode_combo()->setCurrentIndex(2);
        QVERIFY(win.x0_b_edit()->isVisible());
        QVERIFY(win.x0_b_edit()->isEnabled());
        win.solve_button()->click();
        QVERIFY(win.last_result().has_value());
        QCOMPARE(win.last_result()->status, newton::SolverStatus::Success);
        QVERIFY(win.last_result()->root_existence_proven);
        QVERIFY(win.proof_badge()->isVisible());
        QVERIFY(win.proof_badge()->text().contains("Unique root"));

        // Render PlotWidget via grab() to verify painting runs cleanly without crash
        QPixmap pix = win.plot_widget()->grab();
        QVERIFY(!pix.isNull());
        QVERIFY(pix.width() > 0 && pix.height() > 0);
    }
};

QTEST_MAIN(TestGui)
#include "test_gui.moc"
