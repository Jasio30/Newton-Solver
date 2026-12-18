#pragma once

#include "newton/expression.hpp"
#include "newton/solver.hpp"

#include <QPoint>
#include <QWidget>

#include <optional>

namespace newton::gui {

class PlotWidget : public QWidget {
    Q_OBJECT

public:
    explicit PlotWidget(QWidget* parent = nullptr);

    void set_data(
        const std::optional<newton::Expression>& expr,
        const std::optional<newton::SolverResult>& result);

    void clear();

public slots:
    void reset_view();

protected:
    void paintEvent(QPaintEvent* event) override;
    void wheelEvent(QWheelEvent* event) override;
    void mousePressEvent(QMouseEvent* event) override;
    void mouseMoveEvent(QMouseEvent* event) override;
    void mouseReleaseEvent(QMouseEvent* event) override;
    void mouseDoubleClickEvent(QMouseEvent* event) override;

private:
    void compute_auto_frame();
    QRectF plot_rect() const;
    QPointF world_to_screen(double x, double y, const QRectF& rect) const;
    std::pair<double, double> screen_to_world(const QPointF& pt, const QRectF& rect) const;

    std::optional<newton::Expression> expr_;
    std::optional<newton::SolverResult> result_;

    double view_xmin_{-3.0};
    double view_xmax_{3.0};
    double view_ymin_{-3.0};
    double view_ymax_{3.0};

    double auto_xmin_{-3.0};
    double auto_xmax_{3.0};
    double auto_ymin_{-3.0};
    double auto_ymax_{3.0};

    bool dragging_{false};
    QPoint last_mouse_pos_;
};

}  // namespace newton::gui
