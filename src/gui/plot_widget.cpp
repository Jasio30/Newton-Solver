#include "plot_widget.hpp"

#include <QMouseEvent>
#include <QPainter>
#include <QPainterPath>
#include <QWheelEvent>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace newton::gui {

namespace {

constexpr double kMarginLeft = 62.0;
constexpr double kMarginRight = 18.0;
constexpr double kMarginTop = 18.0;
constexpr double kMarginBottom = 34.0;

double nice_tick_step(double span, int target_ticks) {
    if (!(span > 0.0) || !std::isfinite(span) || target_ticks < 1) {
        return 1.0;
    }
    double rough = span / static_cast<double>(target_ticks);
    double pow10 = std::pow(10.0, std::floor(std::log10(rough)));
    double norm = rough / pow10;
    double nice_norm = 10.0;
    if (norm < 1.5) {
        nice_norm = 1.0;
    } else if (norm < 3.0) {
        nice_norm = 2.0;
    } else if (norm < 7.0) {
        nice_norm = 5.0;
    }
    return nice_norm * pow10;
}

QString format_tick(double val, double step) {
    if (std::abs(val) < step * 1e-9) {
        return "0";
    }
    if (std::abs(val) >= 1e5 || (std::abs(val) > 0.0 && std::abs(val) < 1e-4)) {
        return QString::number(val, 'g', 4);
    }
    int decimals = 0;
    if (step < 1.0) {
        decimals = std::clamp(static_cast<int>(std::ceil(-std::log10(step))) + 1, 0, 6);
    }
    QString s = QString::number(val, 'f', decimals);
    if (s.contains('.')) {
        while (s.endsWith('0')) {
            s.chop(1);
        }
        if (s.endsWith('.')) {
            s.chop(1);
        }
    }
    return s;
}

}  // namespace

PlotWidget::PlotWidget(QWidget* parent)
    : QWidget(parent) {
    setMinimumSize(320, 220);
    setMouseTracking(true);
    setFocusPolicy(Qt::ClickFocus);
}

void PlotWidget::set_data(
    const std::optional<newton::Expression>& expr,
    const std::optional<newton::SolverResult>& result) {
    expr_ = expr;
    result_ = result;
    compute_auto_frame();
    reset_view();
}

void PlotWidget::clear() {
    expr_.reset();
    result_.reset();
    auto_xmin_ = -3.0;
    auto_xmax_ = 3.0;
    auto_ymin_ = -3.0;
    auto_ymax_ = 3.0;
    reset_view();
}

void PlotWidget::reset_view() {
    view_xmin_ = auto_xmin_;
    view_xmax_ = auto_xmax_;
    view_ymin_ = auto_ymin_;
    view_ymax_ = auto_ymax_;
    update();
}

QRectF PlotWidget::plot_rect() const {
    double w = std::max(10.0, static_cast<double>(width()) - kMarginLeft - kMarginRight);
    double h = std::max(10.0, static_cast<double>(height()) - kMarginTop - kMarginBottom);
    return QRectF(kMarginLeft, kMarginTop, w, h);
}

QPointF PlotWidget::world_to_screen(double x, double y, const QRectF& rect) const {
    double sx = rect.left() + ((x - view_xmin_) / (view_xmax_ - view_xmin_)) * rect.width();
    double sy = rect.bottom() - ((y - view_ymin_) / (view_ymax_ - view_ymin_)) * rect.height();
    return QPointF(sx, sy);
}

std::pair<double, double> PlotWidget::screen_to_world(const QPointF& pt, const QRectF& rect) const {
    double x = view_xmin_ + ((pt.x() - rect.left()) / rect.width()) * (view_xmax_ - view_xmin_);
    double y = view_ymin_ + ((rect.bottom() - pt.y()) / rect.height()) * (view_ymax_ - view_ymin_);
    return {x, y};
}

void PlotWidget::compute_auto_frame() {
    double min_x = std::numeric_limits<double>::infinity();
    double max_x = -std::numeric_limits<double>::infinity();

    auto include_x = [&](double x) {
        if (std::isfinite(x) && std::abs(x) < 1e6) {
            min_x = std::min(min_x, x);
            max_x = std::max(max_x, x);
        }
    };

    if (result_.has_value()) {
        if (result_->mode == newton::SolverMode::FloatingPoint) {
            if (!result_->history.empty()) {
                include_x(static_cast<double>(result_->history.front().x));
                for (std::size_t i = 1; i < result_->history.size() && i <= 12; ++i) {
                    include_x(static_cast<double>(result_->history[i].x));
                }
            }
            if (result_->status == newton::SolverStatus::Success) {
                include_x(static_cast<double>(result_->root_real));
            }
        } else {
            if (!result_->history.empty()) {
                include_x(static_cast<double>(result_->history.front().x_iv.lo()));
                include_x(static_cast<double>(result_->history.front().x_iv.hi()));
            }
            include_x(static_cast<double>(result_->root_interval.lo()));
            include_x(static_cast<double>(result_->root_interval.hi()));
        }
    }

    if (!std::isfinite(min_x) || !std::isfinite(max_x)) {
        min_x = -3.0;
        max_x = 3.0;
    }

    double x_span = max_x - min_x;
    if (x_span < 0.25) {
        double center = 0.5 * (min_x + max_x);
        min_x = center - 1.25;
        max_x = center + 1.25;
    } else {
        double pad = 0.25 * x_span;
        min_x -= pad;
        max_x += pad;
    }

    double min_y = std::numeric_limits<double>::infinity();
    double max_y = -std::numeric_limits<double>::infinity();
    if (expr_.has_value() && expr_->is_valid()) {
        constexpr int kSamples = 320;
        std::vector<double> ys;
        ys.reserve(kSamples + 1);
        for (int i = 0; i <= kSamples; ++i) {
            double x = min_x + (max_x - min_x) * (static_cast<double>(i) / static_cast<double>(kSamples));
            try {
                long double y_ld = expr_->eval_real(static_cast<long double>(x));
                double y = static_cast<double>(y_ld);
                if (std::isfinite(y) && std::abs(y) < 1e6) {
                    ys.push_back(y);
                }
            } catch (const newton::IntervalError&) {
                // Skip points outside expression domain
            }
        }
        if (!ys.empty()) {
            std::sort(ys.begin(), ys.end());
            std::size_t low_idx = ys.size() / 20;
            std::size_t high_idx = (ys.size() * 19) / 20;
            if (high_idx >= ys.size()) {
                high_idx = ys.size() - 1;
            }
            min_y = std::min(ys[low_idx], 0.0);
            max_y = std::max(ys[high_idx], 0.0);
        }
    }

    if (!std::isfinite(min_y) || !std::isfinite(max_y)) {
        min_y = -2.0;
        max_y = 2.0;
    }

    double y_span = max_y - min_y;
    if (y_span < 1e-4) {
        double cy = 0.5 * (min_y + max_y);
        min_y = cy - 1.0;
        max_y = cy + 1.0;
    } else {
        double pad = 0.18 * y_span;
        min_y -= pad;
        max_y += pad;
    }

    auto_xmin_ = min_x;
    auto_xmax_ = max_x;
    auto_ymin_ = min_y;
    auto_ymax_ = max_y;
}

void PlotWidget::paintEvent(QPaintEvent* /*event*/) {
    QPainter p(this);
    p.setRenderHint(QPainter::Antialiasing, true);

    p.fillRect(rect(), QColor("#FFFFFF"));

    const QRectF pr = plot_rect();
    p.fillRect(pr, QColor("#FAFCFF"));
    p.setPen(QPen(QColor("#CBD5E1"), 1.0));
    p.drawRect(pr);

    if (!(view_xmax_ > view_xmin_) || !(view_ymax_ > view_ymin_)) {
        return;
    }

    // Grid and ticks
    const double x_step = nice_tick_step(view_xmax_ - view_xmin_, std::max(4, static_cast<int>(pr.width() / 90.0)));
    const double y_step = nice_tick_step(view_ymax_ - view_ymin_, std::max(3, static_cast<int>(pr.height() / 60.0)));

    QFont tick_font = p.font();
    tick_font.setPointSize(8);
    p.setFont(tick_font);

    // Vertical grid lines and X labels
    double first_xt = std::ceil(view_xmin_ / x_step) * x_step;
    for (int k = 0; k < 200; ++k) {
        double xv = first_xt + static_cast<double>(k) * x_step;
        if (xv > view_xmax_ + x_step * 1e-6) {
            break;
        }
        QPointF pt = world_to_screen(xv, view_ymin_, pr);
        if (pt.x() >= pr.left() - 0.5 && pt.x() <= pr.right() + 0.5) {
            p.setPen(QPen(QColor("#E2E8F0"), 1.0));
            p.drawLine(QPointF(pt.x(), pr.top()), QPointF(pt.x(), pr.bottom()));

            p.setPen(QColor("#475569"));
            QRectF label_rect(pt.x() - 35.0, pr.bottom() + 4.0, 70.0, 22.0);
            p.drawText(label_rect, Qt::AlignHCenter | Qt::AlignTop, format_tick(xv, x_step));
        }
    }

    // Horizontal grid lines and Y labels
    double first_yt = std::ceil(view_ymin_ / y_step) * y_step;
    for (int k = 0; k < 200; ++k) {
        double yv = first_yt + static_cast<double>(k) * y_step;
        if (yv > view_ymax_ + y_step * 1e-6) {
            break;
        }
        QPointF pt = world_to_screen(view_xmin_, yv, pr);
        if (pt.y() >= pr.top() - 0.5 && pt.y() <= pr.bottom() + 0.5) {
            p.setPen(QPen(QColor("#E2E8F0"), 1.0));
            p.drawLine(QPointF(pr.left(), pt.y()), QPointF(pr.right(), pt.y()));

            p.setPen(QColor("#475569"));
            QRectF label_rect(4.0, pt.y() - 10.0, kMarginLeft - 10.0, 20.0);
            p.drawText(label_rect, Qt::AlignRight | Qt::AlignVCenter, format_tick(yv, y_step));
        }
    }

    p.save();
    p.setClipRect(pr);

    // Coordinate axes
    if (view_xmin_ <= 0.0 && view_xmax_ >= 0.0) {
        QPointF top_y = world_to_screen(0.0, view_ymax_, pr);
        QPointF bot_y = world_to_screen(0.0, view_ymin_, pr);
        p.setPen(QPen(QColor("#94A3B8"), 1.2));
        p.drawLine(top_y, bot_y);
    }
    if (view_ymin_ <= 0.0 && view_ymax_ >= 0.0) {
        QPointF left_x = world_to_screen(view_xmin_, 0.0, pr);
        QPointF right_x = world_to_screen(view_xmax_, 0.0, pr);
        p.setPen(QPen(QColor("#64748B"), 1.6));
        p.drawLine(left_x, right_x);
    }

    // Interval bands (behind curve)
    if (result_.has_value() && result_->mode != newton::SolverMode::FloatingPoint) {
        const std::size_t max_bands = std::min<std::size_t>(result_->history.size(), 16);
        for (std::size_t i = 0; i < max_bands; ++i) {
            const auto& iv = result_->history[i].x_iv;
            double x1 = static_cast<double>(iv.lo());
            double x2 = static_cast<double>(iv.hi());
            QPointF p1 = world_to_screen(x1, view_ymax_, pr);
            QPointF p2 = world_to_screen(x2, view_ymin_, pr);
            double band_w = std::max(2.0, p2.x() - p1.x());
            QRectF band(p1.x(), pr.top(), band_w, pr.height());
            int alpha = 22 + static_cast<int>(i) * 5;
            p.fillRect(band, QColor(37, 99, 235, std::min(alpha, 90)));
            p.setPen(QPen(QColor(37, 99, 235, 110), 1.0, Qt::DotLine));
            p.drawLine(QPointF(p1.x(), pr.top()), QPointF(p1.x(), pr.bottom()));
            p.drawLine(QPointF(p1.x() + band_w, pr.top()), QPointF(p1.x() + band_w, pr.bottom()));
        }

        double root_x = static_cast<double>(result_->root_interval.midpoint());
        QPointF r_top = world_to_screen(root_x, view_ymax_, pr);
        QPointF r_bot = world_to_screen(root_x, view_ymin_, pr);
        QColor marker_col = (result_->status == newton::SolverStatus::Success)
            ? QColor("#059669")
            : QColor("#DC2626");
        p.setPen(QPen(marker_col, 2.0, Qt::DashLine));
        p.drawLine(r_top, r_bot);
    }

    // Function curve f(x)
    if (expr_.has_value() && expr_->is_valid()) {
        const int steps = std::clamp(static_cast<int>(pr.width() * 2.0), 300, 1400);
        const double jump_threshold = (view_ymax_ - view_ymin_) * 4.0;

        QPainterPath path;
        bool has_prev = false;
        double prev_y = 0.0;

        for (int i = 0; i <= steps; ++i) {
            double x = view_xmin_ + (view_xmax_ - view_xmin_) * (static_cast<double>(i) / static_cast<double>(steps));
            try {
                double y = static_cast<double>(expr_->eval_real(static_cast<long double>(x)));
                if (!std::isfinite(y) || std::abs(y) > 1e9) {
                    has_prev = false;
                    continue;
                }
                QPointF pt = world_to_screen(x, y, pr);
                if (!has_prev || std::abs(y - prev_y) > jump_threshold) {
                    path.moveTo(pt);
                } else {
                    path.lineTo(pt);
                }
                prev_y = y;
                has_prev = true;
            } catch (const newton::IntervalError&) {
                has_prev = false;
            }
        }

        p.setPen(QPen(QColor("#2563EB"), 2.2));
        p.drawPath(path);
    }

    // Floating-point tangent iterations
    if (result_.has_value() && result_->mode == newton::SolverMode::FloatingPoint) {
        const std::size_t count = std::min<std::size_t>(result_->history.size(), 30);
        for (std::size_t i = 0; i + 1 < count; ++i) {
            const auto& cur = result_->history[i];
            const auto& nxt = result_->history[i + 1];
            double xk = static_cast<double>(cur.x);
            double fk = static_cast<double>(cur.fx);
            double xnext = static_cast<double>(nxt.x);
            double fnext = static_cast<double>(nxt.fx);

            if (!std::isfinite(xk) || !std::isfinite(fk) || !std::isfinite(xnext)) {
                continue;
            }

            QPointF pt_curve = world_to_screen(xk, fk, pr);
            QPointF pt_axis = world_to_screen(xnext, 0.0, pr);
            QPointF pt_next = world_to_screen(xnext, fnext, pr);

            // Tangent line (xk, f(xk)) -> (x_{k+1}, 0)
            p.setPen(QPen(QColor("#D97706"), 1.5));
            p.drawLine(pt_curve, pt_axis);

            // Vertical projection (x_{k+1}, 0) -> (x_{k+1}, f(x_{k+1}))
            p.setPen(QPen(QColor("#64748B"), 1.1, Qt::DashLine));
            p.drawLine(pt_axis, pt_next);

            // Iterate point on curve
            p.setBrush(QColor("#F59E0B"));
            p.setPen(QPen(QColor("#92400E"), 1.0));
            p.drawEllipse(pt_curve, 3.5, 3.5);
        }

        // Final root / point highlight
        if (!result_->history.empty()) {
            double rx = static_cast<double>(result_->root_real);
            double ry = static_cast<double>(result_->f_real);
            if (std::isfinite(rx) && std::isfinite(ry)) {
                QPointF rp = world_to_screen(rx, ry, pr);
                QColor fill = (result_->status == newton::SolverStatus::Success)
                    ? QColor("#10B981")
                    : QColor("#EF4444");
                p.setBrush(fill);
                p.setPen(QPen(QColor("#0F172A"), 1.2));
                p.drawEllipse(rp, 5.0, 5.0);
            }
        }
    } else if (result_.has_value() && result_->mode != newton::SolverMode::FloatingPoint) {
        double rx = static_cast<double>(result_->root_interval.midpoint());
        double ry = static_cast<double>(result_->f_interval.midpoint());
        if (std::isfinite(rx) && std::isfinite(ry)) {
            QPointF rp = world_to_screen(rx, ry, pr);
            QColor fill = (result_->status == newton::SolverStatus::Success)
                ? QColor("#10B981")
                : QColor("#EF4444");
            p.setBrush(fill);
            p.setPen(QPen(QColor("#0F172A"), 1.2));
            p.drawEllipse(rp, 5.0, 5.0);
        }
    }

    p.restore();

    // Legend overlay
    if (expr_.has_value() && expr_->is_valid()) {
        QString legend = "f(x)   (wheel: zoom, drag: pan, double-click: reset)";
        QFontMetricsF fm(tick_font);
        double lw = fm.horizontalAdvance(legend) + 16.0;
        QRectF lrect(pr.right() - lw - 8.0, pr.top() + 8.0, lw, 22.0);
        p.setPen(QPen(QColor("#CBD5E1"), 1.0));
        p.setBrush(QColor(255, 255, 255, 225));
        p.drawRoundedRect(lrect, 4.0, 4.0);
        p.setPen(QColor("#334155"));
        p.drawText(lrect, Qt::AlignCenter, legend);
    }
}

void PlotWidget::wheelEvent(QWheelEvent* event) {
    const QRectF pr = plot_rect();
    const QPointF pos = event->position();
    if (!pr.contains(pos)) {
        event->ignore();
        return;
    }

    const int delta = event->angleDelta().y();
    if (delta == 0) {
        return;
    }

    const double factor = (delta > 0) ? 0.85 : (1.0 / 0.85);
    auto [wx, wy] = screen_to_world(pos, pr);

    double new_xmin = wx + (view_xmin_ - wx) * factor;
    double new_xmax = wx + (view_xmax_ - wx) * factor;
    double new_ymin = wy + (view_ymin_ - wy) * factor;
    double new_ymax = wy + (view_ymax_ - wy) * factor;

    const double x_span = new_xmax - new_xmin;
    const double y_span = new_ymax - new_ymin;
    if (x_span >= 1e-12 && x_span <= 1e10 && y_span >= 1e-12 && y_span <= 1e10) {
        view_xmin_ = new_xmin;
        view_xmax_ = new_xmax;
        view_ymin_ = new_ymin;
        view_ymax_ = new_ymax;
        update();
    }
    event->accept();
}

void PlotWidget::mousePressEvent(QMouseEvent* event) {
    if (event->button() == Qt::LeftButton && plot_rect().contains(event->position())) {
        dragging_ = true;
        last_mouse_pos_ = event->pos();
        setCursor(Qt::ClosedHandCursor);
        event->accept();
        return;
    }
    QWidget::mousePressEvent(event);
}

void PlotWidget::mouseMoveEvent(QMouseEvent* event) {
    if (!dragging_) {
        QWidget::mouseMoveEvent(event);
        return;
    }
    const QRectF pr = plot_rect();
    QPoint delta = event->pos() - last_mouse_pos_;
    last_mouse_pos_ = event->pos();

    double dx = (static_cast<double>(delta.x()) / pr.width()) * (view_xmax_ - view_xmin_);
    double dy = (static_cast<double>(delta.y()) / pr.height()) * (view_ymax_ - view_ymin_);

    view_xmin_ -= dx;
    view_xmax_ -= dx;
    view_ymin_ += dy;
    view_ymax_ += dy;
    update();
    event->accept();
}

void PlotWidget::mouseReleaseEvent(QMouseEvent* event) {
    if (event->button() == Qt::LeftButton && dragging_) {
        dragging_ = false;
        unsetCursor();
        event->accept();
        return;
    }
    QWidget::mouseReleaseEvent(event);
}

void PlotWidget::mouseDoubleClickEvent(QMouseEvent* event) {
    if (event->button() == Qt::LeftButton) {
        reset_view();
        event->accept();
        return;
    }
    QWidget::mouseDoubleClickEvent(event);
}

}  // namespace newton::gui
