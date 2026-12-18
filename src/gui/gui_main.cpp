#include "main_window.hpp"

#include <QApplication>
#include <QLocale>
#include <QStyleFactory>

int main(int argc, char** argv) {
    QApplication app(argc, argv);
    QLocale::setDefault(QLocale::c());

    app.setApplicationName("ProjectEAN");
    app.setApplicationVersion("1.0.0");
    app.setOrganizationName("ProjectEAN");

    if (QStyleFactory::keys().contains("Fusion")) {
        app.setStyle(QStyleFactory::create("Fusion"));
    }

    newton::gui::MainWindow window;
    window.show();
    return app.exec();
}
