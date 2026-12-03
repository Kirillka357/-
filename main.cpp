#include <QtWidgets>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <string>
#include <cctype>
#include <cstdlib>
#include <algorithm>
#include <regex>
#include <sstream>
#include <iomanip>
#include <vector>

class Parser {
    std::string s;
    size_t p = 0;
    double x = 0;
    std::string variableName;

    void ws() { while (p < s.size() && std::isspace((unsigned char)s[p])) ++p; }
    bool eat(char c) {
        ws();
        if (p < s.size() && s[p] == c) { ++p; return true; }
        return false;
    }
    [[noreturn]] void err(const std::string& message) {
        throw std::runtime_error(message + " (позиция " + std::to_string(p + 1) + ")");
    }
    std::string name() {
        ws();
        size_t begin = p;
        while (p < s.size() && (std::isalnum((unsigned char)s[p]) || s[p] == '_')) ++p;
        return s.substr(begin, p - begin);
    }
    double expr() {
        double value = term();
        for (;;) {
            if (eat('+')) value += term();
            else if (eat('-')) value -= term();
            else return value;
        }
    }
    double term() {
        double value = unary();
        for (;;) {
            if (eat('*')) value *= unary();
            else if (eat('/')) {
                double divisor = unary();
                if (divisor == 0) err("Деление на ноль");
                value /= divisor;
            } else return value;
        }
    }
    double unary() {
        if (eat('+')) return unary();
        if (eat('-')) return -unary();
        return power();
    }
    double power() {
        double value = primary();
        if (eat('^')) value = std::pow(value, unary());
        return value;
    }
    double primary() {
        ws();
        if (eat('(')) {
            double value = expr();
            if (!eat(')')) err("Не найдена закрывающая скобка ')'");
            return value;
        }
        if (p >= s.size()) err("Ожидалось число, переменная или функция");
        if (std::isdigit((unsigned char)s[p]) || s[p] == '.') {
            const char* begin = s.c_str() + p;
            char* end = nullptr;
            double value = std::strtod(begin, &end);
            if (end == begin) err("Некорректное число");
            p += (size_t)(end - begin);
            return value;
        }

        std::string n = name();
        if (n == variableName) return x;
        if (n == "pi") return 3.141592653589793;
        if (n == "e") return 2.718281828459045;
        if (n.empty() || !eat('(')) err("Неизвестная переменная или после имени функции нужна скобка: " + n);

        double a = expr(), b = 0;
        bool two = eat(',');
        if (two) b = expr();
        if (!eat(')')) err("Не найдена закрывающая скобка после функции " + n);
        if (two) {
            if (n == "min") return std::min(a, b);
            if (n == "max") return std::max(a, b);
            err("Функция " + n + " принимает один аргумент");
        }

        if (n == "sin") return sin(a);
        if (n == "cos") return cos(a);
        if (n == "tan") return tan(a);
        if (n == "asin") return asin(a);
        if (n == "acos") return acos(a);
        if (n == "atan") return atan(a);
        if (n == "sqrt") return sqrt(a);
        if (n == "abs") return fabs(a);
        if (n == "exp") return exp(a);
        if (n == "log" || n == "ln") return log(a);
        if (n == "log10") return log10(a);
        if (n == "sinh") return sinh(a);
        if (n == "cosh") return cosh(a);
        if (n == "tanh") return tanh(a);
        err("Неизвестная функция: " + n);
    }

public:
    explicit Parser(std::string text, std::string variable = "x")
        : s(std::move(text)), variableName(std::move(variable)) {}
    double operator()(double value) {
        x = value;
        p = 0;
        double result = expr();
        ws();
        if (p != s.size()) err("Лишний символ в выражении");
        if (!std::isfinite(result)) err("Получено недопустимое числовое значение");
        return result;
    }
};

enum class Method { Adaptive, Simpson, Trapezoid, Midpoint };
struct CalcResult { double value; int evaluations; };

class Integrator {
    std::function<double(double)> f;
    int calls = 0;

    double at(double x) {
        ++calls;
        double y = f(x);
        if (!std::isfinite(y))
            throw std::runtime_error("Функция не определена или не конечна около x = " + std::to_string(x));
        return y;
    }
    static double simp(double a, double b, double fa, double fm, double fb) {
        return (b - a) * (fa + 4 * fm + fb) / 6;
    }
    double adapt(double a, double b, double fa, double fm, double fb,
                 double whole, double tol, int depth) {
        double m = (a + b) / 2, l = (a + m) / 2, r = (m + b) / 2;
        double fl = at(l), fr = at(r);
        double left = simp(a, m, fa, fl, fm);
        double right = simp(m, b, fm, fr, fb);
        double diff = left + right - whole;
        if (std::abs(diff) < 15 * tol) return left + right + diff / 15;
        if (depth == 0)
            throw std::runtime_error("Не удалось достичь заданной точности. Возможно, в функции есть разрыв.");
        return adapt(a, m, fa, fl, fm, left, tol / 2, depth - 1)
             + adapt(m, b, fm, fr, fb, right, tol / 2, depth - 1);
    }

public:
    explicit Integrator(std::function<double(double)> fn) : f(std::move(fn)) {}

    CalcResult run(Method method, double a, double b, int n, double tol) {
        calls = 0;
        if (a == b) return {0, 0};
        double sign = a <= b ? 1 : -1;
        if (a > b) std::swap(a, b);
        double answer = 0;

        if (method == Method::Adaptive) {
            if (!std::isfinite(tol) || tol <= 0.0 || tol >= 1.0)
                throw std::runtime_error("Точность должна быть больше 0 и меньше 1.");

            double m = (a + b) / 2;
            double fa = at(a), fm = at(m), fb = at(b);
            answer = adapt(a, b, fa, fm, fb, simp(a, b, fa, fm, fb), tol, 24);
        } else {
            if (n < 1 || n > 10000000) throw std::runtime_error("Некорректное число отрезков.");
            if (method == Method::Simpson && n % 2) ++n;
            double h = (b - a) / n;
            long double sum = 0;
            if (method == Method::Midpoint) {
                for (int i = 0; i < n; ++i) sum += at(a + (i + .5) * h);
                answer = (double)(sum * h);
            } else if (method == Method::Trapezoid) {
                sum = .5L * (at(a) + at(b));
                for (int i = 1; i < n; ++i) sum += at(a + i * h);
                answer = (double)(sum * h);
            } else {
                sum = at(a) + at(b);
                for (int i = 1; i < n; ++i) sum += (i % 2 ? 4.L : 2.L) * at(a + i * h);
                answer = (double)(sum * h / 3);
            }
        }
        return {sign * answer, calls};
    }
};

struct SymbolicTerm {
    double coefficient;
    std::string base;
};

static std::string formatNumber(double value) {
    std::ostringstream out;
    out << std::setprecision(12) << std::defaultfloat << value;
    return out.str();
}

static bool parseNumberStrict(const std::string& s, double& value) {
    try {
        std::size_t used = 0;
        value = std::stod(s, &used);
        return used == s.size() && std::isfinite(value);
    } catch (...) { return false; }
}

static bool parseSimpleTerm(std::string term, SymbolicTerm& result) {
    if (term.empty()) return false;
    double sign = 1.0;
    if (term.front() == '+') term.erase(term.begin());
    else if (term.front() == '-') { sign = -1.0; term.erase(term.begin()); }
    if (term.empty()) return false;

    static const std::string number = R"((?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)";
    static const std::regex constantRegex("^" + number + "$", std::regex_constants::icase);
    static const std::regex monomialRegex(
        std::string("^(") + number + R"(\*?)?x(?:\^([+-]?(?:\d+(?:\.\d*)?|\.\d+)))?$)",
        std::regex_constants::icase);
    static const std::regex reciprocalRegex("^(" + number + ")/x$", std::regex_constants::icase);
    static const std::regex functionRegex(
        std::string("^(") + number + R"(\*?)?(sin|cos|exp|ln|log)\(x\)$)",
        std::regex_constants::icase);

    std::smatch match;
    double value = 0.0;
    if (std::regex_match(term, constantRegex)) {
        if (!parseNumberStrict(term, value)) return false;
        result = {sign * value, "1"};
        return true;
    }
    if (std::regex_match(term, match, monomialRegex)) {
        double coefficient = 1.0;
        if (match[1].matched && !match[1].str().empty()) {
            std::string c = match[1].str();
            if (!c.empty() && c.back() == '*') c.pop_back();
            if (!parseNumberStrict(c, coefficient)) return false;
        }
        double power = 1.0;
        if (match[2].matched && !parseNumberStrict(match[2].str(), power)) return false;
        result = {sign * coefficient, "x^" + formatNumber(power)};
        return true;
    }
    if (std::regex_match(term, match, reciprocalRegex)) {
        double coefficient = 1.0;
        if (match[1].matched && !match[1].str().empty()) {
            if (!parseNumberStrict(match[1].str(), coefficient)) return false;
        }
        result = {sign * coefficient, "x^-1"};
        return true;
    }
    if (std::regex_match(term, match, functionRegex)) {
        double coefficient = 1.0;
        if (match[1].matched && !match[1].str().empty()) {
            std::string c = match[1].str();
            if (!c.empty() && c.back() == '*') c.pop_back();
            if (!parseNumberStrict(c, coefficient)) return false;
        }
        std::string name = match[2].str();
        std::transform(name.begin(), name.end(), name.begin(),
                       [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        result = {sign * coefficient, name};
        return true;
    }
    return false;
}

static bool splitIntoSimpleTerms(const std::string& expression, std::vector<std::string>& terms) {
    std::string current;
    int depth = 0;
    for (std::size_t i = 0; i < expression.size(); ++i) {
        const char ch = expression[i];
        if (ch == '(') ++depth;
        else if (ch == ')') --depth;
        if (depth < 0) return false;
        bool isExponentSign = false;
        if ((ch == '+' || ch == '-') && depth == 0 && !current.empty() &&
            (current.back() == 'e' || current.back() == 'E') && current.size() >= 2) {
            const char prev = current[current.size() - 2];
            isExponentSign = std::isdigit(static_cast<unsigned char>(prev)) || prev == '.';
        }
        const bool signSeparator = (ch == '+' || ch == '-') && depth == 0 && !current.empty() &&
                                   current.back() != '^' && !isExponentSign;
        if (signSeparator) {
            terms.push_back(current);
            current.clear();
        }
        current.push_back(ch);
    }
    if (depth != 0) return false;
    if (!current.empty()) terms.push_back(current);
    return !terms.empty();
}

static bool symbolicAntiderivative(const std::string& input, std::string& answer) {
    std::string expression;
    for (unsigned char c : input) if (!std::isspace(c)) expression.push_back(static_cast<char>(std::tolower(c)));
    std::vector<std::string> rawTerms;
    if (!splitIntoSimpleTerms(expression, rawTerms)) return false;

    std::vector<std::pair<double, std::string>> integrated;
    for (const std::string& raw : rawTerms) {
        SymbolicTerm term{};
        if (!parseSimpleTerm(raw, term)) return false;
        double coefficient = term.coefficient;
        std::string base;
        if (term.base == "1") base = "x";
        else if (term.base == "sin") { coefficient = -coefficient; base = "cos(x)"; }
        else if (term.base == "cos") base = "sin(x)";
        else if (term.base == "exp") base = "exp(x)";
        else if (term.base == "ln" || term.base == "log") base = "(x*ln(abs(x))-x)";
        else if (term.base.rfind("x^", 0) == 0) {
            double power = 0.0;
            if (!parseNumberStrict(term.base.substr(2), power)) return false;
            if (std::abs(power + 1.0) < 1e-12) base = "ln(abs(x))";
            else {
                coefficient /= (power + 1.0);
                const double newPower = power + 1.0;
                if (std::abs(newPower) < 1e-12) base = "1";
                else if (std::abs(newPower - 1.0) < 1e-12) base = "x";
                else base = "x^" + formatNumber(newPower);
            }
        } else return false;
        integrated.emplace_back(coefficient, base);
    }

    std::ostringstream out;
    bool first = true;
    for (const auto& item : integrated) {
        if (std::abs(item.first) < 1e-14) continue;
        const double absCoef = std::abs(item.first);
        std::string piece = (std::abs(absCoef - 1.0) < 1e-12) ? item.second : formatNumber(absCoef) + "*" + item.second;
        if (first) { if (item.first < 0) out << "-"; out << piece; first = false; }
        else if (item.first >= 0.0) out << " + " << piece;
        else out << " - " << piece;
    }
    answer = first ? "0" : out.str();
    answer += " + C";
    return true;
}

static QString fmt(double value) { return QString::number(value, 'g', 14); }

class Window : public QMainWindow {
    QComboBox *mode = nullptr, *kind = nullptr, *method = nullptr;
    QLineEdit *fx = nullptr, *gx = nullptr, *dgx = nullptr, *ux = nullptr, *vx = nullptr, *dux = nullptr;
    QLineEdit *lo = nullptr, *hi = nullptr, *tol = nullptr;
    QSpinBox *n = nullptr;
    QLabel *answer = nullptr, *meta = nullptr;
    QPlainTextEdit *work = nullptr;

    QWidget *fxField = nullptr, *gxField = nullptr, *dgxField = nullptr;
    QWidget *uxField = nullptr, *vxField = nullptr, *duxField = nullptr;
    QWidget *boundsField = nullptr, *nField = nullptr, *tolField = nullptr;
    QGroupBox *numericGroup = nullptr;

    QWidget *makeField(const QString& title, QWidget *input) {
        auto *box = new QWidget;
        auto *layout = new QVBoxLayout(box);
        layout->setContentsMargins(0, 0, 0, 0);
        layout->setSpacing(6);
        auto *label = new QLabel(title);
        label->setObjectName("fieldLabel");
        layout->addWidget(label);
        layout->addWidget(input);
        return box;
    }

    double number(QLineEdit *edit, const char *name) {
        bool ok = false;
        double value = edit->text().trimmed().toDouble(&ok);
        if (!ok || !std::isfinite(value))
            throw std::runtime_error(std::string("Введите корректное число: ") + name);
        return value;
    }

    Method chosen() const {
        switch (method->currentIndex()) {
            case 1: return Method::Simpson;
            case 2: return Method::Trapezoid;
            case 3: return Method::Midpoint;
            default: return Method::Adaptive;
        }
    }

    CalcResult integrate(std::function<double(double)> f, double a, double b) {
        const Method selectedMethod = chosen();
        double t = 1e-6;

        if (selectedMethod == Method::Adaptive) {
            t = number(tol, "точность");
            if (t <= 0.0 || t >= 1.0)
                throw std::runtime_error("Точность должна быть больше 0 и меньше 1.");
        }

        Integrator integrator(std::move(f));
        return integrator.run(selectedMethod, a, b, n->value(), t);
    }

    void refresh() {
        const int m = mode->currentIndex();
        const bool definite = kind->currentIndex() == 0;
        fxField->setVisible(m == 0 || m == 1);
        gxField->setVisible(m == 1);
        dgxField->setVisible(m == 1);
        uxField->setVisible(m == 2);
        vxField->setVisible(m == 2);
        duxField->setVisible(m == 2);
        boundsField->setVisible(definite);
        numericGroup->setVisible(definite);
        nField->setVisible(definite && method->currentIndex() != 0);
        tolField->setVisible(definite && method->currentIndex() == 0);
    }

    void showIndefiniteMessage(const QString& title, const QString& explanation) {
        answer->setText(title);
        meta->setText("Для неопределённого интеграла требуется символьное преобразование.");
        work->setPlainText(explanation);
    }

    void calculate() {
        try {
            QString report;
            const int m = mode->currentIndex();
            const bool definite = kind->currentIndex() == 0;

            if (m == 0) {
                const QString f = fx->text().trimmed();
                if (f.isEmpty()) throw std::runtime_error("Введите функцию f(x).");
                if (!definite) {
                    std::string antideriv;
                    if (symbolicAntiderivative(f.toStdString(), antideriv)) {
                        answer->setText(QString::fromStdString(antideriv));
                        meta->setText("Символьное интегрирование выполнено успешно.");
                        report = "ЗАДАЧА\n∫ (" + f + ") dx\n\n"
                                 "ПЕРВООБРАЗНАЯ:\nF(x) = " + QString::fromStdString(antideriv) + "\n\n"
                                 "Встроенный символьный движок поддерживает суммы из:\n"
                                 "x^n, a*x^n, константы, 1/x, sin(x), cos(x), exp(x), ln(x).";
                        work->setPlainText(report);
                    } else {
                        showIndefiniteMessage("Символьное решение не найдено",
                            "Выражение: ∫ (" + f + ") dx\n\n"
                            "Встроенный символьный режим пока не поддерживает эту функцию.\n"
                            "Поддерживаются слагаемые: x^n, a*x^n, константы, 1/x, sin(x), cos(x), exp(x), ln(x).");
                    }
                    return;
                }
                const double a = number(lo, "нижний предел a");
                const double b = number(hi, "верхний предел b");
                Parser parser(f.toStdString());
                const auto result = integrate([&](double x) { return parser(x); }, a, b);
                answer->setText(fmt(result.value));
                meta->setText(QString("Вычислений функции: %1").arg(result.evaluations));
                report = "ЗАДАЧА\n∫ от " + fmt(a) + " до " + fmt(b) + " (" + f + ") dx\n\n"
                         "Метод: " + method->currentText() + "\n"
                         "Результат: " + fmt(result.value) + "\n"
                         "Вычислений функции: " + QString::number(result.evaluations);
            } else if (m == 1) {
                const QString f = fx->text().trimmed();
                const QString g = gx->text().trimmed();
                const QString dg = dgx->text().trimmed();
                if (f.isEmpty() || g.isEmpty() || dg.isEmpty())
                    throw std::runtime_error("Заполните f(x), g(t) и g'(t).");
                if (!definite) {
                    showIndefiniteMessage("Замена переменной", "Подстановка:\nx = " + g + "\n"
                        "dx = (" + dg + ") dt\n\n"
                        "Преобразование интеграла:\n∫ f(x) dx = ∫ f(" + g + ") · (" + dg + ") dt\n\n"
                        "Для получения первообразной потребуется дополнительное символьное упрощение.");
                    return;
                }
                const double a = number(lo, "нижний предел t");
                const double b = number(hi, "верхний предел t");
                Parser fp(f.toStdString());
                Parser gp(g.toStdString(), "t");
                Parser dp(dg.toStdString(), "t");
                const auto result = integrate([&](double t) { return fp(gp(t)) * dp(t); }, a, b);
                answer->setText(fmt(result.value));
                meta->setText(QString("Замена переменной · вычислений: %1").arg(result.evaluations));
                report = "ЗАМЕНА ПЕРЕМЕННОЙ\n"
                         "x = " + g + ", dx = (" + dg + ") dt\n"
                         "Новая подынтегральная функция: f(" + g + ") · (" + dg + ")\n"
                         "Пределы по t: [" + fmt(a) + "; " + fmt(b) + "]\n\n"
                         "Результат: " + fmt(result.value) + "\n"
                         "Вычислений функции: " + QString::number(result.evaluations);
            } else {
                const QString u = ux->text().trimmed();
                const QString v = vx->text().trimmed();
                const QString du = dux->text().trimmed();
                if (u.isEmpty() || v.isEmpty() || du.isEmpty())
                    throw std::runtime_error("Заполните u(x), v(x) и u'(x).");
                if (!definite) {
                    showIndefiniteMessage("Интегрирование по частям", "Формула:\n∫ u dv = u · v − ∫ v · du\n\n"
                        "Подстановка:\n∫ (" + u + ") dv = (" + u + ") · (" + v + ") − ∫ (" + v + ") · (" + du + ") dx + C");
                    return;
                }
                const double a = number(lo, "нижний предел a");
                const double b = number(hi, "верхний предел b");
                Parser pu(u.toStdString()), pv(v.toStdString()), pd(du.toStdString());
                const double boundary = pu(b) * pv(b) - pu(a) * pv(a);
                const auto rest = integrate([&](double x) { return pv(x) * pd(x); }, a, b);
                const double result = boundary - rest.value;
                answer->setText(fmt(result));
                meta->setText(QString("Интегрирование по частям · вычислений: %1").arg(rest.evaluations));
                report = "ИНТЕГРИРОВАНИЕ ПО ЧАСТЯМ\n"
                         "Формула: ∫u dv = [u · v] − ∫v · u' dx\n"
                         "Граничное выражение [u · v] = " + fmt(boundary) + "\n"
                         "Оставшийся интеграл = " + fmt(rest.value) + "\n\n"
                         "ИТОГ: " + fmt(result);
            }
            work->setPlainText(report);
        } catch (const std::exception& e) {
            QMessageBox::warning(this, "Ошибка вычисления", QString::fromUtf8(e.what()));
        }
    }

public:
    Window() {
        setWindowTitle("Integral Studio — вычисление интегралов");
        resize(1280, 850);
        setMinimumSize(1080, 720);

        auto *root = new QWidget;
        root->setObjectName("root");
        setCentralWidget(root);
        auto *outer = new QVBoxLayout(root);
        outer->setContentsMargins(22, 18, 22, 16);
        outer->setSpacing(14);

        auto *header = new QVBoxLayout;
        header->setSpacing(3);
        auto *title = new QLabel("Integral Studio");
        title->setObjectName("title");
        auto *subtitle = new QLabel("Программа для вычисления и изучения интегралов");
        subtitle->setObjectName("subtitle");
        header->addWidget(title);
        header->addWidget(subtitle);
        outer->addLayout(header);

        auto *columns = new QHBoxLayout;
        columns->setSpacing(14);
        outer->addLayout(columns, 1);

        auto *inputPanel = new QFrame;
        inputPanel->setObjectName("panel");
        inputPanel->setMinimumWidth(465);
        auto *inputLayout = new QVBoxLayout(inputPanel);
        inputLayout->setContentsMargins(18, 18, 18, 16);
        inputLayout->setSpacing(12);
        auto *inputTitle = new QLabel("НАСТРОЙКА ИНТЕГРАЛА");
        inputTitle->setObjectName("sectionTitle");
        inputLayout->addWidget(inputTitle);

        auto *scroll = new QScrollArea;
        scroll->setObjectName("inputScroll");
        scroll->setWidgetResizable(true);
        scroll->setFrameShape(QFrame::NoFrame);
        scroll->setHorizontalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
        scroll->setStyleSheet("background: transparent; border: none;");
        auto *fields = new QWidget;
        fields->setStyleSheet("background: transparent;");
        auto *form = new QVBoxLayout(fields);
        form->setContentsMargins(0, 0, 6, 0);
        form->setSpacing(11);

        mode = new QComboBox;
        mode->addItems({"Обычная функция", "Замена переменной", "Интегрирование по частям"});
        kind = new QComboBox;
        kind->addItems({"Определённый интеграл", "Неопределённый интеграл"});
        form->addWidget(makeField("Способ интегрирования", mode));
        form->addWidget(makeField("Тип интеграла", kind));

        fx = new QLineEdit("x^2 + 3*x");
        fx->setPlaceholderText("Например: x^2 + sin(x)");
        gx = new QLineEdit("x");
        gx->setPlaceholderText("Например: t^2");
        dgx = new QLineEdit("1");
        dgx->setPlaceholderText("Производная g'(t)");
        ux = new QLineEdit("x");
        vx = new QLineEdit("x^2/2");
        dux = new QLineEdit("1");

        fxField = makeField("Функция f(x)", fx);
        gxField = makeField("Подстановка x = g(t)", gx);
        dgxField = makeField("Производная g'(t)", dgx);
        uxField = makeField("Функция u(x)", ux);
        vxField = makeField("Первообразная v(x) для dv", vx);
        duxField = makeField("Производная u'(x)", dux);
        form->addWidget(fxField);
        form->addWidget(gxField);
        form->addWidget(dgxField);
        form->addWidget(uxField);
        form->addWidget(vxField);
        form->addWidget(duxField);

        boundsField = new QWidget;
        auto *bounds = new QGridLayout(boundsField);
        bounds->setContentsMargins(0, 0, 0, 0);
        bounds->setHorizontalSpacing(10);
        bounds->setVerticalSpacing(5);
        lo = new QLineEdit("0");
        hi = new QLineEdit("1");
        bounds->addWidget(new QLabel("Нижний предел a"), 0, 0);
        bounds->addWidget(new QLabel("Верхний предел b"), 0, 1);
        bounds->addWidget(lo, 1, 0);
        bounds->addWidget(hi, 1, 1);
        form->addWidget(boundsField);

        numericGroup = new QGroupBox("ЧИСЛЕННЫЙ МЕТОД") ;
        numericGroup->setObjectName("numericGroup");
        auto *numericLayout = new QVBoxLayout(numericGroup);
        numericLayout->setContentsMargins(12, 12, 12, 12);
        numericLayout->setSpacing(9);
        method = new QComboBox;
        method->addItems({"Адаптивный метод Симпсона", "Составной метод Симпсона", "Метод трапеций", "Метод средних прямоугольников"});
        numericLayout->addWidget(makeField("Метод вычисления", method));
        auto *precisionRow = new QHBoxLayout;
        precisionRow->setSpacing(10);
        n = new QSpinBox;
        n->setRange(2, 10000000);
        n->setValue(1000);
        nField = makeField("Количество отрезков", n);
        tol = new QLineEdit("0.000001");
        tolField = makeField("Точность", tol);
        precisionRow->addWidget(nField, 1);
        precisionRow->addWidget(tolField, 1);
        numericLayout->addLayout(precisionRow);
        form->addWidget(numericGroup);
        form->addStretch(1);
        scroll->setWidget(fields);
        inputLayout->addWidget(scroll, 1);

        auto *buttons = new QHBoxLayout;
        buttons->setSpacing(10);
        auto *calc = new QPushButton("Вычислить интеграл");
        calc->setObjectName("primaryButton");
        calc->setMinimumHeight(44);
        auto *reset = new QPushButton("Сбросить");
        reset->setMinimumHeight(44);
        buttons->addWidget(calc, 2);
        buttons->addWidget(reset, 1);
        inputLayout->addLayout(buttons);
        columns->addWidget(inputPanel, 5);

        auto *right = new QVBoxLayout;
        right->setSpacing(14);
        columns->addLayout(right, 6);

        auto *resultPanel = new QFrame;
        resultPanel->setObjectName("resultPanel");
        resultPanel->setMinimumHeight(185);
        auto *resultLayout = new QVBoxLayout(resultPanel);
        resultLayout->setContentsMargins(22, 20, 22, 18);
        resultLayout->setSpacing(8);
        auto *resultTitle = new QLabel("РЕЗУЛЬТАТ");
        resultTitle->setObjectName("sectionTitle");
        auto *answerCaption = new QLabel("Значение интеграла");
        answerCaption->setObjectName("muted");
        answer = new QLabel("Задайте параметры и нажмите «Вычислить интеграл».");
        answer->setObjectName("answer");
        answer->setWordWrap(true);
        answer->setMinimumHeight(48);
        meta = new QLabel("Результат появится здесь.");
        meta->setObjectName("muted");
        meta->setWordWrap(true);
        resultLayout->addWidget(resultTitle);
        resultLayout->addWidget(answerCaption);
        resultLayout->addWidget(answer);
        resultLayout->addWidget(meta);
        resultLayout->addStretch(1);
        right->addWidget(resultPanel, 2);

        auto *detailsPanel = new QFrame;
        detailsPanel->setObjectName("panel");
        auto *detailsLayout = new QVBoxLayout(detailsPanel);
        detailsLayout->setContentsMargins(18, 18, 18, 16);
        detailsLayout->setSpacing(9);
        auto *detailsTitle = new QLabel("ХОД РЕШЕНИЯ");
        detailsTitle->setObjectName("sectionTitle");
        work = new QPlainTextEdit;
        work->setReadOnly(true);
        work->setPlaceholderText("Здесь появятся формула, выбранный метод и подробности вычисления.");
        work->setMinimumHeight(190);
        detailsLayout->addWidget(detailsTitle);
        detailsLayout->addWidget(work, 1);
        right->addWidget(detailsPanel, 3);

        auto *help = new QLabel("Примеры: x^2, sin(x), sqrt(x), exp(x), ln(x)   ·   Константы: pi, e   ·   Умножение: 2*x");
        help->setObjectName("helpText");
        help->setWordWrap(true);
        outer->addWidget(help);

        connect(mode, qOverload<int>(&QComboBox::currentIndexChanged), this, [this] { refresh(); });
        connect(kind, qOverload<int>(&QComboBox::currentIndexChanged), this, [this] { refresh(); });
        connect(method, qOverload<int>(&QComboBox::currentIndexChanged), this, [this] { refresh(); });
        connect(calc, &QPushButton::clicked, this, [this] { calculate(); });
        connect(reset, &QPushButton::clicked, this, [this] {
            mode->setCurrentIndex(0);
            kind->setCurrentIndex(0);
            fx->setText("x^2 + 3*x");
            gx->setText("x");
            dgx->setText("1");
            ux->setText("x");
            vx->setText("x^2/2");
            dux->setText("1");
            lo->setText("0");
            hi->setText("1");
            method->setCurrentIndex(0);
            n->setValue(1000);
            tol->setText("0.000001");
            answer->setText("Задайте параметры и нажмите «Вычислить интеграл».");
            meta->setText("Результат появится здесь.");
            work->clear();
            refresh();
        });

        setStyleSheet(R"(
            QWidget#root { background: #f3f6fb; color: #1b2a41; font-family: "Segoe UI", sans-serif; font-size: 13px; }
            QLabel#title { color: #172640; font-size: 27px; font-weight: 800; }
            QLabel#subtitle { color: #718096; font-size: 13px; }
            QLabel#sectionTitle { color: #53647d; font-size: 11px; font-weight: 800; letter-spacing: 1px; }
            QLabel#fieldLabel { color: #35465f; font-size: 12px; font-weight: 600; }
            QLabel#muted { color: #75839a; font-size: 12px; }
            QLabel#answer { color: #2855c7; font-size: 25px; font-weight: 800; padding: 4px 0; }
            QLabel#helpText { color: #738198; font-size: 11px; padding-left: 3px; }
            QFrame#panel, QFrame#resultPanel { background: white; border: 1px solid #e0e7f1; border-radius: 13px; }
            QLineEdit, QComboBox, QSpinBox { background: #f8faff; border: 1px solid #d8e1ee; border-radius: 7px; padding: 8px 10px; min-height: 22px; color: #23334d; }
            QLineEdit:focus, QComboBox:focus, QSpinBox:focus { border: 1px solid #5b7ce0; background: white; }
            QComboBox { padding-right: 24px; }
            QGroupBox#numericGroup { border: 1px solid #e0e7f1; border-radius: 9px; margin-top: 10px; padding-top: 9px; color: #53647d; font-weight: 700; font-size: 11px; }
            QGroupBox#numericGroup::title { subcontrol-origin: margin; left: 10px; padding: 0 5px; }
            QScrollArea#inputScroll { background: transparent; }
            QPlainTextEdit { background: #f8faff; border: 1px solid #e0e7f1; border-radius: 8px; padding: 11px; color: #35445d; font-size: 12px; selection-background-color: #dce6ff; }
            QPushButton { background: #edf1f8; color: #43516a; border: 0; border-radius: 8px; padding: 10px 14px; font-weight: 700; }
            QPushButton:hover { background: #e1e8f5; }
            QPushButton#primaryButton { background: #4268dc; color: white; }
            QPushButton#primaryButton:hover { background: #3158ce; }
            QScrollBar:vertical { background: #f3f6fb; width: 10px; margin: 2px; }
            QScrollBar::handle:vertical { background: #cbd5e4; border-radius: 4px; min-height: 24px; }
            QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical { height: 0; }
        )");

        refresh();
    }
};

int main(int argc, char **argv) {
    QApplication app(argc, argv);
    QApplication::setStyle("Fusion");
    Window window;
    window.show();
    return app.exec();
}
