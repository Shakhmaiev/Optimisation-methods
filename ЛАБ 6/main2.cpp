#include <iostream>
#include <iomanip>
#include <cmath>
#include <string>
using namespace std;

int NF = 0;
int Ndf = 0;
int Nd2f = 0;

double f(double x)
{
    NF++;
    return pow(1 - exp(x) * sin(x), 2);
}

double df(double x)
{
    Ndf++;
    return -2 * exp(x) * (sin(x) + cos(x))
           * (1 - exp(x) * sin(x));
}

double d2f(double x)
{
    Nd2f++;
    return 2 * exp(2 * x) * pow(sin(x) + cos(x), 2)
           - 4 * exp(x) * cos(x)
           * (1 - exp(x) * sin(x));
}

// Чисельна перевірка похідних
void checkDerivatives(double x)
{
    double h = 1e-5;

    NF = Ndf = Nd2f = 0;

    double d1a = df(x);
    double d1n = (f(x + h) - f(x - h)) / (2 * h);

    double d2a = d2f(x);
    double d2n = (df(x + h) - df(x - h)) / (2 * h);

    cout << "Derivative check at x = " << x << endl;
    cout << "f' analytic  = " << d1a << endl;
    cout << "f' numeric   = " << d1n << endl;
    cout << "error f'     = " << fabs(d1a - d1n) << endl;

    cout << "f'' analytic = " << d2a << endl;
    cout << "f'' numeric  = " << d2n << endl;
    cout << "error f''    = " << fabs(d2a - d2n) << endl;
}

// Один запуск Ньютона-Рафсона
void newtonRaphson(double start, string name)
{
    double x = start;
    double eps = 0.001;
    double alpha = 0.5;
    double tmin = 1e-8;

    NF = Ndf = Nd2f = 0;

    int k = 0;

    cout << "\n------------------------------\n";
    cout << name << ", x0 = " << start << endl;
    cout << "------------------------------\n";

    cout << left
         << setw(4) << "k"
         << setw(11) << "xk"
         << setw(13) << "f(xk)"
         << setw(13) << "f'(xk)"
         << setw(13) << "f''(xk)"
         << setw(8) << "t"
         << setw(11) << "xb"
         << setw(13) << "f(xb)"
         << setw(13) << "f'(xb)"
         << "Condition"
         << endl;

    while (k < 50)
    {
        double fx = f(x);
        double d1 = df(x);

        if (fabs(d1) <= eps)
            break;

        double d2 = d2f(x);

        // Перевірка кривини
        if (d2 <= 1e-12)
        {
            cout << "STOP: f'' <= 0, Newton direction is not descent.\n";
            break;
        }

        double t = 1.0;
        bool accepted = false;

        while (t >= tmin)
        {
            double xb =
                x - t * d1 / d2;

            double d1b =
                df(xb);

            // Перевірка зупинки
            if (fabs(d1b) <= eps)
            {
                double fb = f(xb);

                cout << left
                     << setw(4) << k + 1
                     << setw(11) << x
                     << setw(13) << fx
                     << setw(13) << d1
                     << setw(13) << d2
                     << setw(8) << t
                     << setw(11) << xb
                     << setw(13) << fb
                     << setw(13) << d1b
                     << "STOP"
                     << endl;

                x = xb;
                k++;
                accepted = true;
                break;
            }

            double fb =
                f(xb);

            double leftSide =
                fb - fx;

            double rightSide =
                -alpha * t *
                d1 * d1 / d2;

            bool ok =
                leftSide <= rightSide;

            cout << left
                 << setw(4) << k + 1
                 << setw(11) << x
                 << setw(13) << fx
                 << setw(13) << d1
                 << setw(13) << d2
                 << setw(8) << t
                 << setw(11) << xb
                 << setw(13) << fb
                 << setw(13) << d1b
                 << (ok ? "+" : "-")
                 << endl;

            if (ok)
            {
                x = xb;
                k++;
                accepted = true;
                break;
            }

            t /= 2.0;
        }

        if (!accepted)
        {
            cout << "STOP: step became too small.\n";
            break;
        }

        if (fabs(df(x)) <= eps)
            break;
    }

    cout << "\nResult:\n";
    cout << "x* = " << x << endl;
    cout << "f(x*) = " << f(x) << endl;
    cout << "Iterations = " << k << endl;
    cout << "NF = " << NF << endl;
    cout << "Ndf = " << Ndf << endl;
    cout << "Nd2f = " << Nd2f << endl;
}

int main()
{
    cout << fixed << setprecision(9);

    cout << "NEWTON-RAPHSON WITH STEP CONTROL\n\n";

    // Перевірка похідних
    checkDerivatives(0.60);

    // Три старти
    newtonRaphson(0.45, "Start a0");
    newtonRaphson(0.75, "Start b0");
    newtonRaphson(2.00, "Far start");

    return 0;
}