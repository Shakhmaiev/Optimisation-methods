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

// Один запуск Ньютона
void newton(double start, string name)
{
    double x = start;
    double eps = 0.001;

    NF = Ndf = Nd2f = 0;

    int k = 0;

    cout << "\n------------------------------\n";
    cout << name << ", x0 = " << start << endl;
    cout << "------------------------------\n";

    cout << left
         << setw(5) << "k"
         << setw(12) << "xk"
         << setw(15) << "f(xk)"
         << setw(15) << "f'(xk)"
         << setw(15) << "|f'|"
         << setw(15) << "f''(xk)"
         << endl;

    while (k < 50)
    {
        double fx = f(x);
        double d1 = df(x);

        cout << left
             << setw(5) << k
             << setw(12) << x
             << setw(15) << fx
             << setw(15) << d1
             << setw(15) << fabs(d1);

        if (fabs(d1) <= eps)
        {
            cout << setw(15) << "-" << endl;
            break;
        }

        double d2 = d2f(x);

        cout << setw(15) << d2 << endl;

        // Перевірка кривини
        if (d2 <= 1e-12)
        {
            cout << "STOP: f'' <= 0, Newton direction is not descent.\n";
            break;
        }

        x = x - d1 / d2;
        k++;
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

    cout << "METOD NEWTONA\n\n";

    // Перевірка похідних
    checkDerivatives(0.60);

    // Три старти
    newton(0.45, "Start a0");
    newton(0.75, "Start b0");
    newton(2.00, "Far start");

    return 0;
}