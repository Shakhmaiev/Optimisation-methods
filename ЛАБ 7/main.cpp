#include <iostream>
#include <iomanip>
#include <cmath>
using namespace std;

int Ndf = 0;

double f(double x)
{
    return pow(1 - exp(x) * sin(x), 2);
}

double df(double x)
{
    Ndf++;

    return -2 * exp(x) * (sin(x) + cos(x))
           * (1 - exp(x) * sin(x));
}

// Метод січних за схемою посібника
void secantBracketed()
{
    double xm = 0.45;
    double xk = 0.75;
    double eps = 0.001;

    Ndf = 0;

    double pm = df(xm);
    double pk = df(xk);

    cout << "\n1. SECANT METHOD WITH BRACKET\n\n";

    if (pm * pk >= 0)
    {
        cout << "f' does not change sign\n";
        return;
    }

    cout << left
         << setw(4) << "k"
         << setw(12) << "x(k-1)"
         << setw(15) << "f'(x(k-1))"
         << setw(12) << "xk"
         << setw(15) << "f'(xk)"
         << setw(12) << "x(k+1)"
         << setw(15) << "f'(x(k+1))"
         << setw(13) << "f(x(k+1))"
         << "Action"
         << endl;

    double xn = 0;
    double pn = 0;
    int iter = 0;

    for (int k = 1; k <= 100; k++)
    {
        if (fabs(pk - pm) < 1e-12)
        {
            cout << "Division by zero\n";
            return;
        }

        xn = (pk * xm - pm * xk)
             / (pk - pm);

        pn = df(xn);
        iter++;

        cout << left
             << setw(4) << k
             << setw(12) << xm
             << setw(15) << pm
             << setw(12) << xk
             << setw(15) << pk
             << setw(12) << xn
             << setw(15) << pn
             << setw(13) << f(xn);

        if (fabs(pn) <= eps)
        {
            cout << "STOP" << endl;
            break;
        }

        if (pn > 0)
        {
            xk = xn;
            pk = pn;
            cout << "xk <- xn" << endl;
        }
        else
        {
            xm = xn;
            pm = pn;
            cout << "xm <- xn" << endl;
        }
    }

    cout << "\nResult:\n";
    cout << "x* = " << xn << endl;
    cout << "f(x*) = " << f(xn) << endl;
    cout << "Iterations = " << iter << endl;
    cout << "Ndf = " << Ndf << endl;
}

// Чистий метод січних
void pureSecant()
{
    double x0 = 0.45;
    double x1 = 0.75;
    double eps = 0.001;

    Ndf = 0;

    double p0 = df(x0);
    double p1 = df(x1);

    cout << "\n2. PURE SECANT METHOD\n\n";

    cout << left
         << setw(4) << "k"
         << setw(12) << "x(k-1)"
         << setw(15) << "f'(x(k-1))"
         << setw(12) << "xk"
         << setw(15) << "f'(xk)"
         << setw(12) << "x(k+1)"
         << setw(15) << "f'(x(k+1))"
         << endl;

    double x2 = x1;
    double p2 = p1;

    int iter = 0;

    for (int k = 1; k <= 100; k++)
    {
        if (fabs(p1 - p0) < 1e-12)
        {
            cout << "Division by zero\n";
            return;
        }

        x2 =
            x1 - p1 * (x1 - x0)
            / (p1 - p0);

        p2 = df(x2);

        iter++;

        cout << left
             << setw(4) << k
             << setw(12) << x0
             << setw(15) << p0
             << setw(12) << x1
             << setw(15) << p1
             << setw(12) << x2
             << setw(15) << p2
             << endl;

        if (fabs(p2) <= eps)
            break;

        // Просто беремо дві останні точки
        x0 = x1;
        p0 = p1;

        x1 = x2;
        p1 = p2;
    }

    cout << "\nResult:\n";
    cout << "x* = " << x2 << endl;
    cout << "f(x*) = " << f(x2) << endl;
    cout << "Iterations = " << iter << endl;
    cout << "Ndf = " << Ndf << endl;
}

int main()
{
    cout << fixed << setprecision(9);

    cout << "LAB 7 - SECANT METHOD\n";

    secantBracketed();
    pureSecant();

    return 0;
}