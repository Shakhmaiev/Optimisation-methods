#include <iostream>
#include <iomanip>
#include <cmath>
using namespace std;

int NF = 0;
int Ngrad = 0;

enum Type
{
    QUAD,
    ROSEN
};

Type typeF = QUAD;

struct Result
{
    double x1, x2, f;
    int iter, nf, ng;
};
// ФУНКЦІЯ
double F(double x1, double x2)
{
    NF++;

    if (typeF == QUAD)
    {
        return 4*x1*x1 + 3*x2*x2
             + 2*x1*x2 - 18*x1 + 12*x2;
    }

    return (1 - x1)*(1 - x1)
         + 100*(x2 - x1*x1)*(x2 - x1*x1);
}
// ГРАДІЄНТ
void gradF(double x1, double x2,
           double &g1, double &g2)
{
    Ngrad++;

    if (typeF == QUAD)
    {
        g1 = 8*x1 + 2*x2 - 18;
        g2 = 2*x1 + 6*x2 + 12;
    }
    else
    {
        g1 = -2*(1 - x1)
             - 400*x1*(x2 - x1*x1);

        g2 = 200*(x2 - x1*x1);
    }
}

double norm(double a, double b)
{
    return sqrt(a*a + b*b);
}
// ФУНКЦІЯ ВЗДОВЖ НАПРЯМКУ
double lineF(double x1, double x2,
             double d1, double d2,
             double h)
{
    return F(x1 + h*d1,
             x2 + h*d2);
}
// МЕТОД СВЕННА
void svenn(double x1, double x2,
           double d1, double d2,
           double &a, double &b)
{
    double delta = 0.01;

    double f0 =
        lineF(x1, x2, d1, d2, 0);

    double fp =
        lineF(x1, x2, d1, d2, delta);

    double fm =
        lineF(x1, x2, d1, d2, -delta);

    // якщо обидві сусідні точки гірші
    if (fp >= f0 && fm >= f0)
    {
        a = -delta;
        b = delta;
        return;
    }

    if (fp >= f0)
        delta = -delta;

    double hPrev = 0;
    double h = delta;

    int k = 1;

    while (true)
    {
        double hNext =
            h + pow(2.0, k)*delta;

        double fh =
            lineF(x1, x2, d1, d2, h);

        double fn =
            lineF(x1, x2, d1, d2, hNext);

        if (fn >= fh)
        {
            a = hPrev;
            b = hNext;

            if (a > b)
                swap(a, b);

            return;
        }

        hPrev = h;
        h = hNext;

        k++;
    }
}
// ЗОЛОТИЙ ПЕРЕРІЗ
double golden(double x1, double x2,
              double d1, double d2,
              double a, double b)
{
    const double eps = 1e-6;
    const double q =
        (sqrt(5.0) - 1.0) / 2.0;

    double xL =
        b - q*(b - a);

    double xR =
        a + q*(b - a);

    double fL =
        lineF(x1, x2, d1, d2, xL);

    double fR =
        lineF(x1, x2, d1, d2, xR);

    while (fabs(b - a) > eps)
    {
        if (fL < fR)
        {
            b = xR;

            xR = xL;
            fR = fL;

            xL = b - q*(b - a);

            fL =
                lineF(x1, x2,
                      d1, d2, xL);
        }
        else
        {
            a = xL;

            xL = xR;
            fL = fR;

            xR = a + q*(b - a);

            fR =
                lineF(x1, x2,
                      d1, d2, xR);
        }
    }

    return (a + b) / 2.0;
}

double lineSearch(double x1, double x2,
                  double d1, double d2)
{
    double a, b;

    svenn(x1, x2,
          d1, d2,
          a, b);

    return golden(
        x1, x2,
        d1, d2,
        a, b
    );
}
// ФЛЕТЧЕР - РІВС
// restart = 2  -> перезапуск кожні 2 кроки
// restart = 0  -> без перезапуску
Result fletcherReeves(
    double x1,
    double x2,
    double eps,
    int restart,
    bool print)
{
    NF = 0;
    Ngrad = 0;

    double g1, g2;

    gradF(x1, x2, g1, g2);

    double d1 = -g1;
    double d2 = -g2;

    double firstD1 = d1;
    double firstD2 = d2;

    int k = 0;

    if (print)
    {
        cout << left
             << setw(4)  << "k"
             << setw(12) << "x1"
             << setw(12) << "x2"
             << setw(14) << "F"
             << setw(12) << "g1"
             << setw(12) << "g2"
             << setw(12) << "|g|"
             << setw(12) << "d1"
             << setw(12) << "d2"
             << setw(12) << "h"
             << "beta"
             << endl;
    }

    bool checks = false;

    while (norm(g1, g2) > eps)
    {
        double fx = F(x1, x2);

        double h =
            lineSearch(
                x1, x2,
                d1, d2
            );

        double nx1 =
            x1 + h*d1;

        double nx2 =
            x2 + h*d2;

        double ng1, ng2;

        gradF(nx1, nx2,
              ng1, ng2);

        double beta =
            (ng1*ng1 + ng2*ng2) /
            (g1*g1 + g2*g2);

        if (print)
        {
            cout << left
                 << setw(4)  << k
                 << setw(12) << x1
                 << setw(12) << x2
                 << setw(14) << fx
                 << setw(12) << g1
                 << setw(12) << g2
                 << setw(12) << norm(g1,g2)
                 << setw(12) << d1
                 << setw(12) << d2
                 << setw(12) << h
                 << beta
                 << endl;
        }
        // 3 ПЕРЕВІРКИ ПІСЛЯ ПЕРШОЇ ІТЕРАЦІЇ
        if (!checks &&
            typeF == QUAD)
        {
            // d1 без перезапуску
            double nd1 =
                -ng1 + beta*firstD1;

            double nd2 =
                -ng2 + beta*firstD2;

            // 1) <g1, d0>
            double check1 =
                ng1*firstD1 +
                ng2*firstD2;

            // H*d0
            // H = [8 2; 2 6]

            double Hd01 =
                8*firstD1 +
                2*firstD2;

            double Hd02 =
                2*firstD1 +
                6*firstD2;

            // 2) d1^T H d0

            double check2 =
                nd1*Hd01 +
                nd2*Hd02;

            // 3) <g1,d1>

            double check3 =
                ng1*nd1 +
                ng2*nd2;

            cout << "\nTHREE CHECKS:\n";

            cout << "1) <g1,d0> = "
                 << check1
                 << "  (~0)"
                 << endl;

            cout << "2) d1^T*H*d0 = "
                 << check2
                 << "  (~0)"
                 << endl;

            cout << "3) <g1,d1> = "
                 << check3
                 << "  (<0)"
                 << endl << endl;

            checks = true;
        }

        double usedBeta = beta;

        // перезапуск
        if (restart > 0 &&
            (k + 1) % restart == 0)
        {
            usedBeta = 0;
        }

        double nd1 =
            -ng1 + usedBeta*d1;

        double nd2 =
            -ng2 + usedBeta*d2;

        x1 = nx1;
        x2 = nx2;

        g1 = ng1;
        g2 = ng2;

        d1 = nd1;
        d2 = nd2;

        k++;

        if (k > 10000)
            break;
    }

    double resultF =
        F(x1, x2);

    return
    {
        x1, x2,
        resultF,
        k,
        NF,
        Ngrad
    };
}
// АНТИГРАДІЄНТ + ТОЧНИЙ ПОШУК
Result antigradient(
    double x1,
    double x2,
    double eps)
{
    NF = 0;
    Ngrad = 0;

    int k = 0;

    while (true)
    {
        double g1, g2;

        gradF(x1, x2,
              g1, g2);

        if (norm(g1,g2) <= eps)
            break;

        double d1 = -g1;
        double d2 = -g2;

        double h =
            lineSearch(
                x1, x2,
                d1, d2
            );

        x1 += h*d1;
        x2 += h*d2;

        k++;

        if (k > 10000)
            break;
    }

    double resultF =
        F(x1,x2);

    return
    {
        x1, x2,
        resultF,
        k,
        NF,
        Ngrad
    };
}
// MAIN
int main()
{
    cout << fixed
         << setprecision(6);
    // 1. КВАДРАТИЧНА ФУНКЦІЯ - ФЛЕТЧЕР РІВС
    typeF = QUAD;

    cout << "================================\n";
    cout << "FLETCHER-REEVES - VARIANT 15\n";
    cout << "================================\n";

    cout << "F = 4*x1^2 + 3*x2^2 + "
         << "2*x1*x2 - 18*x1 + 12*x2\n";

    cout << "H = [[8,2],[2,6]]\n";

    cout << "x0 = (9;0)\n";

    cout << "Exact x* = (3;-3)\n";

    cout << "Exact F* = -45\n\n";

    // точний перший крок

    double g1 = 54;
    double g2 = 30;

    double d1 = -54;
    double d2 = -30;

    double Hd1 =
        8*d1 + 2*d2;

    double Hd2 =
        2*d1 + 6*d2;

    double hExact =
        -(g1*d1 + g2*d2) /
        (d1*Hd1 + d2*Hd2);

    cout << "Exact h0 = "
         << hExact
         << endl << endl;

    Result fr =
        fletcherReeves(
            9, 0,
            0.01,
            2,
            true
        );

    cout << "\nFR RESULT:\n";

    cout << "x* = ("
         << fr.x1 << "; "
         << fr.x2 << ")\n";

    cout << "F = "
         << fr.f << endl;

    cout << "Iterations = "
         << fr.iter << endl;

    cout << "NF = "
         << fr.nf << endl;

    cout << "NgradF = "
         << fr.ng << endl;

    cout << "Total = "
         << fr.nf + fr.ng
         << endl;
    // 2. АНТИГРАДІЄНТ
    cout << "\n================================\n";
    cout << "ANTIGRADIENT + EXACT SEARCH\n";
    cout << "================================\n";

    Result anti =
        antigradient(
            9, 0,
            0.01
        );

    cout << "x* = ("
         << anti.x1 << "; "
         << anti.x2 << ")\n";

    cout << "F = "
         << anti.f << endl;

    cout << "Iterations = "
         << anti.iter << endl;

    cout << "NF = "
         << anti.nf << endl;

    cout << "NgradF = "
         << anti.ng << endl;

    cout << "Total = "
         << anti.nf + anti.ng
         << endl;
    // 3. ROSENBROCK
    typeF = ROSEN;

    cout << "\n================================\n";
    cout << "ROSENBROCK\n";
    cout << "================================\n";

    // з перезапуском кожні 2 кроки

    Result rosRestart =
        fletcherReeves(
            -1.2, 1,
            0.01,
            2,
            false
        );

    // без перезапуску

    Result rosNoRestart =
        fletcherReeves(
            -1.2, 1,
            0.01,
            0,
            false
        );

    cout << "FR with restart n=2:\n";

    cout << "x = ("
         << rosRestart.x1
         << "; "
         << rosRestart.x2
         << ")\n";

    cout << "F = "
         << rosRestart.f << endl;

    cout << "Iterations = "
         << rosRestart.iter << endl;

    cout << "NF = "
         << rosRestart.nf << endl;

    cout << "NgradF = "
         << rosRestart.ng << endl;

    cout << "\nFR without restart:\n";

    cout << "x = ("
         << rosNoRestart.x1
         << "; "
         << rosNoRestart.x2
         << ")\n";

    cout << "F = "
         << rosNoRestart.f << endl;

    cout << "Iterations = "
         << rosNoRestart.iter << endl;

    cout << "NF = "
         << rosNoRestart.nf << endl;

    cout << "NgradF = "
         << rosNoRestart.ng << endl;
    // 4. SUMMARY
    cout << "\n================================\n";
    cout << "SUMMARY\n";
    cout << "================================\n";

    cout << left
         << setw(28) << "Method"
         << setw(10) << "Iter"
         << setw(10) << "NF"
         << setw(10) << "Ngrad"
         << setw(10) << "Total"
         << "F"
         << endl;

    cout << setw(28)
         << "Fletcher-Reeves"

         << setw(10)
         << fr.iter

         << setw(10)
         << fr.nf

         << setw(10)
         << fr.ng

         << setw(10)
         << fr.nf + fr.ng

         << fr.f
         << endl;

    cout << setw(28)
         << "Antigradient"

         << setw(10)
         << anti.iter

         << setw(10)
         << anti.nf

         << setw(10)
         << anti.ng

         << setw(10)
         << anti.nf + anti.ng

         << anti.f
         << endl;

    cout << setw(28)
         << "FR Rosen restart"

         << setw(10)
         << rosRestart.iter

         << setw(10)
         << rosRestart.nf

         << setw(10)
         << rosRestart.ng

         << setw(10)
         << rosRestart.nf
            + rosRestart.ng

         << rosRestart.f
         << endl;

    cout << setw(28)
         << "FR Rosen no restart"

         << setw(10)
         << rosNoRestart.iter

         << setw(10)
         << rosNoRestart.nf

         << setw(10)
         << rosNoRestart.ng

         << setw(10)
         << rosNoRestart.nf
            + rosNoRestart.ng

         << rosNoRestart.f
         << endl;

    return 0;
}