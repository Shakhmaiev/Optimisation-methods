#include <iostream>
#include <iomanip>
#include <cmath>
#include <string>
using namespace std;

struct Result
{
    string name;
    double h0;
    double x1, x2, f, error;
    int iter, nf, ng;
};

double F(double x1, double x2)
{
    return 4*x1*x1 + 3*x2*x2 + 2*x1*x2 - 18*x1 + 12*x2;
}

void grad(double x1, double x2, double &g1, double &g2)
{
    g1 = 8*x1 + 2*x2 - 18;
    g2 = 6*x2 + 2*x1 + 12;
}

int znak(double x)
{
    if (x > 0) return 1;
    if (x < 0) return -1;
    return 0;
}

// Один запуск методу
Result metod(int m, double h0, bool print)
{
    double x1 = 9;
    double x2 = 0;
    double eps = 0.01;
    double h = h0;

    double fx = F(x1, x2);

    int nf = 1;
    int ng = 0;
    int k = 0;

    string name;

    if (m == 1)
        name = "Spherical";
    else if (m == 2)
        name = "Cubic";
    else
        name = "Octahedral";

    if (print)
    {
        cout << "\n"
             << name
             << ", h0 = "
             << h0
             << "\n\n";

        cout << left
             << setw(4)  << "k"
             << setw(11) << "x1"
             << setw(11) << "x2"
             << setw(13) << "F"
             << setw(11) << "g1"
             << setw(11) << "g2"
             << setw(12) << "|g|"
             << setw(11) << "d1"
             << setw(11) << "d2"
             << setw(10) << "h"
             << setw(8)  << "drob"
             << "Fnew"
             << endl;
    }

    while (k < 5000)
    {
        double g1, g2;
        grad(x1, x2, g1, g2);
        ng++;

        double gn =
            sqrt(g1*g1 + g2*g2);

        if (gn <= eps)
            break;

        double d1, d2;

        // Сферична метрика
        if (m == 1)
        {
            d1 = -g1 / gn;
            d2 = -g2 / gn;
        }

        // Кубічна метрика
        else if (m == 2)
        {
            d1 = -znak(g1);
            d2 = -znak(g2);
        }

        // Октаедрична метрика
        else
        {
            d1 = 0;
            d2 = 0;

            if (fabs(g1) >= fabs(g2))
                d1 = -znak(g1);
            else
                d2 = -znak(g2);
        }

        int dr = 0;

        double xn1, xn2, fn;

        while (true)
        {
            xn1 = x1 + h*d1;
            xn2 = x2 + h*d2;

            fn = F(xn1, xn2);
            nf++;

            if (fn < fx)
                break;

            h /= 2.0;
            dr++;

            if (h < 1e-10)
            {
                cout << "\nKrok zanadto malyy\n";
                break;
            }
        }

        if (print)
        {
            cout << fixed
                 << setprecision(6);

            cout << left
                 << setw(4)  << k + 1
                 << setw(11) << x1
                 << setw(11) << x2
                 << setw(13) << fx
                 << setw(11) << g1
                 << setw(11) << g2
                 << setw(12) << gn
                 << setw(11) << d1
                 << setw(11) << d2
                 << setw(10) << h
                 << setw(8)  << dr
                 << fn
                 << endl;
        }

        x1 = xn1;
        x2 = xn2;
        fx = fn;

        k++;
    }

    double error =
        sqrt(
            (x1 - 3)*(x1 - 3) +
            (x2 + 3)*(x2 + 3)
        );

    if (print)
    {
        cout << "\nResult:\n";
        cout << "x* = (" << x1 << "; " << x2 << ")" << endl;
        cout << "F(x*) = " << fx << endl;
        cout << "Error = " << error << endl;
        cout << "Iterations = " << k << endl;
        cout << "NF = " << nf << endl;
        cout << "NgradF = " << ng << endl;
        cout << "Total = " << nf + ng << endl;
    }

    return
    {
        name,
        h0,
        x1, x2,
        fx,
        error,
        k,
        nf,
        ng
    };
}

int main()
{
    cout << fixed << setprecision(6);

    cout << "LAB 8 - GRADIENT METHODS\n";
    cout << "Exact x* = (3; -3)\n";
    cout << "Exact F* = -45\n";

    // h0 = 1
    Result r1 = metod(1, 1.0, true);
    Result r2 = metod(2, 1.0, true);
    Result r3 = metod(3, 1.0, true);

    // h0 = 0.7
    Result r4 = metod(1, 0.7, true);
    Result r5 = metod(2, 0.7, true);
    Result r6 = metod(3, 0.7, true);

    Result arr[6] =
    {
        r1, r2, r3,
        r4, r5, r6
    };

    cout << "\n==============================\n";
    cout << "SUMMARY\n";
    cout << "==============================\n";

    cout << left
         << setw(14) << "Metric"
         << setw(8)  << "h0"
         << setw(12) << "x1"
         << setw(12) << "x2"
         << setw(14) << "F"
         << setw(12) << "Error"
         << setw(8)  << "Iter"
         << setw(8)  << "NF"
         << setw(10) << "Ngrad"
         << "Total"
         << endl;

    for (int i = 0; i < 6; i++)
    {
        cout << left
             << setw(14) << arr[i].name
             << setw(8)  << arr[i].h0
             << setw(12) << arr[i].x1
             << setw(12) << arr[i].x2
             << setw(14) << arr[i].f
             << setw(12) << arr[i].error
             << setw(8)  << arr[i].iter
             << setw(8)  << arr[i].nf
             << setw(10) << arr[i].ng
             << arr[i].nf + arr[i].ng
             << endl;
    }

    return 0;
}